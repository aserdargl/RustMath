//! Mathematical assumption & domain-tracking system (`real`, `positive`, `integer`, etc.)
//! plus assumption-aware symbolic simplification, exact radical reduction, and special trig values.

use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::cas::{simplify_in_domain, Expr};
use crate::poly::rational_to_expr;
use crate::rational::Rational;

mod logs;
pub use logs::{combine_logs, expand_logs};

/// Domain or sign assumption attached to a symbolic variable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Assumption {
    Real,
    Positive,
    NonNegative,
    Negative,
    NonZero,
    Integer,
    Even,
    Odd,
}

/// Variable assumption table with recursive property inference on expressions.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct AssumptionContext {
    vars: HashMap<String, HashSet<Assumption>>,
}

impl AssumptionContext {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn assume(&mut self, var: impl Into<String>, assumption: Assumption) -> &mut Self {
        let entry = self.vars.entry(var.into()).or_default();
        entry.insert(assumption);
        // Propagate implied assumptions
        match assumption {
            Assumption::Positive => {
                entry.insert(Assumption::NonNegative);
                entry.insert(Assumption::NonZero);
                entry.insert(Assumption::Real);
            }
            Assumption::Negative => {
                entry.insert(Assumption::NonZero);
                entry.insert(Assumption::Real);
            }
            Assumption::NonNegative => {
                entry.insert(Assumption::Real);
            }
            Assumption::Even | Assumption::Odd => {
                entry.insert(Assumption::Integer);
                entry.insert(Assumption::Real);
                if assumption == Assumption::Odd {
                    entry.insert(Assumption::NonZero);
                }
            }
            Assumption::Integer => {
                entry.insert(Assumption::Real);
            }
            Assumption::Real | Assumption::NonZero => {}
        }
        self
    }

    pub fn has(&self, var: &str, assumption: Assumption) -> bool {
        self.vars
            .get(var)
            .is_some_and(|set| set.contains(&assumption))
    }

    pub fn is_real(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => v.is_finite(),
            Expr::ExactInt(_) => true,
            Expr::Var(name) => {
                matches!(name.as_str(), "pi" | "e") || self.has(name, Assumption::Real)
            }
            Expr::Neg(a) | Expr::Abs(a) => self.is_real(a),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
                self.is_real(a) && self.is_real(b)
            }
            Expr::Div(a, b) => self.is_real(a) && self.is_real(b) && self.is_nonzero(b),
            Expr::Pow(a, b) => {
                if self.is_positive(a) && self.is_real(b) {
                    true
                } else {
                    self.is_real(a) && self.is_integer(b) && (self.is_non_negative(b) || self.is_nonzero(a))
                }
            }
            Expr::Call(name, arg) => match name.as_str() {
                "exp" | "sin" | "cos" => self.is_real(arg),
                "sqrt" => self.is_non_negative(arg),
                "ln" | "log" | "log10" | "log2" => self.is_positive(arg),
                _ => false,
            },
            _ => false,
        }
    }

    pub fn is_positive(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => *v > 0.0 && v.is_finite(),
            Expr::ExactInt(s) => !s.starts_with('-') && s != "0",
            Expr::Var(name) => {
                matches!(name.as_str(), "pi" | "e") || self.has(name, Assumption::Positive)
                    || (self.has(name, Assumption::NonNegative) && self.has(name, Assumption::NonZero))
            }
            Expr::Neg(a) => self.is_negative(a),
            Expr::Add(a, b) => {
                (self.is_positive(a) && self.is_non_negative(b))
                    || (self.is_non_negative(a) && self.is_positive(b))
            }
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                (self.is_positive(a) && self.is_positive(b))
                    || (self.is_negative(a) && self.is_negative(b))
            }
            Expr::Pow(a, b) => {
                if self.is_positive(a) && self.is_real(b) {
                    true
                } else {
                    self.is_real(a) && self.is_nonzero(a) && self.is_even(b)
                }
            }
            Expr::Abs(a) => self.is_nonzero(a) && self.is_real(a),
            Expr::Call(name, arg) => match name.as_str() {
                "exp" => self.is_real(arg),
                "sqrt" => self.is_positive(arg),
                _ => false,
            },
            _ => false,
        }
    }

    pub fn is_non_negative(&self, expr: &Expr) -> bool {
        if self.is_positive(expr) {
            return true;
        }
        match expr {
            Expr::Num(v) => *v >= 0.0 && v.is_finite(),
            Expr::ExactInt(s) => !s.starts_with('-'),
            Expr::Var(name) => self.has(name, Assumption::NonNegative),
            Expr::Abs(a) => self.is_real(a),
            Expr::Add(a, b) => self.is_non_negative(a) && self.is_non_negative(b),
            Expr::Div(_, b) if !self.is_nonzero(b) => false,
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                (self.is_non_negative(a) && self.is_non_negative(b))
                    || (self.is_negative(a) && self.is_negative(b))
            }
            Expr::Pow(a, b) => {
                (self.is_real(a) && self.is_even(b) && (self.is_non_negative(b) || self.is_nonzero(a)))
                    || (self.is_non_negative(a) && self.is_positive(b))
            }
            Expr::Call(name, arg) if name == "sqrt" => self.is_non_negative(arg),
            _ => false,
        }
    }

    pub fn is_negative(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => *v < 0.0 && v.is_finite(),
            Expr::ExactInt(s) => s.starts_with('-'),
            Expr::Var(name) => self.has(name, Assumption::Negative),
            Expr::Neg(a) => self.is_positive(a),
            Expr::Pow(a, b) => self.is_negative(a) && self.is_odd(b),
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                (self.is_positive(a) && self.is_negative(b))
                    || (self.is_negative(a) && self.is_positive(b))
            }
            _ => false,
        }
    }

    pub fn is_nonzero(&self, expr: &Expr) -> bool {
        if self.is_positive(expr) || self.is_negative(expr) {
            return true;
        }
        match expr {
            Expr::Var(name) => self.has(name, Assumption::NonZero),
            Expr::Neg(a) | Expr::Abs(a) => self.is_nonzero(a),
            Expr::Mul(a, b) => self.is_nonzero(a) && self.is_nonzero(b),
            Expr::Pow(a, b) => self.is_nonzero(a) && (self.is_integer(b) || self.is_positive(a)),
            _ => false,
        }
    }

    pub fn is_integer(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => v.is_finite() && v.fract() == 0.0,
            Expr::ExactInt(_) => true,
            Expr::Var(name) => self.has(name, Assumption::Integer),
            Expr::Neg(a) | Expr::Abs(a) => self.is_integer(a),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
                self.is_integer(a) && self.is_integer(b)
            }
            _ => false,
        }
    }

    pub fn is_even(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => {
                v.abs() < 9_007_199_254_740_992.0 && v % 2.0 == 0.0
            }
            Expr::ExactInt(s) => s.ends_with(['0','2','4','6','8']),
            Expr::Var(name) => self.has(name, Assumption::Even),
            Expr::Neg(a) => self.is_even(a),
            Expr::Add(a, b) | Expr::Sub(a, b) => {
                (self.is_even(a) && self.is_even(b)) || (self.is_odd(a) && self.is_odd(b))
            }
            Expr::Mul(a, b) => {
                (self.is_even(a) && self.is_integer(b)) || (self.is_integer(a) && self.is_even(b))
            }
            _ => false,
        }
    }

    pub fn is_odd(&self, expr: &Expr) -> bool {
        match expr {
            Expr::Num(v) => {
                v.abs() < 9_007_199_254_740_992.0 && v.abs() % 2.0 == 1.0
            }
            Expr::ExactInt(s) => s.ends_with(['1','3','5','7','9']),
            Expr::Var(name) => self.has(name, Assumption::Odd),
            Expr::Neg(a) => self.is_odd(a),
            Expr::Add(a, b) | Expr::Sub(a, b) => {
                (self.is_even(a) && self.is_odd(b)) || (self.is_odd(a) && self.is_even(b))
            }
            Expr::Mul(a, b) => self.is_odd(a) && self.is_odd(b),
            _ => false,
        }
    }
}

/// Simplify an expression using mathematical assumptions, exact radical extraction
/// (e.g. `sqrt(12) -> 2*sqrt(3)`), and exact trigonometric values at multiples of `pi/6` and `pi/4`.
pub fn simplify_with_assumptions(expr: &Expr, ctx: &AssumptionContext) -> Expr {
    let pre = simplify_exact_pass(expr, ctx);
    let base = simplify_in_domain(&pre,ctx);
    logs::shorter(simplify_exact_pass(&base, ctx), ctx)
}

fn simplify_exact_pass(expr: &Expr, ctx: &AssumptionContext) -> Expr {
    match expr {
        Expr::Neg(a) => Expr::Neg(Box::new(simplify_exact_pass(a, ctx))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(simplify_exact_pass(a, ctx)),
            Box::new(simplify_exact_pass(b, ctx)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(simplify_exact_pass(a, ctx)),
            Box::new(simplify_exact_pass(b, ctx)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(simplify_exact_pass(a, ctx)),
            Box::new(simplify_exact_pass(b, ctx)),
        ),
        Expr::Div(a, b) => {
            let sa = simplify_exact_pass(a, ctx);
            let sb = simplify_exact_pass(b, ctx);
            if sa == sb && ctx.is_nonzero(&sb) {
                return Expr::Num(1.0);
            }
            Expr::Div(Box::new(sa), Box::new(sb))
        }
        Expr::Abs(a) => {
            let sa = simplify_exact_pass(a, ctx);
            if ctx.is_non_negative(&sa) {
                sa
            } else if ctx.is_negative(&sa) {
                Expr::Neg(Box::new(sa))
            } else {
                Expr::Abs(Box::new(sa))
            }
        }
        Expr::Pow(base, exp) => {
            let sb = simplify_exact_pass(base, ctx);
            let se = simplify_exact_pass(exp, ctx);
            // (-1)^n with even/odd n
            if is_minus_one(&sb) {
                if ctx.is_even(&se) {
                    return Expr::Num(1.0);
                }
                if ctx.is_odd(&se) {
                    return Expr::Num(-1.0);
                }
            }
            // sqrt(a)^2 -> a ONLY when a >= 0 in the current assumption context
            if let Expr::Call(name, inner) = &sb
                && name == "sqrt"
                && matches!(se, Expr::Num(2.0))
                && ctx.is_non_negative(inner)
            {
                return inner.as_ref().clone();
            }
            // x^0 = 1 when x != 0
            if matches!(se, Expr::Num(v) if v == 0.0) && ctx.is_nonzero(&sb) {
                return Expr::Num(1.0);
            }
            Expr::Pow(Box::new(sb), Box::new(se))
        }
        Expr::Call(name, arg) => {
            let sa = simplify_exact_pass(arg, ctx);
            match name.as_str() {
                "sqrt" => simplify_sqrt(&sa, ctx),
                "exp" if matches!(&sa, Expr::Call(f,x) if f=="ln" && ctx.is_positive(x)) => {
                    let Expr::Call(_, x) = sa else { unreachable!() };
                    *x
                }
                "sign" | "sgn" if ctx.is_positive(&sa) => Expr::Num(1.),
                "sign" | "sgn" if ctx.is_negative(&sa) => Expr::Num(-1.),
                "ln" => {
                    if let Expr::Call(inner, x) = &sa
                        && inner == "exp" && ctx.is_real(x) {
                            return (**x).clone();
                        }
                    if let Expr::Pow(base, exp) = &sa
                        && matches!(base.as_ref(), Expr::Var(v) if v == "e") && ctx.is_real(exp) {
                            return (**exp).clone();
                        }
                    Expr::Call(name.clone(), Box::new(sa))
                }
                "sin" | "cos" | "tan" => {
                    if let Expr::Mul(l, r) = &sa {
                        for (p, k) in [(l, r), (r, l)] {
                            if matches!(p.as_ref(), Expr::Var(v) if v == "pi" || v == "π") {
                                if name != "cos" && ctx.is_integer(k) { return Expr::Num(0.); }
                                if name == "cos" && ctx.is_even(k) { return Expr::Num(1.); }
                                if name == "cos" && ctx.is_odd(k) { return Expr::Num(-1.); }
                            }
                        }
                    }
                    if let Some(exact) = exact_trig_pi_multiple(name, &sa) {
                        exact
                    } else {
                        Expr::Call(name.clone(), Box::new(sa))
                    }
                }
                _ => Expr::Call(name.clone(), Box::new(sa)),
            }
        }
        _ => expr.clone(),
    }
}

fn is_minus_one(expr: &Expr) -> bool {
    match expr {
        Expr::Num(v) => *v == -1.0,
        Expr::Neg(inner) => matches!(inner.as_ref(), Expr::Num(v) if *v == 1.0),
        _ => false,
    }
}

fn simplify_sqrt(arg: &Expr, ctx: &AssumptionContext) -> Expr {
    // sqrt(x^(2k)) = |x^k|. Keep the absolute value for odd k
    // unless the sign is known, and never extend through a pole.
    if let Expr::Pow(base, exp) = arg
        && let Expr::Num(n) = exp.as_ref()
        && (4.0..=128.0).contains(n) && n % 2.0 == 0.0 && ctx.is_real(base)
    {
        let half = Expr::Pow(base.clone(), Box::new(Expr::Num(n / 2.)));
        return if ctx.is_non_negative(&half) || ctx.is_non_negative(base) {
            half
        } else if ctx.is_negative(&half) {
            Expr::Neg(Box::new(half))
        } else {
            Expr::Abs(Box::new(half))
        };
    }
    // sqrt(x^2) with assumptions
    if let Expr::Pow(base, exp) = arg
        && matches!(exp.as_ref(), Expr::Num(v) if *v == 2.0) {
            if ctx.is_non_negative(base) {
                return (**base).clone();
            }
            if ctx.is_negative(base) {
                return Expr::Neg(base.clone());
            }
            if ctx.is_real(base) {
                return Expr::Abs(base.clone());
            }
        }
    // Exact integer radical reduction: sqrt(12) -> 2*sqrt(3)
    if let Expr::Num(v) = arg
        && *v >= 0.0 && v.fract() == 0.0 && *v < 1e12 {
            let n = v.round() as u64;
            if n == 0 {
                return Expr::Num(0.0);
            }
            let (out, rem) = extract_square_factor(n);
            if rem == 1 {
                return Expr::Num(out as f64);
            }
            if out > 1 {
                return Expr::Mul(
                    Box::new(Expr::Num(out as f64)),
                    Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Num(rem as f64)))),
                );
            }
        }
    Expr::Call("sqrt".into(), Box::new(arg.clone()))
}

fn extract_square_factor(n: u64) -> (u64, u64) {
    let (k, m) = crate::number_theory::square_part(i128::from(n));
    (k as u64, m as u64)
}

/// Extract `k` such that `expr == k * pi` where `k` is a `Rational`.
fn extract_pi_rational(expr: &Expr) -> Option<Rational> {
    match expr {
        Expr::Num(v) if *v == 0.0 => Some(Rational::from_int(0)),
        Expr::Var(name) if name == "pi" => Some(Rational::from_int(1)),
        Expr::Neg(a) => Some(-extract_pi_rational(a)?),
        Expr::Mul(a, b) => {
            if matches!(a.as_ref(), Expr::Var(v) if v == "pi") {
                expr_rational(b)
            } else if matches!(b.as_ref(), Expr::Var(v) if v == "pi") {
                expr_rational(a)
            } else {
                None
            }
        }
        Expr::Div(a, b) => {
            let num = extract_pi_rational(a)?;
            let den = expr_rational(b)?;
            num / den
        }
        _ => None,
    }
}

fn expr_rational(expr: &Expr) -> Option<Rational> {
    match expr {
        Expr::Num(v) => Rational::from_f64_exact(*v),
        Expr::Neg(a) => Some(-expr_rational(a)?),
        Expr::Div(a, b) => expr_rational(a)? / expr_rational(b)?,
        _ => None,
    }
}

/// Evaluate `sin`, `cos`, `tan` at exact rational multiples of `pi` (multiples of `pi/6` and `pi/4`).
pub(crate) fn exact_trig_pi_multiple(func: &str, arg: &Expr) -> Option<Expr> {
    let q = extract_pi_rational(arg)?;
    // Reduce q modulo 2 (since trig period is 2*pi)
    let two = Rational::from_int(2);
    // Express q in 12ths of pi: q * 12
    let scaled = (q * Rational::from_int(12))?;
    if scaled.den != 1 {
        return None;
    }
    let m = scaled.num.rem_euclid(24);
    let _ = two;

    let sqrt2 = || Expr::Call("sqrt".into(), Box::new(Expr::Num(2.0)));
    let sqrt3 = || Expr::Call("sqrt".into(), Box::new(Expr::Num(3.0)));
    let half = || rational_to_expr(Rational::new(1, 2).unwrap());
    let neg_half = || rational_to_expr(Rational::new(-1, 2).unwrap());
    let half_sqrt2 = || Expr::Div(Box::new(sqrt2()), Box::new(Expr::Num(2.0)));
    let neg_half_sqrt2 = || Expr::Neg(Box::new(half_sqrt2()));
    let half_sqrt3 = || Expr::Div(Box::new(sqrt3()), Box::new(Expr::Num(2.0)));
    let neg_half_sqrt3 = || Expr::Neg(Box::new(half_sqrt3()));

    match func {
        "sin" => match m {
            0 | 12 => Some(Expr::Num(0.0)),
            2 | 10 => Some(half()),
            3 | 9 => Some(half_sqrt2()),
            4 | 8 => Some(half_sqrt3()),
            6 => Some(Expr::Num(1.0)),
            14 | 22 => Some(neg_half()),
            15 | 21 => Some(neg_half_sqrt2()),
            16 | 20 => Some(neg_half_sqrt3()),
            18 => Some(Expr::Num(-1.0)),
            _ => None,
        },
        "cos" => match m {
            0 => Some(Expr::Num(1.0)),
            2 | 22 => Some(half_sqrt3()),
            3 | 21 => Some(half_sqrt2()),
            4 | 20 => Some(half()),
            6 | 18 => Some(Expr::Num(0.0)),
            8 | 16 => Some(neg_half()),
            9 | 15 => Some(neg_half_sqrt2()),
            10 | 14 => Some(neg_half_sqrt3()),
            12 => Some(Expr::Num(-1.0)),
            _ => None,
        },
        "tan" => match m {
            0 | 12 => Some(Expr::Num(0.0)),
            2 | 14 => Some(Expr::Div(Box::new(sqrt3()), Box::new(Expr::Num(3.0)))),
            3 | 15 => Some(Expr::Num(1.0)),
            4 | 16 => Some(sqrt3()),
            8 | 20 => Some(Expr::Neg(Box::new(sqrt3()))),
            9 | 21 => Some(Expr::Num(-1.0)),
            10 | 22 => Some(Expr::Neg(Box::new(Expr::Div(
                Box::new(sqrt3()),
                Box::new(Expr::Num(3.0)),
            )))),
            _ => None,
        },
        _ => None,
    }
}
