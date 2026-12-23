//! Leading monomials at positive infinity, ordered by their logarithms.
use super::LimitResult;
use crate::cas::Expr;
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::{Rational as Q, eval_exact_rational};
use std::collections::HashMap;

// x^(a x) exp(b x) x^c log(x)^d log(log(x))^e
type Order = [Q; 5];
fn zero() -> Order {
    [Q::from_int(0); 5]
}
struct Term {
    order: Order,
    coefficient: Option<Q>,
    sign: i128,
}

impl Term {
    fn unit(i: usize, power: Q) -> Self {
        let mut order = zero();
        order[i] = power;
        Self {
            order,
            coefficient: Some(Q::from_int(1)),
            sign: 1,
        }
    }
    fn negate(mut self) -> Option<Self> {
        self.sign *= -1;
        self.coefficient = match self.coefficient {
            Some(c) => Some((Q::from_int(0) - c)?),
            None => None,
        };
        Some(self)
    }
}

fn lead(e: &Expr, x: &str) -> Option<Term> {
    use Expr::*;
    let var = |e: &Expr| matches!(e,Var(v) if v==x);
    let int = Q::from_int;
    let exact = |e| eval_exact_rational(e, &HashMap::new());
    match e {
        Var(v) if v == x => Some(Term::unit(2, int(1))),
        Neg(a) => lead(a, x)?.negate(),
        Add(a, b) | Sub(a, b) => {
            let l = lead(a, x)?;
            let r = lead(b, x)?;
            let r = if matches!(e, Sub(..)) { r.negate()? } else { r };
            match l.order.cmp(&r.order) {
                std::cmp::Ordering::Greater => Some(l),
                std::cmp::Ordering::Less => Some(r),
                std::cmp::Ordering::Equal => {
                    let c = (l.coefficient? + r.coefficient?)?;
                    // Cancellation requires lower order terms.
                    (!c.is_zero()).then_some(Term {
                        order: l.order,
                        coefficient: Some(c),
                        sign: c.num.signum(),
                    })
                }
            }
        }
        Div(a, b) | Mul(a, b) => {
            let mut l = lead(a, x)?;
            let r = lead(b, x)?;
            let divide = matches!(e, Div(..));
            for (v, w) in l.order.iter_mut().zip(r.order) {
                *v = if divide { (*v - w)? } else { (*v + w)? };
            }
            l.coefficient = l
                .coefficient
                .zip(r.coefficient)
                .and_then(|(a, b)| if divide { a / b } else { a * b });
            l.sign *= r.sign;
            Some(l)
        }
        Factorial(a) if var(a) => {
            // Stirling, with the irrational multiplier left unspecified.
            let mut t = Term::unit(0, int(1));
            t.order[1] = int(-1);
            t.order[2] = Q::new(1, 2)?;
            t.coefficient = None;
            Some(t)
        }
        Pow(a, b) if var(a) && var(b) => Some(Term::unit(0, int(1))),
        Pow(a, b) if var(a) => Some(Term::unit(2, exact(b)?)),
        Pow(a, b) if matches!(&**a,Var(v) if v=="e") => exponential(b, x),
        Call(f, a) if f == "exp" => exponential(a, x),
        Call(f, a) if var(a) && matches!(f.as_str(), "sqrt" | "cbrt") => {
            Some(Term::unit(2, Q::new(1, if f == "sqrt" { 2 } else { 3 })?))
        }
        Call(f, a) if f == "ln" => {
            let t = lead(a, x)?;
            if t.sign < 0 || t.order[..2] != zero()[..2] {
                return None;
            }
            let i = t.order.iter().position(|p| !p.is_zero())?;
            if i >= 4 {
                return None;
            }
            let mut u = Term::unit(i + 1, int(1));
            u.coefficient = Some(t.order[i]);
            u.sign = t.order[i].num.signum();
            Some(u)
        }
        Num(_) | ExactInt(_) => {
            let c = exact(e)?;
            (!c.is_zero()).then_some(Term {
                order: zero(),
                coefficient: Some(c),
                sign: c.num.signum(),
            })
        }
        _ => None,
    }
}

fn exponential(a: &Expr, x: &str) -> Option<Term> {
    let p = UniPoly::from_expr(a, x)?;
    (p.degree() == 1 && p.coeffs[0].is_zero()).then(|| Term::unit(1, p.coeffs[1]))
}

pub(super) fn positive_infinity(e: &Expr, x: &str) -> Option<LimitResult> {
    use Expr::*;
    if let Div(a, b) = e
        && let Factorial(v) = &**b
        && let Pow(base, p) = &**a
        && matches!(&**v,Var(s) if s==x)
        && p == v
        && matches!(&**base,Num(c) if c.is_finite() && *c>0.)
    {
        return Some(LimitResult::Symbolic(Num(0.)));
    }
    // (x^n + c x^(n-1) + ... )^(1/n) - x = c/n + O(1/x).
    if let Sub(a, b) = e
        && let Some(line) = UniPoly::from_expr(b, x)
        && line.degree() == 1
    {
        let (body, n) = match &**a {
            Call(f, u) if f == "sqrt" || f == "cbrt" => (u, if f == "sqrt" { 2 } else { 3 }),
            Pow(u, p) => {
                let q = eval_exact_rational(p, &HashMap::new())?;
                if q.num != 1 || !(2..=64).contains(&q.den) {
                    return None;
                }
                (u, q.den as usize)
            }
            _ => return None,
        };
        let p = UniPoly::from_expr(body, x)?;
        let k = line.leading_coeff();
        if p.degree() == n
            && (n % 2 == 1 || k.num > 0)
            && p.leading_coeff() == k.pow_i32(n as i32)?
        {
            let derivative = (Q::from_int(n as i128) * k.pow_i32(n as i32 - 1)?)?;
            let c = ((p.coeffs[n - 1] / derivative)? - line.coeffs[0])?;
            return Some(LimitResult::Symbolic(rational_to_expr(c)));
        }
    }
    let t = lead(e, x)?;
    Some(if t.order < zero() {
        LimitResult::Symbolic(Num(0.))
    } else if t.order == zero() {
        LimitResult::Symbolic(rational_to_expr(t.coefficient?))
    } else if t.sign > 0 {
        LimitResult::PosInfinity
    } else {
        LimitResult::NegInfinity
    })
}

// Compare log(a^P/b^Q) coefficient by coefficient. Compare rational
// bases with a common exponent exactly, without computing either power.
fn exponential_ratio(a: &Expr, b: &Expr, x: &str, negative: bool) -> Option<LimitResult> {
    use Expr::*;
    let parts = |v: &Expr| match v {
        Pow(base, p) => {
            let base = if matches!(&**base,Var(v) if v=="e") {
                None
            } else {
                Some(eval_exact_rational(base, &HashMap::new()).filter(|q| q.num > 0)?)
            };
            Some((base, UniPoly::from_expr(p, x)?))
        }
        Call(f, p) if f == "exp" => Some((None, UniPoly::from_expr(p, x)?)),
        _ => None,
    };
    let ((u, p), (v, q)) = (parts(a)?, parts(b)?);
    let one = Q::from_int(1);
    for i in (0..=p.degree().max(q.degree())).rev() {
        let c = p.coeffs.get(i).copied().unwrap_or(Q::from_int(0));
        let d = q.coeffs.get(i).copied().unwrap_or(Q::from_int(0));
        let sign = if u == v {
            (c - d)?.signum()
                * match u {
                    None => 1,
                    Some(k) => (k - one)?.signum(),
                }
        } else if c == d && c.is_zero() {
            0
        } else {
            let (u, v) = (u?, v?);
            if c == d {
                c.signum() * (u - v)?.signum()
            } else {
                let power = |k: Q, n: Q, m: Q| {
                    let j = n.num.checked_mul(m.den)?;
                    if j.unsigned_abs() > 128 {
                        return None;
                    }
                    k.pow_i32(j as i32)
                };
                (power(u, c, d)? - power(v, d, c)?)?.signum()
            }
        };
        if sign != 0 {
            if i == 0 {
                return None;
            }
            return Some(if (sign > 0) ^ (negative && i % 2 == 1) {
                LimitResult::PosInfinity
            } else {
                LimitResult::Symbolic(Num(0.))
            });
        }
    }
    Some(LimitResult::Symbolic(Num(1.)))
}

// Rational functions are continuous and monotone on a sufficiently small
// punctured half-interval. Their order determines whether a phase escapes
// and whether the envelope vanishes. No sampling of a periodic function.
fn rational_order(e: &Expr, x: &str, point: super::LimitPoint) -> Option<i64> {
    use super::LimitPoint::*;
    use Expr::*;
    let at = match point {
        Finite(a) | Left(a) | Right(a) => Some(Q::from_f64_exact(a)?),
        _ => None,
    };
    if let Some(mut p) = UniPoly::from_expr(e, x) {
        if p.is_zero() {
            return None;
        }
        let Some(a) = at else {
            return Some(p.degree() as i64);
        };
        let mut k = 0;
        while p.eval_rational(a)?.is_zero() {
            k -= 1;
            p = p.derivative()?;
        }
        return Some(k);
    }
    let ord = |u| rational_order(u, x, point);
    match e {
        Mul(a, b) => ord(a)?.checked_add(ord(b)?),
        Div(a, b) => ord(a)?.checked_sub(ord(b)?),
        Neg(a) | Abs(a) => ord(a),
        Pow(a, b) => {
            let n = eval_exact_rational(b, &HashMap::new())?;
            if n.den != 1 {
                return None;
            }
            ord(a)?.checked_mul(i64::try_from(n.num).ok()?)
        }
        _ => None,
    }
}

// Logarithms and real powers of eventually positive polynomials,
// and exponentials of polynomials, are continuous on a tail.
// Only the sign of the growth order is needed for squeezing.
fn magnitude(e: &Expr, x: &str, point: super::LimitPoint) -> Option<i64> {
    use super::LimitPoint::*;
    use Expr::*;
    if let Some(k) = rational_order(e, x, point) {
        return Some(k);
    }
    if !matches!(point, PosInfinity | NegInfinity) {
        return None;
    }
    let (f, u) = match e {
        Call(f, u) => (f.as_str(), u),
        Pow(a, u) if matches!(&**a,Var(v) if v=="e") => ("exp", u),
        _ => return None,
    };
    let p = UniPoly::from_expr(u, x)?;
    if p.degree() == 0 {
        return None;
    }
    let positive = (p.leading_coeff().num > 0) ^ (point == NegInfinity && p.degree() % 2 == 1);
    match f {
        "exp" => Some(if positive { 1 } else { -1 }),
        "ln" | "sqrt" if positive => Some(1),
        "cbrt" | "sinh" | "cosh" => Some(1),
        "arctan" | "tanh" => Some(0),
        _ => None,
    }
}

pub(super) fn structural(e: &Expr, x: &str, point: super::LimitPoint) -> Option<LimitResult> {
    use super::LimitPoint::*;
    use Expr::*;
    let ord = |u| magnitude(u, x, point);
    if let Div(a, b) = e {
        if matches!(point, PosInfinity | NegInfinity)
            && let Some(answer) = exponential_ratio(a, b, x, point == NegInfinity)
        {
            return Some(answer);
        }
        if let Add(u, v) | Sub(u, v) = &**a
            && u == b
            && ord(b)? > 0
            && matches!(&**v,Call(f,t) if matches!(f.as_str(),"sin"|"cos") && ord(t).is_some())
        {
            return Some(LimitResult::Symbolic(Num(1.)));
        }
    }
    let oscillates = |wave: &Expr, amplitude: i64| {
        let Call(f, phase) = wave else {
            return None;
        };
        if !matches!(f.as_str(), "sin" | "cos") || magnitude(phase, x, point)? <= 0 {
            return None;
        }
        // Along phases pi/2+2k*pi and 3pi/2+2k*pi (shifted for cos),
        // the two subsequences have opposite signs and nonzero magnitude.
        Some(if amplitude < 0 {
            LimitResult::Symbolic(Num(0.))
        } else {
            LimitResult::Undefined(
                "Limit mevcut değil (salınım, iki alt dizinin limitleri farklı)".into(),
            )
        })
    };
    match e {
        Mul(a, b) => {
            for (amp, wave) in [(a, b), (b, a)] {
                if let Some(k) = ord(amp) {
                    if let Call(f, u) = &**wave
                        && matches!(f.as_str(), "floor" | "ceil")
                        && k < 0
                        && let Div(c, d) = &**u
                        && d == amp
                        && !super::contains_var_calc(c, x)
                    {
                        return Some(LimitResult::Symbolic(*c.clone()));
                    }
                    if let Some(l) = oscillates(wave, k) {
                        return Some(l);
                    }
                }
            }
            None
        }
        Div(a, b) => oscillates(a, ord(b)?.checked_neg()?),
        _ => oscillates(e, 0),
    }
}
