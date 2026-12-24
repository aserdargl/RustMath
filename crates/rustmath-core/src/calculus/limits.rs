//! Exact limits by structural recursion.
//!
//! The limit point is moved to `s -> 0+` (`x = a + s`, `x = a - s`, `x = 1/s`, `x = -1/s`),
//! then limits are propagated bottom-up through the expression tree. Indeterminate forms are
//! resolved symbolically: `0/0` and `∞/∞` by L'Hôpital's rule (with exact polynomial
//! leading terms first), `0·∞` by rewriting as a quotient, `∞-∞` by factoring out the
//! dominant term, and `1^∞`, `0^0`, `∞^0` through `exp(g ln f)`. Finite results stay exact
//! expressions (`e`, `e^{2}`, `\frac{1}{2}`, `\frac{\pi}{2}`), so callers can print them
//! symbolically. When a step cannot be decided the engine answers `None` and the caller
//! falls back to the numeric limit routines.

use std::collections::HashMap;

use super::{contains_var_calc, substitute, LimitPoint, LimitResult};
use crate::cas::{differentiate, eval, simplify, Expr};

const S: &str = "__lim_s";
const MAX_DEPTH: u32 = 24;

#[derive(Clone, Debug)]
enum Lim {
    Fin(Expr),
    PInf,
    NInf,
    /// Bounded but oscillating (e.g. `sin(1/s)`).
    Bounded,
    Unknown,
}

fn s() -> Expr {
    Expr::Var(S.into())
}

fn num(e: &Expr) -> Option<f64> {
    eval(e, &HashMap::new()).ok().filter(|v| v.is_finite())
}

fn sample(e: &Expr, at: f64) -> Option<f64> {
    let env = HashMap::from([(S.to_string(), at)]);
    eval(e, &env).ok().filter(|v| v.is_finite())
}

/// Sign of `e` as `s -> 0+`, when several small samples agree.
fn sign_near_zero(e: &Expr) -> Option<f64> {
    let signs: Vec<f64> = [1e-3, 1e-5, 1e-7, 1e-9]
        .iter()
        .filter_map(|&h| sample(e, h))
        .filter(|v| *v != 0.0)
        .map(f64::signum)
        .collect();
    (signs.len() >= 2 && signs.iter().all(|v| *v == signs[0])).then(|| signs[0])
}

fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}
fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}
fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
fn neg(a: Expr) -> Expr {
    Expr::Neg(Box::new(a))
}
fn one() -> Expr {
    Expr::Num(1.0)
}

fn fin(e: Expr) -> Lim {
    Lim::Fin(simplify(&e))
}

fn is_zero(e: &Expr) -> bool {
    num(e) == Some(0.0)
}

fn negate(l: Lim) -> Lim {
    match l {
        Lim::Fin(v) => fin(neg(v)),
        Lim::PInf => Lim::NInf,
        Lim::NInf => Lim::PInf,
        other => other,
    }
}

fn inf_with_sign(sign: f64) -> Lim {
    if sign > 0.0 { Lim::PInf } else { Lim::NInf }
}

/// `exp(v)` written as `e^{v}` so that `e^{1}` prints as `e`.
fn exp_of(v: Expr) -> Expr {
    simplify(&Expr::Pow(Box::new(Expr::Var("e".into())), Box::new(v)))
}

/// Truncated generalized power series `Σ c_i s^{p_i}` (real exponents, ascending) that is
/// exact for all powers below `valid_to`.
#[derive(Clone, Debug)]
struct Series {
    terms: Vec<(Expr, f64)>,
    valid_to: f64,
}

const SERIES_TERMS: usize = 8;
const EPS_POW: f64 = 1e-9;

impl Series {
    fn constant(c: Expr) -> Self {
        Series { terms: vec![(c, 0.0)], valid_to: f64::INFINITY }
    }

    fn normalise(mut terms: Vec<(Expr, f64)>, valid_to: f64) -> Self {
        terms.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut out: Vec<(Expr, f64)> = Vec::new();
        for (c, p) in terms {
            if p >= valid_to - EPS_POW {
                continue;
            }
            match out.last_mut() {
                Some((lc, lp)) if (*lp - p).abs() < EPS_POW => {
                    let sum = simplify(&add(lc.clone(), c.clone()));
                    // Irrational coefficients that cancel leave rounding dust, not a term.
                    let size = num(lc).unwrap_or(0.0).abs() + num(&c).unwrap_or(0.0).abs();
                    *lc = if num(&sum).is_some_and(|v| v.abs() <= 1e-14 * size) { Expr::Num(0.0) } else { sum };
                }
                _ => out.push((c, p)),
            }
        }
        out.retain(|(c, _)| num(c) != Some(0.0));
        let mut valid_to = valid_to;
        if out.len() > SERIES_TERMS {
            valid_to = out[SERIES_TERMS].1;
            out.truncate(SERIES_TERMS);
        }
        Series { terms: out, valid_to }
    }

    fn lead_pow(&self) -> f64 {
        self.terms.first().map_or(self.valid_to, |t| t.1)
    }

    fn neg(&self) -> Self {
        Series {
            terms: self.terms.iter().map(|(c, p)| (simplify(&neg(c.clone())), *p)).collect(),
            valid_to: self.valid_to,
        }
    }

    fn add(&self, o: &Self) -> Self {
        let mut t = self.terms.clone();
        t.extend(o.terms.iter().cloned());
        Self::normalise(t, self.valid_to.min(o.valid_to))
    }

    fn mul(&self, o: &Self) -> Self {
        let valid = (self.lead_pow() + o.valid_to).min(o.lead_pow() + self.valid_to);
        let mut t = Vec::new();
        for (a, pa) in &self.terms {
            for (b, pb) in &o.terms {
                t.push((simplify(&mul(a.clone(), b.clone())), pa + pb));
            }
        }
        Self::normalise(t, valid)
    }

    /// `self^k` for a constant real `k` via `(c s^p)^k (1 + r)^k = Σ binom(k, j) r^j`.
    fn pow(&self, k: f64) -> Option<Self> {
        let (c, p) = self.terms.first()?.clone();
        let cv = num(&c);
        if k.fract() != 0.0 && !cv.is_some_and(|v| v > 0.0) {
            return None;
        }
        if k.fract() == 0.0 && (0.0..=16.0).contains(&k) {
            let mut out = Series::constant(one());
            for _ in 0..k as u32 {
                out = out.mul(self);
            }
            return Some(out);
        }
        // r = Σ (c_i / c) s^{p_i - p}, all exponents > 0
        let r = Series::normalise(
            self.terms[1..]
                .iter()
                .map(|(ci, pi)| (simplify(&div(ci.clone(), c.clone())), pi - p))
                .collect(),
            self.valid_to - p,
        );
        let mut sum = Series::constant(one());
        let mut r_pow = Series::constant(one());
        let mut binom = 1.0_f64;
        for j in 1..=SERIES_TERMS {
            if r.terms.is_empty() {
                break;
            }
            binom *= (k - (j as f64 - 1.0)) / j as f64;
            r_pow = r_pow.mul(&r);
            let term = Series {
                terms: r_pow.terms.iter().map(|(ci, pi)| (simplify(&mul(Expr::Num(binom), ci.clone())), *pi)).collect(),
                valid_to: r_pow.valid_to,
            };
            sum = sum.add(&term);
        }
        // Truncation after SERIES_TERMS powers of r.
        let r_min = r.terms.first().map_or(f64::INFINITY, |t| t.1);
        let valid = sum.valid_to.min(r.valid_to).min(r_min * (SERIES_TERMS as f64 + 1.0));
        let front = Series::constant(simplify(&Expr::Pow(Box::new(c), Box::new(Expr::Num(k)))));
        let shifted = Series {
            terms: front.terms.iter().map(|(ci, _)| (ci.clone(), p * k)).collect(),
            valid_to: f64::INFINITY,
        };
        Some(shifted.mul(&Series { terms: sum.terms, valid_to: valid }))
    }
}

/// `Σ a_j r^j` (`a_0` included) for a series `r` without constant term; `coeff(j)` is exact.
fn compose(r: &Series, coeff: impl Fn(usize) -> Expr) -> Series {
    let mut sum = Series::constant(coeff(0));
    if is_zero(&sum.terms[0].0) {
        sum.terms.clear();
    }
    if r.terms.is_empty() {
        sum.valid_to = r.valid_to;
        return sum;
    }
    let mut power = Series::constant(one());
    for j in 1..=SERIES_TERMS {
        power = power.mul(r);
        let c = coeff(j);
        if !is_zero(&c) {
            sum = sum.add(&power.mul(&Series::constant(c)));
        }
    }
    sum.valid_to = sum.valid_to.min(r.valid_to).min(r.lead_pow() * (SERIES_TERMS as f64 + 1.0));
    let valid = sum.valid_to;
    Series::normalise(sum.terms, valid)
}

/// Taylor composition `f(u)` for functions analytic at the limit of `u`.
fn call_series(f: &str, u: &Series) -> Option<Series> {
    if f == "sqrt" {
        return u.pow(0.5);
    }
    if u.lead_pow() < -EPS_POW || u.valid_to <= EPS_POW {
        return None;
    }
    let (c0, rest): (Vec<_>, Vec<_>) = u.terms.iter().cloned().partition(|t| t.1.abs() < EPS_POW);
    let r = Series { terms: rest, valid_to: u.valid_to };
    let c0 = c0.into_iter().next().map_or(Expr::Num(0.0), |t| t.0);
    let c = num(&c0)?;
    let factorial = |j: usize| (1..=j).map(|k| k as f64).product::<f64>();
    let ratio = |n: f64, d: f64| simplify(&div(Expr::Num(n), Expr::Num(d)));
    let sin_r = || compose(&r, |j| if j % 2 == 1 { ratio(if j % 4 == 1 { 1.0 } else { -1.0 }, factorial(j)) } else { Expr::Num(0.0) });
    let cos_r = || compose(&r, |j| if j % 2 == 0 { ratio(if j % 4 == 0 { 1.0 } else { -1.0 }, factorial(j)) } else { Expr::Num(0.0) });
    let exp_r = |sign: f64| compose(&r, |j| ratio(if j % 2 == 1 { sign } else { 1.0 }, factorial(j)));
    let at = |g: &str| {
        let e = simplify(&Expr::Call(g.into(), Box::new(c0.clone())));
        Series::constant(if num(&e).is_some_and(|v| v.abs() < 1e-14) { Expr::Num(0.0) } else { e })
    };
    let sin = || if c == 0.0 { sin_r() } else { at("sin").mul(&cos_r()).add(&at("cos").mul(&sin_r())) };
    let cos = || if c == 0.0 { cos_r() } else { at("cos").mul(&cos_r()).add(&at("sin").mul(&sin_r()).neg()) };
    let exp = |sign: f64| {
        let front = if c == 0.0 { one() } else { exp_of(if sign > 0.0 { c0.clone() } else { neg(c0.clone()) }) };
        Series::constant(front).mul(&exp_r(sign))
    };
    let half = Series::constant(Expr::Num(0.5));
    Some(match f {
        "sin" => sin(),
        "cos" => cos(),
        "tan" => sin().mul(&cos().pow(-1.0)?),
        "cot" => cos().mul(&sin().pow(-1.0)?),
        "sec" => cos().pow(-1.0)?,
        "csc" => sin().pow(-1.0)?,
        "exp" => exp(1.0),
        "sinh" => exp(1.0).add(&exp(-1.0).neg()).mul(&half),
        "cosh" => exp(1.0).add(&exp(-1.0)).mul(&half),
        "tanh" => exp(1.0).add(&exp(-1.0).neg()).mul(&exp(1.0).add(&exp(-1.0)).pow(-1.0)?),
        "ln" if c > 0.0 => {
            let scaled = r.mul(&Series::constant(simplify(&div(one(), c0.clone()))));
            let tail = compose(&scaled, |j| if j == 0 { Expr::Num(0.0) } else { ratio(if j % 2 == 1 { 1.0 } else { -1.0 }, j as f64) });
            at("ln").add(&tail)
        }
        "arctan" | "atan" if c == 0.0 => {
            compose(&r, |j| if j % 2 == 1 { ratio(if j % 4 == 1 { 1.0 } else { -1.0 }, j as f64) } else { Expr::Num(0.0) })
        }
        "arcsin" | "asin" if c == 0.0 => compose(&r, |j| {
            if j % 2 == 0 {
                return Expr::Num(0.0);
            }
            // (2m)! / (4^m (m!)² (2m+1))
            let m = (j - 1) / 2;
            ratio(factorial(2 * m), 4f64.powi(m as i32) * factorial(m).powi(2) * j as f64)
        }),
        _ => return None,
    })
}

/// Series in `s` of sums, products, quotients, constant powers and analytic functions.
fn series(e: &Expr) -> Option<Series> {
    if !spend(1) {
        return None;
    }
    if !contains_var_calc(e, S) {
        return num(e).map(|_| Series::constant(e.clone()));
    }
    match e {
        Expr::Var(v) if v == S => Some(Series { terms: vec![(one(), 1.0)], valid_to: f64::INFINITY }),
        Expr::Neg(a) => series(a).map(|x| x.neg()),
        Expr::Add(a, b) => Some(series(a)?.add(&series(b)?)),
        Expr::Sub(a, b) => Some(series(a)?.add(&series(b)?.neg())),
        Expr::Mul(a, b) => Some(series(a)?.mul(&series(b)?)),
        Expr::Div(a, b) => Some(series(a)?.mul(&series(b)?.pow(-1.0)?)),
        Expr::Pow(base, k) if !contains_var_calc(k, S) => series(base)?.pow(num(k)?),
        Expr::Pow(base, k) if matches!(base.as_ref(), Expr::Var(v) if v == "e") => call_series("exp", &series(k)?),
        Expr::Call(f, a) => call_series(f, &series(a)?),
        _ => None,
    }
}

/// Leading term `c·s^p` of an algebraic expression, if it is determined.
fn lead(e: &Expr) -> Option<(Expr, f64)> {
    let x = series(e)?;
    let (c, p) = x.terms.first()?.clone();
    (p < x.valid_to - EPS_POW).then_some((c, p))
}

fn from_lead(c: Expr, p: f64) -> Lim {
    if p > 1e-12 {
        Lim::Fin(Expr::Num(0.0))
    } else if p < -1e-12 {
        match num(&c) {
            Some(v) => inf_with_sign(v),
            None => Lim::Unknown,
        }
    } else {
        Lim::Fin(c)
    }
}

thread_local! {
    static MEMO: std::cell::RefCell<HashMap<String, Lim>> = std::cell::RefCell::new(HashMap::new());
    static WORK: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}
/// Upper bound on sub-limit evaluations per limit; beyond it the engine gives up (`Unknown`).
const WORK_BUDGET: u32 = 2400;

pub(super) fn within_budget(expr: &Expr) -> bool {
    // A short tower of integer powers can still request a huge dense
    // polynomial. Bound the product of degrees on every expansion path.
    fn visit(e: &Expr, left: &mut usize, depth: usize, degrees: usize) -> bool {
        use Expr::*;
        if depth > 40 || *left == 0 {
            return false;
        }
        *left -= 1;
        match e {
            Pow(a, b) if matches!(&**b, Num(n) if (2.0..=24.0).contains(n) && n.fract()==0.) => {
                let Num(n) = **b else {
                    return false;
                };
                let slots = degrees / n as usize;
                slots > 0 && visit(a, left, depth + 1, slots)
            }
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                visit(a, left, depth + 1, degrees) && visit(b, left, depth + 1, degrees)
            }
            Call(_, a) | Neg(a) | Abs(a) | Factorial(a) => visit(a, left, depth + 1, degrees),
            CallMulti(_, args) => args.iter().all(|a| visit(a, left, depth + 1, degrees)),
            _ => {
                let mut fits = true;
                e.map_children(&mut |child| {
                    fits = fits && visit(child, left, depth + 1, degrees);
                    Num(0.)
                });
                fits
            }
        }
    }
    visit(expr, &mut 192, 0, 512)
}

fn spend(cost: u32) -> bool {
    WORK.with(|w| {
        w.set(w.get().saturating_add(cost));
        w.get() <= WORK_BUDGET
    })
}

fn lim0(e: &Expr, depth: u32) -> Lim {
    if depth > MAX_DEPTH || !spend(1) || !within_budget(e) {
        return Lim::Unknown;
    }
    if !contains_var_calc(e, S) {
        return Lim::Fin(e.clone());
    }
    let key = format!("{e:?}");
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let result = lim0_uncached(e, depth);
    if !matches!(result, Lim::Unknown) {
        MEMO.with(|m| m.borrow_mut().insert(key, result.clone()));
    }
    result
}

fn lim0_uncached(e: &Expr, depth: u32) -> Lim {
    let d = depth + 1;
    if matches!(e, Expr::Mul(..) | Expr::Div(..))
        && let Some((sign, dir)) = exp_factor(e, d)
    {
        return if dir > 0 { inf_with_sign(sign) } else { Lim::Fin(Expr::Num(0.0)) };
    }
    if matches!(e, Expr::Add(..) | Expr::Sub(..) | Expr::Mul(..) | Expr::Div(..) | Expr::Pow(..))
        && let Some(x) = series(e)
    {
        match x.terms.first() {
            Some((c, p)) if *p < x.valid_to - EPS_POW => return from_lead(c.clone(), *p),
            // Identically zero, e.g. `0/s²`; or every term up to a positive order cancels.
            None if x.valid_to > EPS_POW => return Lim::Fin(Expr::Num(0.0)),
            _ => {}
        }
    }
    match e {
        Expr::Var(v) if v == S => Lim::Fin(Expr::Num(0.0)),
        Expr::Neg(a) => negate(lim0(a, d)),
        Expr::Add(a, b) => lim_add(e, a, b, false, d),
        Expr::Sub(a, b) => lim_add(e, a, b, true, d),
        Expr::Mul(a, b) => lim_mul(a, b, d),
        Expr::Div(a, b) => lim_div(a, b, d),
        Expr::Pow(a, b) => lim_pow(a, b, d),
        Expr::Abs(a) => match lim0(a, d) {
            Lim::Fin(v) => fin(Expr::Abs(Box::new(v))),
            Lim::PInf | Lim::NInf => Lim::PInf,
            other => other,
        },
        Expr::Call(f, a) => lim_call(f, a, d),
        _ => Lim::Unknown,
    }
}

fn lim_add(whole: &Expr, a: &Expr, b: &Expr, subtract: bool, d: u32) -> Lim {
    let la = lim0(a, d);
    let lb = if subtract { negate(lim0(b, d)) } else { lim0(b, d) };
    match (la, lb) {
        (Lim::Fin(x), Lim::Fin(y)) => fin(add(x, y)),
        (Lim::Fin(_), inf @ (Lim::PInf | Lim::NInf)) | (inf @ (Lim::PInf | Lim::NInf), Lim::Fin(_)) => inf,
        (Lim::PInf, Lim::PInf) => Lim::PInf,
        (Lim::NInf, Lim::NInf) => Lim::NInf,
        (Lim::Bounded, Lim::Fin(_)) | (Lim::Fin(_), Lim::Bounded) | (Lim::Bounded, Lim::Bounded) => Lim::Bounded,
        (Lim::Bounded, inf @ (Lim::PInf | Lim::NInf)) | (inf @ (Lim::PInf | Lim::NInf), Lim::Bounded) => inf,
        (Lim::PInf, Lim::NInf) | (Lim::NInf, Lim::PInf) => {
            // ∞ - ∞: a + b = a (1 + b/a). Simplification may also cancel outright.
            let simplified = simplify(whole);
            if simplified != *whole && !matches!(simplified, Expr::Add(..) | Expr::Sub(..)) {
                return lim0(&simplified, d + 4);
            }
            if let (Expr::Call(fa, ia), Expr::Call(fb, ib)) = (a, b)
                && fa == fb
                && matches!(fa.as_str(), "ln" | "log")
            {
                // ln u ∓ ln v = ln(u/v) or ln(u v)
                let inner = if subtract { div(*ia.clone(), *ib.clone()) } else { mul(*ia.clone(), *ib.clone()) };
                return lim0(&Expr::Call(fa.clone(), Box::new(simplify(&inner))), d + 1);
            }
            // a − ln u = −ln(u e^{−a}), and the exponentials cancel inside.
            if subtract && let Expr::Call(f, u) = b && f == "ln" && !contains_ln(a) {
                let inside = scaled_by_exp(u, a);
                match lim0(&inside, d + 2) {
                    Lim::Fin(v) if num(&v).is_some_and(|v| v > 0.0) => {
                        return fin(neg(Expr::Call("ln".into(), Box::new(v))));
                    }
                    Lim::PInf => return Lim::NInf,
                    Lim::Fin(v) if num(&v) == Some(0.0) => return Lim::PInf,
                    _ => {}
                }
            }
            let b = if subtract { neg(b.clone()) } else { b.clone() };
            let ratio = simplify(&div(b, a.clone()));
            match lim0(&ratio, d + 2) {
                Lim::Fin(r) if num(&r) == Some(-1.0) => {
                    // a (1 + b/a) is 0·∞; L'Hôpital on (1 + b/a) / (1/a).
                    lim_div(&add(one(), ratio), &div(one(), a.clone()), d + 2)
                }
                Lim::Fin(r) => match (num(&r), lim0(a, d)) {
                    (Some(r), Lim::PInf) => inf_with_sign(1.0 + r),
                    (Some(r), Lim::NInf) => inf_with_sign(-(1.0 + r)),
                    _ => Lim::Unknown,
                },
                _ => Lim::Unknown,
            }
        }
        _ => Lim::Unknown,
    }
}

fn lim_mul(a: &Expr, b: &Expr, d: u32) -> Lim {
    let la = lim0(a, d);
    let lb = lim0(b, d);
    let a_finite = matches!(la, Lim::Fin(_));
    match (la, lb) {
        (Lim::Fin(x), Lim::Fin(y)) => fin(mul(x, y)),
        (Lim::Fin(c), inf @ (Lim::PInf | Lim::NInf)) | (inf @ (Lim::PInf | Lim::NInf), Lim::Fin(c)) => {
            match num(&c) {
                Some(0.0) => {
                    // 0·∞: try infinite/(1/zero) first (keeps logarithms in the numerator,
                    // s ln s = ln s / (1/s)), then zero/(1/infinite).
                    let (zero_part, inf_part) = if a_finite { (a, b) } else { (b, a) };
                    // Differentiate the transcendental factor: when the infinite factor is
                    // algebraic use zero/(1/inf), otherwise inf/(1/zero) (s ln s = ln s/(1/s)).
                    let first_zero = lead(inf_part).is_some();
                    let as_zero = || lim_div(zero_part, &div(one(), inf_part.clone()), d + 2);
                    let as_inf = || lim_div(inf_part, &div(one(), zero_part.clone()), d + 2);
                    let first = if first_zero { as_zero() } else { as_inf() };
                    match first {
                        Lim::Unknown if first_zero => as_inf(),
                        Lim::Unknown => as_zero(),
                        found => found,
                    }
                }
                Some(c) => {
                    let s = if matches!(inf, Lim::PInf) { 1.0 } else { -1.0 };
                    inf_with_sign(s * c)
                }
                None => Lim::Unknown,
            }
        }
        (Lim::PInf, Lim::PInf) | (Lim::NInf, Lim::NInf) => Lim::PInf,
        (Lim::PInf, Lim::NInf) | (Lim::NInf, Lim::PInf) => Lim::NInf,
        (Lim::Bounded, Lim::Fin(c)) | (Lim::Fin(c), Lim::Bounded) => {
            if is_zero(&c) { Lim::Fin(Expr::Num(0.0)) } else { Lim::Bounded }
        }
        (Lim::Bounded, Lim::Bounded) => Lim::Bounded,
        _ => Lim::Unknown,
    }
}

/// `u e^{−a}` with the exponentials of `u` merged.
fn scaled_by_exp(u: &Expr, a: &Expr) -> Expr {
    let exp = |e: Expr| Expr::Call("exp".into(), Box::new(simplify(&e)));
    let shifted = |y: &Expr| exp(Expr::Sub(Box::new(y.clone()), Box::new(a.clone())));
    match u {
        Expr::Add(p, q) => add(scaled_by_exp(p, a), scaled_by_exp(q, a)),
        Expr::Sub(p, q) => Expr::Sub(Box::new(scaled_by_exp(p, a)), Box::new(scaled_by_exp(q, a))),
        Expr::Mul(c, p) if !contains_var_calc(c, S) => mul((**c).clone(), scaled_by_exp(p, a)),
        Expr::Call(f, y) if f == "exp" => shifted(y),
        Expr::Pow(e, y) if matches!(&**e, Expr::Var(v) if v == "e") => shifted(y),
        other => mul(other.clone(), exp(neg(a.clone()))),
    }
}

fn contains_ln(e: &Expr) -> bool {
    let mut found = matches!(e, Expr::Call(f, _) if f == "ln");
    e.map_children(&mut |c| {
        found |= contains_ln(c);
        one()
    });
    found
}

/// Part of an unbounded `e` with the same growth: `x` for `x + sin x`, `ln p` for `ln(p + q)`
/// with `q/p → 0`. Dropped terms are bounded, so a quotient by something unbounded keeps its limit.
fn dominant_part(e: &Expr, d: u32) -> Option<Expr> {
    match e {
        Expr::Add(p, q) | Expr::Sub(p, q) => {
            if matches!(lim0(q, d), Lim::Bounded) {
                return Some((**p).clone());
            }
            matches!(lim0(p, d), Lim::Bounded).then(|| if matches!(e, Expr::Sub(..)) { neg((**q).clone()) } else { (**q).clone() })
        }
        Expr::Call(f, u) if f == "ln" => {
            let Expr::Add(p, q) = &**u else { return None };
            let small = |p: &Expr, q: &Expr| matches!(lim0(&div(q.clone(), p.clone()), d + 2), Lim::Fin(v) if num(&v) == Some(0.0));
            let main = if small(p, q) { p } else if small(q, p) { q } else { return None };
            Some(match &**main {
                Expr::Call(g, y) if g == "exp" => (**y).clone(),
                main => Expr::Call("ln".into(), Box::new(main.clone())),
            })
        }
        _ => None,
    }
}

fn lim_div(a: &Expr, b: &Expr, d: u32) -> Lim {
    let la = lim0(a, d);
    let lb = lim0(b, d);
    match (la, lb) {
        (Lim::Fin(x), Lim::Fin(y)) => match (num(&x), num(&y)) {
            (_, Some(yv)) if yv != 0.0 => fin(div(x, y)),
            (Some(0.0), Some(0.0)) => lhopital(a, b, d),
            (Some(xv), Some(0.0)) => match sign_near_zero(b) {
                Some(sb) => inf_with_sign(xv.signum() * sb),
                None => Lim::Unknown,
            },
            // Symbolic finite values (parameters): divide when the denominator is not zero.
            (_, None) => fin(div(x, y)),
            _ => Lim::Unknown,
        },
        (Lim::Fin(_), Lim::PInf | Lim::NInf) | (Lim::Bounded, Lim::PInf | Lim::NInf) => Lim::Fin(Expr::Num(0.0)),
        (inf @ (Lim::PInf | Lim::NInf), Lim::Fin(y)) => {
            let s = if matches!(inf, Lim::PInf) { 1.0 } else { -1.0 };
            match num(&y) {
                Some(0.0) => match sign_near_zero(b) {
                    Some(sb) => inf_with_sign(s * sb),
                    None => Lim::Unknown,
                },
                Some(yv) => inf_with_sign(s * yv),
                None => Lim::Unknown,
            }
        }
        (Lim::PInf | Lim::NInf, Lim::PInf | Lim::NInf) => match dominant_part(a, d) {
            Some(main) => lim_div(&main, b, d + 1),
            None => match dominant_part(b, d) {
                Some(main) => lim_div(a, &main, d + 1),
                None => lhopital(a, b, d),
            },
        },
        (Lim::Bounded, Lim::Fin(y)) if !is_zero(&y) => Lim::Bounded,
        _ => Lim::Unknown,
    }
}

/// `e = c·E` with an algebraic cofactor `c` (leading term known) and an exponential
/// factor `E = exp(g)` (or `k^{g}`, `k > 1`) with `g -> ±∞`. Returns `(sign of c, +1)` when
/// `E -> ∞` and `(sign of c, -1)` when `E -> 0`; exponentials dominate every power of `s`.
fn exp_factor(e: &Expr, d: u32) -> Option<(f64, i8)> {
    let alg_sign = |x: &Expr| lead(x).and_then(|(c, _)| num(&c)).map(f64::signum);
    let direction = |g: &Expr| match lim0(g, d + 1) {
        Lim::PInf => Some(1),
        Lim::NInf => Some(-1),
        _ => None,
    };
    match e {
        Expr::Call(f, g) if f == "exp" => direction(g).map(|dir| (1.0, dir)),
        Expr::Pow(base, g) if contains_var_calc(g, S) && !contains_var_calc(base, S) => {
            let is_e = matches!(base.as_ref(), Expr::Var(v) if v == "e");
            match num(base) {
                _ if is_e => direction(g).map(|dir| (1.0, dir)),
                Some(k) if k > 1.0 => direction(g).map(|dir| (1.0, dir)),
                Some(k) if k > 0.0 && k < 1.0 => direction(g).map(|dir| (1.0, -dir)),
                _ => None,
            }
        }
        Expr::Mul(x, y) => {
            if let Some((sx, dx)) = exp_factor(x, d) {
                alg_sign(y).map(|sy| (sx * sy, dx))
            } else {
                let (sy, dy) = exp_factor(y, d)?;
                alg_sign(x).map(|sx| (sx * sy, dy))
            }
        }
        Expr::Div(x, y) => {
            if let Some((sx, dx)) = exp_factor(x, d) {
                alg_sign(y).map(|sy| (sx * sy, dx))
            } else {
                let (sy, dy) = exp_factor(y, d)?;
                alg_sign(x).map(|sx| (sx * sy, -dy))
            }
        }
        Expr::Neg(x) => exp_factor(x, d).map(|(sg, dir)| (-sg, dir)),
        _ => None,
    }
}

/// Derivative of `e(s)` with respect to `X = 1/s`, written back in `s`.
fn d_reciprocal(e: &Expr) -> Option<Expr> {
    const X: &str = "__lim_X";
    let in_x = simplify(&substitute(e, S, &div(one(), Expr::Var(X.into()))));
    if !within_budget(&in_x) || !spend(30) {
        return None;
    }
    let de = differentiate(&in_x, X).ok()?;
    if !within_budget(&de) {
        return None;
    }
    Some(simplify(&substitute(&simplify(&de), X, &div(one(), s()))))
}

/// Resolve `a/b` of type `0/0` or `∞/∞`.
fn lhopital(a: &Expr, b: &Expr, d: u32) -> Lim {
    if d > MAX_DEPTH || !spend(120) || !within_budget(a) || !within_budget(b) {
        return Lim::Unknown;
    }
    // Exponential growth or decay beats any power of s.
    if let Some((sign, dir)) = exp_factor(&div(a.clone(), b.clone()), d) {
        return if dir > 0 { inf_with_sign(sign) } else { Lim::Fin(Expr::Num(0.0)) };
    }
    if let (Some((ca, pa)), Some((cb, pb))) = (lead(a), lead(b)) {
        return from_lead(simplify(&div(ca, cb)), pa - pb);
    }
    // Exact for polynomials in s: compare the lowest-order terms.
    if let (Some(p), Some(q)) = (
        crate::poly::UniPoly::from_expr(a, S),
        crate::poly::UniPoly::from_expr(b, S),
    ) {
        let first = |p: &crate::poly::UniPoly| p.coeffs.iter().position(|c| !c.is_zero());
        if let (Some(i), Some(j)) = (first(&p), first(&q)) {
            if i > j {
                return Lim::Fin(Expr::Num(0.0));
            }
            if i == j {
                let r = (p.coeffs[i] / q.coeffs[j]).map(crate::poly::rational_to_expr);
                return r.map(Lim::Fin).unwrap_or(Lim::Unknown);
            }
            let ratio = p.coeffs[i].to_f64() / q.coeffs[j].to_f64();
            // s -> 0+ only, so s^{i-j} with i < j blows up with the coefficient's sign.
            return inf_with_sign(ratio);
        }
    }
    // A simplification of the quotient can remove the indeterminacy (common factors).
    let quotient = div(a.clone(), b.clone());
    let simplified = simplify(&quotient);
    if simplified != quotient && !matches!(simplified, Expr::Div(..) | Expr::Mul(..) | Expr::Neg(..)) {
        let r = lim0(&simplified, d + 4);
        if !matches!(r, Lim::Unknown) {
            return r;
        }
    }
    // The ratio f'/g' is the same for any parametrisation of the approach; differentiate
    // in s first, then in X = 1/s (natural for limits at infinity).
    if let (Ok(da), Ok(db)) = (differentiate(a, S), differentiate(b, S))
        && within_budget(&da)
        && within_budget(&db)
    {
        let r = lim_div(&simplify(&da), &simplify(&db), d + 3);
        if !matches!(r, Lim::Unknown) {
            return r;
        }
    }
    match (d_reciprocal(a), d_reciprocal(b)) {
        (Some(da), Some(db)) => lim_div(&da, &db, d + 3),
        _ => Lim::Unknown,
    }
}

fn lim_pow(a: &Expr, b: &Expr, d: u32) -> Lim {
    if !contains_var_calc(b, S) {
        let Some(p) = num(b) else {
            // Symbolic constant exponent: only a finite positive base is decided.
            return match lim0(a, d) {
                Lim::Fin(c) if num(&c).is_some_and(|c| c > 0.0) => fin(Expr::Pow(Box::new(c), Box::new(b.clone()))),
                _ => Lim::Unknown,
            };
        };
        let integer = p.fract() == 0.0;
        return match lim0(a, d) {
            Lim::Fin(c) => match num(&c) {
                Some(cv) if cv > 0.0 || (cv < 0.0 && integer) => fin(Expr::Pow(Box::new(c), Box::new(b.clone()))),
                Some(0.0) if p > 0.0 => Lim::Fin(Expr::Num(0.0)),
                Some(0.0) if p == 0.0 => Lim::Fin(one()),
                Some(0.0) => lim_div(&one(), &Expr::Pow(Box::new(a.clone()), Box::new(Expr::Num(-p))), d),
                None => fin(Expr::Pow(Box::new(c), Box::new(b.clone()))),
                _ => Lim::Unknown,
            },
            Lim::PInf if p > 0.0 => Lim::PInf,
            Lim::PInf if p < 0.0 => Lim::Fin(Expr::Num(0.0)),
            Lim::NInf if p < 0.0 && integer => Lim::Fin(Expr::Num(0.0)),
            Lim::NInf if p > 0.0 && integer => {
                if (p as i64) % 2 == 0 { Lim::PInf } else { Lim::NInf }
            }
            Lim::PInf | Lim::NInf => Lim::Fin(one()),
            Lim::Bounded if p > 0.0 => Lim::Bounded,
            _ => Lim::Unknown,
        };
    }
    // Variable exponent: f^g = exp(g ln f); the base must be positive near the point.
    if let Lim::Fin(c) = lim0(a, d)
        && let Some(cv) = num(&c)
        && cv > 0.0
        && cv != 1.0
        && let Lim::Fin(g) = lim0(b, d)
    {
        return fin(Expr::Pow(Box::new(c), Box::new(g)));
    }
    let log_form = mul(b.clone(), Expr::Call("ln".into(), Box::new(a.clone())));
    match lim0(&log_form, d + 1) {
        Lim::Fin(v) => Lim::Fin(exp_of(v)),
        Lim::PInf => Lim::PInf,
        Lim::NInf => Lim::Fin(Expr::Num(0.0)),
        _ => Lim::Unknown,
    }
}

fn lim_call(f: &str, a: &Expr, d: u32) -> Lim {
    let la = lim0(a, d);
    let discontinuous = jump_call(f);
    match la {
        Lim::Fin(v) => {
            let value = Expr::Call(f.into(), Box::new(v.clone()));
            if discontinuous {
                return Lim::Unknown;
            }
            match num(&value) {
                // A function value that is zero up to rounding of the f64 point (sin π ≈ 1e-16).
                Some(fv) if fv != 0.0 && fv.abs() < 1e-14 * (1.0 + num(&v).unwrap_or(0.0).abs()) => {
                    Lim::Fin(Expr::Num(0.0))
                }
                Some(_) => fin(value),
                None if contains_var_calc(&value, S) => Lim::Unknown,
                None => {
                    // Boundary of the domain or a pole.
                    let inner = num(&v);
                    match (f, inner) {
                        ("ln" | "log" | "log10" | "log2", Some(0.0)) => match sign_near_zero(a) {
                            Some(sign) if sign > 0.0 => Lim::NInf,
                            _ => Lim::Unknown,
                        },
                        (_, None) => fin(value), // symbolic parameter inside a smooth function
                        _ => Lim::Unknown,
                    }
                }
            }
        }
        Lim::PInf => match f {
            "exp" => Lim::PInf,
            "ln" | "log" | "log10" | "log2" | "sqrt" | "sinh" | "cosh" | "arsinh" | "asinh" | "arcsinh" | "arcosh"
            | "acosh" | "arccosh" | "cbrt" | "gamma" | "Gamma" => Lim::PInf,
            "arctan" | "atan" => fin(div(Expr::Var("pi".into()), Expr::Num(2.0))),
            "arccot" | "acot" => Lim::Fin(Expr::Num(0.0)),
            "tanh" | "erf" => Lim::Fin(one()),
            "coth" => Lim::Fin(one()),
            "sech" | "csch" | "erfc" => Lim::Fin(Expr::Num(0.0)),
            "sin" | "cos" => Lim::Bounded,
            _ => Lim::Unknown,
        },
        Lim::NInf => match f {
            "exp" => Lim::Fin(Expr::Num(0.0)),
            "sinh" | "arsinh" | "asinh" | "arcsinh" | "cbrt" => Lim::NInf,
            "cosh" => Lim::PInf,
            "arctan" | "atan" => fin(neg(div(Expr::Var("pi".into()), Expr::Num(2.0)))),
            "tanh" | "erf" | "coth" => Lim::Fin(Expr::Num(-1.0)),
            "erfc" => Lim::Fin(Expr::Num(2.0)),
            "sech" | "csch" => Lim::Fin(Expr::Num(0.0)),
            "sin" | "cos" => Lim::Bounded,
            _ => Lim::Unknown,
        },
        Lim::Bounded => match f {
            "sin" | "cos" | "arctan" | "atan" | "tanh" | "erf" => Lim::Bounded,
            _ => Lim::Unknown,
        },
        Lim::Unknown => Lim::Unknown,
    }
}

/// `e` contains no function value that is undefined for every small sample on this side.
fn defined_on_side(e: &Expr) -> bool {
    [1e-2, 1e-4, 1e-6].iter().any(|&h| sample(e, h).is_some())
}

/// Numerical sanity check of a finite result at finite points (catches algebra slips).
fn plausible(e: &Expr, value: &Expr) -> bool {
    let Some(v) = num(value) else { return true };
    let samples: Vec<f64> = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6].iter().filter_map(|&h| sample(e, h)).collect();
    let near = |x: f64| (x - v).abs() <= 1e-2 * (1.0 + v.abs());
    // `(1 - cos(s^10))/s^20` reads 0 in floating point although its limit is 1/2: before a
    // value is rejected, the samples are repeated with enough digits.
    samples.is_empty()
        || samples.iter().any(|&x| near(x))
        || (1..=6).any(|k| crate::precision::sample(e, S, &power_of_ten(-k)).is_some_and(near))
}

fn power_of_ten(k: i32) -> crate::BigRational {
    crate::BigRational::from_int(crate::BigInt::from_i64(10)).pow_i32(k).expect("ten is not zero")
}

/// The floating-point samples behind a numeric limit have lost their digits to cancellation,
/// and samples with enough digits do not support the result.
pub(super) fn contradicts_precise_samples(e: &Expr, var: &str, point: LimitPoint, result: &LimitResult) -> bool {
    let (center, sides, far): (f64, &[i64], bool) = match point {
        LimitPoint::Finite(a) => (a, &[1, -1], false),
        LimitPoint::Right(a) => (a, &[1], false),
        LimitPoint::Left(a) => (a, &[-1], false),
        LimitPoint::PosInfinity => (0.0, &[1], true),
        LimitPoint::NegInfinity => (0.0, &[-1], true),
    };
    let Some(center) = crate::BigRational::from_f64_exact(center) else { return false };
    sides.iter().any(|&side| {
        [3, 5].iter().any(|&k| {
            let step = power_of_ten(if far { k } else { -k });
            let at = center.clone() + step * crate::BigRational::from_int(crate::BigInt::from_i64(side));
            let env = HashMap::from([(var.to_string(), at.to_f64())]);
            let Ok(rounded) = eval(e, &env) else { return false };
            let Some(true_value) = crate::precision::sample(e, var, &at) else { return false };
            let error = (rounded - true_value).abs();
            let corrupted = error.is_nan() || error > 1e-3 * true_value.abs().max(1e-3);
            corrupted
                && match result {
                    LimitResult::Finite(v) => (true_value - v).abs() > 1e-2 * (1.0 + v.abs()),
                    LimitResult::PosInfinity => true_value < 1e6,
                    LimitResult::NegInfinity => true_value > -1e6,
                    _ => false,
                }
        })
    })
}

fn to_result(l: Lim) -> Option<LimitResult> {
    match l {
        Lim::Fin(v) => Some(LimitResult::Symbolic(simplify(&v))),
        Lim::PInf => Some(LimitResult::PosInfinity),
        Lim::NInf => Some(LimitResult::NegInfinity),
        Lim::Bounded => Some(LimitResult::Undefined(
            "Salınım nedeniyle limit hakkında karar verilemedi".into(),
        )),
        Lim::Unknown => None,
    }
}

fn same(a: &Lim, b: &Lim, jump: bool) -> bool {
    match (a, b) {
        (Lim::Fin(x), Lim::Fin(y)) => match (num(x), num(y)) {
            (Some(x), Some(y)) if jump => x == y,
            (Some(x), Some(y)) => (x - y).abs() <= 1e-12 * (1.0 + x.abs()),
            _ => simplify(&Expr::Sub(Box::new(x.clone()), Box::new(y.clone()))) == Expr::Num(0.0),
        },
        (Lim::PInf, Lim::PInf) | (Lim::NInf, Lim::NInf) => true,
        _ => false,
    }
}

/// Exact limit, or `None` when the structural method cannot decide it.
pub(crate) fn exact_limit(expr: &Expr, var: &str, point: LimitPoint) -> Option<LimitResult> {
    // The recursion (limits, derivatives, simplification) can be deep in debug builds;
    // run it on a thread with a generous stack.
    // The browser build has no threads.
    if cfg!(target_arch = "wasm32") {
        return exact_limit_inner(expr, var, point);
    }
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .stack_size(64 * 1024 * 1024)
            .spawn_scoped(scope, || exact_limit_inner(expr, var, point))
            .ok()?
            .join()
            .ok()
            .flatten()
    })
}

fn exact_limit_inner(expr: &Expr, var: &str, point: LimitPoint) -> Option<LimitResult> {
    MEMO.with(|m| m.borrow_mut().clear());
    WORK.with(|w| w.set(0));
    let shifted = |a: f64, sign: f64| -> Expr {
        let step = if sign > 0.0 { s() } else { neg(s()) };
        if a == 0.0 { step } else { add(Expr::Num(a), step) }
    };
    let on_side = |rep: Expr, finite_point: bool| -> (Expr, Lim) {
        let shifted = substitute(expr, var, &rep);
        let e = if finite_point && has_jump(expr) {
            let Some(local) = local_branch(&shifted) else {
                return (shifted, Lim::Unknown);
            };
            simplify(&local)
        } else {
            simplify(&shifted)
        };
        let mut l = lim0(&e, 0);
        if WORK.with(|w| w.get() > WORK_BUDGET) {
            return (e, Lim::Unknown);
        }
        if finite_point && let Lim::Fin(v) = &l && !plausible(&e, v) {
            l = Lim::Unknown;
        }
        (e, l)
    };
    match point {
        LimitPoint::Right(a) => to_result(on_side(shifted(a, 1.0), true).1),
        LimitPoint::Left(a) => to_result(on_side(shifted(a, -1.0), true).1),
        LimitPoint::PosInfinity => to_result(on_side(div(one(), s()), false).1),
        LimitPoint::NegInfinity => to_result(on_side(neg(div(one(), s())), false).1),
        LimitPoint::Finite(a) => {
            let (re, right) = on_side(shifted(a, 1.0), true);
            let (le, left) = on_side(shifted(a, -1.0), true);
            let right_defined = defined_on_side(&re);
            let left_defined = defined_on_side(&le);
            match (right_defined, left_defined) {
                // Defined on one side only (x ln x at 0, sqrt(x) at 0): use that side.
                (true, false) => to_result(right),
                (false, true) => to_result(left),
                _ => {
                    if matches!(right, Lim::Unknown) || matches!(left, Lim::Unknown) {
                        return None;
                    }
                    if same(&right, &left, has_jump(expr)) {
                        to_result(right)
                    } else if matches!((&right, &left), (Lim::Bounded, _) | (_, Lim::Bounded)) {
                        to_result(Lim::Bounded)
                    } else {
                        Some(LimitResult::Undefined("Sağ ve sol limitler farklı".into()))
                    }
                }
            }
        }
    }
}

fn jump_call(f: &str) -> bool {
    matches!(
        f,
        "floor"
            | "ceil"
            | "round"
            | "sign"
            | "sgn"
            | "heaviside"
            | "step"
            | "unit_step"
            | "H"
            | "rect"
            | "frac"
            | "abs"
    )
}

pub(super) fn has_jump(e: &Expr) -> bool {
    if matches!(e, Expr::Piecewise(_) | Expr::Compare(..) | Expr::Abs(_))
        || matches!(e,Expr::Call(f,_) if jump_call(f))
    {
        return true;
    }
    let mut found = false;
    e.map_children(&mut |child| {
        found |= has_jump(child);
        Expr::Num(0.)
    });
    found
}

// Sign on the punctured right neighbourhood after shifting. Do not infer a
// branch from the value at the centre, or from a fixed sampling distance.
fn local_sign(e: &Expr) -> Option<f64> {
    if let Some(p) = crate::poly::UniPoly::from_expr(e, S) {
        return Some(
            p.coeffs
                .iter()
                .find(|c| !c.is_zero())
                .map_or(0., |c| c.num.signum() as f64),
        );
    }
    let (c, _) = lead(e)?;
    let v = num(&c)?;
    (v != 0.).then_some(v.signum())
}

fn condition(c: &crate::cas::Condition) -> Option<bool> {
    use crate::cas::{CmpOp::*, Condition::*};
    Some(match c {
        Always => true,
        And(a, b) => condition(a)? && condition(b)?,
        Or(a, b) => condition(a)? || condition(b)?,
        Compare(a, op, b) => {
            let sign = local_sign(&Expr::Sub(
                Box::new(local_branch(a)?),
                Box::new(local_branch(b)?),
            ))?;
            match op {
                Lt => sign < 0.,
                Le => sign <= 0.,
                Gt => sign > 0.,
                Ge => sign >= 0.,
                Eq => sign == 0.,
                Ne => sign != 0.,
            }
        }
    })
}

fn local_branch(e: &Expr) -> Option<Expr> {
    use Expr::*;
    match e {
        Piecewise(branches) => {
            for (v, c) in branches {
                if condition(c)? {
                    return local_branch(v);
                }
            }
            return None;
        }
        Compare(a, op, b) => {
            return Some(Num(
                if condition(&crate::cas::Condition::Compare(a.clone(), *op, b.clone()))? {
                    1.
                } else {
                    0.
                },
            ));
        }
        _ => {}
    }
    let mut valid = true;
    let mapped = e.map_children(&mut |a| {
        local_branch(a).unwrap_or_else(|| {
            valid = false;
            Num(0.)
        })
    });
    if !valid {
        return None;
    }
    match &mapped {
        Abs(a) => Some(if local_sign(a)? < 0. {
            neg(*a.clone())
        } else {
            *a.clone()
        }),
        Call(f, a) if jump_call(f) => {
            if !contains_var_calc(a, S) {
                return num(&mapped).map(Num);
            }
            if f == "abs" {
                return local_branch(&Abs(a.clone()));
            }
            if matches!(
                f.as_str(),
                "sign" | "sgn" | "heaviside" | "step" | "unit_step" | "H"
            ) {
                return num(&Call(f.clone(), Box::new(Num(local_sign(a)?)))).map(Num);
            }
            let Lim::Fin(v) = lim0(a, 0) else { return None };
            let center = num(&v)?;
            let delta = Expr::Sub(a.clone(), Box::new(v));
            let offset = if center.fract() == 0. {
                local_sign(&delta)?
            } else {
                0.
            };
            let floor = center.floor() - if offset < 0. { 1. } else { 0. };
            match f.as_str() {
                "floor" => Some(Num(floor)),
                "ceil" => Some(Num(center.ceil() + if offset > 0. { 1. } else { 0. })),
                "frac" => Some(Sub(a.clone(), Box::new(Num(floor)))),
                "round" if center.fract().abs() != 0.5 => Some(Num(center.round())),
                _ => None,
            }
        }
        _ => Some(mapped),
    }
}
