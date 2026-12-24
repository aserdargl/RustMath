//! Arbitrary-precision elementary and special functions on [`BigFloat`].
//!
//! Every function works in fixed point with `prec` digits after the decimal point plus
//! guard digits. The caller (`precision::evaluate`) re-evaluates at growing precision and
//! only accepts a result that is stable at the requested digits, so these routines aim for
//! an absolute error of a few units in the last guard digit, not certified enclosures.

use crate::bigfloat::BigFloat;
use crate::bigint::{BigInt, BigRational};

const GUARD: u32 = 16;

fn int(n: i64, p: u32) -> BigFloat {
    BigFloat::from_i64(n, p)
}

fn ratio(n: i64, d: i64, p: u32) -> BigFloat {
    int(n, p).div(&int(d, p)).expect("nonzero denominator")
}

fn finish(x: BigFloat, p: u32) -> BigFloat {
    // Re-round to the caller's precision through the rational form (exact, cheap).
    let r = BigRational::new(x.mantissa.clone(), BigInt::from_i64(10).pow(x.scale)).expect("power of ten");
    BigFloat::from_big_rational(&r, p)
}

/// `true` when `|x| > bound`.
fn exceeds(x: &BigFloat, bound: &BigFloat) -> bool {
    x.abs().sub(bound).mantissa.is_positive()
}

pub fn to_rational(x: &BigFloat) -> BigRational {
    BigRational::new(x.mantissa.clone(), BigInt::from_i64(10).pow(x.scale)).expect("power of ten")
}

pub fn floor(x: &BigFloat) -> BigFloat {
    BigFloat::from_big_rational(&BigRational::from_int(to_rational(x).floor()), x.prec)
}

pub fn ceil(x: &BigFloat) -> BigFloat {
    BigFloat::from_big_rational(&BigRational::from_int(to_rational(x).ceil()), x.prec)
}

/// Round half away from zero (same convention as the exact rational path).
pub fn round(x: &BigFloat) -> BigFloat {
    BigFloat::from_big_rational(&BigRational::from_int(to_rational(x).round_half_away()), x.prec)
}

/// `atan(x)` via reflection to `|x| <= 1`, repeated half-angle reduction and Taylor series.
pub fn atan(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let x = x.with_prec(g);
    if x.mantissa.is_zero() {
        return BigFloat::zero(p);
    }
    let one = int(1, g);
    let negative = x.mantissa.is_negative();
    let ax = x.abs();
    let reflect = exceeds(&ax, &one);
    let mut y = if reflect { one.div(&ax).unwrap() } else { ax };
    let small = ratio(1, 100, g);
    let mut doublings = 0u32;
    while exceeds(&y, &small) {
        let s = one.add(&y.mul(&y)).sqrt().unwrap();
        y = y.div(&one.add(&s)).unwrap();
        doublings += 1;
    }
    let y2 = y.mul(&y);
    let mut term = y.clone();
    let mut sum = y;
    for k in 1_i64.. {
        term = term.mul(&y2).neg();
        let add = term.div(&int(2 * k + 1, g)).unwrap();
        if add.mantissa.is_zero() {
            break;
        }
        sum = sum.add(&add);
    }
    let mut result = sum.mul(&int(1_i64 << doublings, g));
    if reflect {
        result = BigFloat::pi(g).div(&int(2, g)).unwrap().sub(&result);
    }
    if negative {
        result = result.neg();
    }
    finish(result, p)
}

pub fn asin(x: &BigFloat) -> Option<BigFloat> {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let x = x.with_prec(g);
    let one = int(1, g);
    if exceeds(&x, &one) {
        return None;
    }
    let rest = one.sub(&x.mul(&x));
    if rest.mantissa.is_zero() {
        let half_pi = BigFloat::pi(g).div(&int(2, g)).unwrap();
        return Some(finish(if x.mantissa.is_negative() { half_pi.neg() } else { half_pi }, p));
    }
    Some(finish(atan(&x.div(&rest.sqrt()?)?), p))
}

pub fn acos(x: &BigFloat) -> Option<BigFloat> {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let half_pi = BigFloat::pi(g).div(&int(2, g)).unwrap();
    Some(finish(half_pi.sub(&asin(&x.with_prec(g))?), p))
}

/// `arccot(x)` with the same branch as the f64 evaluator: `atan(1/x)`, `π/2` at zero.
pub fn acot(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    if x.mantissa.is_zero() {
        return finish(BigFloat::pi(g).div(&int(2, g)).unwrap(), p);
    }
    finish(atan(&int(1, g).div(&x.with_prec(g)).unwrap()), p)
}

/// `|x|`, so that `e^{|x|} ≥ 1` never rounds to zero.
fn magnitude(x: &BigFloat, g: u32) -> BigFloat {
    let x = x.with_prec(g);
    if x.mantissa.is_negative() { int(0, g).sub(&x) } else { x }
}

pub fn sinh(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let e = magnitude(x, g).exp();
    let inv = int(1, g).div(&e).unwrap();
    let half = finish(e.sub(&inv).div(&int(2, g)).unwrap(), p);
    if x.mantissa.is_negative() { int(0, p).sub(&half) } else { half }
}

pub fn cosh(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let e = magnitude(x, g).exp();
    let inv = int(1, g).div(&e).unwrap();
    finish(e.add(&inv).div(&int(2, g)).unwrap(), p)
}

pub fn tanh(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    // tanh(x) = sign(x) (1 - e^{-2|x|}) / (1 + e^{-2|x|}); stays bounded for large |x|.
    let ax = x.with_prec(g).abs();
    let e = ax.mul(&int(-2, g)).exp();
    let one = int(1, g);
    let t = one.sub(&e).div(&one.add(&e)).unwrap();
    finish(if x.mantissa.is_negative() { t.neg() } else { t }, p)
}

pub fn asinh(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let ax = x.with_prec(g).abs();
    let v = ax.add(&ax.mul(&ax).add(&int(1, g)).sqrt().unwrap()).ln().unwrap();
    finish(if x.mantissa.is_negative() { v.neg() } else { v }, p)
}

pub fn acosh(x: &BigFloat) -> Option<BigFloat> {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let x = x.with_prec(g);
    let one = int(1, g);
    if x.sub(&one).mantissa.is_negative() {
        return None;
    }
    Some(finish(x.add(&x.mul(&x).sub(&one).sqrt()?).ln()?, p))
}

pub fn atanh(x: &BigFloat) -> Option<BigFloat> {
    let p = x.prec.max(10);
    let g = p + GUARD;
    let x = x.with_prec(g);
    let one = int(1, g);
    if !exceeds(&one, &x) {
        return None;
    }
    let q = one.add(&x).div(&one.sub(&x))?;
    Some(finish(q.ln()?.div(&int(2, g))?, p))
}

/// Real `n`-th root; odd roots of negative numbers are real (`cbrt(-8) = -2`).
pub fn nth_root(x: &BigFloat, n: i64) -> Option<BigFloat> {
    if n == 0 {
        return None;
    }
    let p = x.prec.max(10);
    let g = p + GUARD;
    if x.mantissa.is_zero() {
        return if n > 0 { Some(BigFloat::zero(p)) } else { None };
    }
    let negative = x.mantissa.is_negative();
    if negative && n % 2 == 0 {
        return None;
    }
    let mag = x.with_prec(g).abs().ln()?.div(&int(n, g))?.exp();
    Some(finish(if negative { mag.neg() } else { mag }, p))
}

/// Euler–Mascheroni constant via the Brent–McMillan algorithm (B1).
pub fn euler_gamma(prec: u32) -> BigFloat {
    let p = prec.max(10);
    let g = p + GUARD + 8;
    // Error ~ e^{-4n}; choose 4n > (p + guard) ln 10.
    let n = ((f64::from(g) * std::f64::consts::LN_10) / 4.0).ceil() as i64 + 1;
    let n2 = int(n * n, g);
    let mut a = int(n, g).ln().unwrap().neg();
    let mut b = int(1, g);
    let mut u = a.clone();
    let mut v = b.clone();
    let iterations = (3.6 * n as f64).ceil() as i64 + 10;
    for k in 1..=iterations {
        let kk = int(k, g);
        b = b.mul(&n2).div(&kk).unwrap().div(&kk).unwrap();
        a = a.mul(&n2).div(&kk).unwrap().add(&b).div(&kk).unwrap();
        u = u.add(&a);
        v = v.add(&b);
    }
    finish(u.div(&v).unwrap(), p)
}

/// `Γ(x)` for real `x`, via Spouge's approximation and reflection for `x < 1/2`.
/// Returns `None` at the poles `0, -1, -2, ...` and when the precision is too high.
pub fn gamma(x: &BigFloat) -> Option<BigFloat> {
    let p = x.prec.max(10);
    if p > 600 {
        return None;
    }
    let half = ratio(1, 2, p + GUARD);
    let r = to_rational(x);
    if r.is_integer() && !r.num.is_positive() {
        return None;
    }
    if x.sub(&half).mantissa.is_negative() {
        // Γ(x) = π / (sin(πx) Γ(1-x))
        let g = p + GUARD;
        let pi = BigFloat::pi(g);
        let s = pi.mul(&x.with_prec(g)).sin();
        let other = gamma(&int(1, g).sub(&x.with_prec(g)))?;
        return Some(finish(pi.div(&s.mul(&other))?, p));
    }
    // Spouge: Γ(z+1) = (z+a)^{z+1/2} e^{-(z+a)} [c0 + Σ_{k=1}^{a-1} c_k/(z+k)],
    // relative error < a^{-1/2} (2π)^{-(a+1/2)}; the c_k cancel, so carry ~a extra digits.
    let a = (f64::from(p + GUARD) * 1.26).ceil() as i64 + 2;
    let g = p + GUARD + a as u32;
    let z = x.with_prec(g).sub(&int(1, g));
    let two_pi = BigFloat::pi(g).mul(&int(2, g));
    let mut series = two_pi.sqrt()?;
    let mut k_fact = int(1, g); // (k-1)!
    for k in 1..a {
        if k > 1 {
            k_fact = k_fact.mul(&int(k - 1, g));
        }
        let base = int(a - k, g);
        let c = base
            .ln()?
            .mul(&ratio(2 * k - 1, 2, g))
            .add(&int(a - k, g))
            .exp()
            .div(&k_fact)?;
        let c = if k % 2 == 0 { c.neg() } else { c };
        series = series.add(&c.div(&z.add(&int(k, g)))?);
    }
    let za = z.add(&int(a, g));
    let log_front = za.ln()?.mul(&z.add(&ratio(1, 2, g))).sub(&za);
    Some(finish(log_front.exp().mul(&series), p))
}

/// `erf(x)` by its Maclaurin series with enough guard digits to absorb the cancellation.
pub fn erf(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    let xf = x.to_f64().abs();
    if xf * xf > f64::from(p + 10) * std::f64::consts::LN_10 {
        return int(if x.mantissa.is_negative() { -1 } else { 1 }, p);
    }
    let g = p + GUARD + (xf * xf / std::f64::consts::LN_10).ceil() as u32;
    let x = x.with_prec(g);
    let x2 = x.mul(&x).neg();
    let mut term = x.clone();
    let mut sum = x;
    for n in 1_i64.. {
        term = term.mul(&x2).div(&int(n, g)).unwrap();
        let add = term.div(&int(2 * n + 1, g)).unwrap();
        if add.mantissa.is_zero() {
            break;
        }
        sum = sum.add(&add);
    }
    let factor = int(2, g).div(&BigFloat::pi(g).sqrt().unwrap()).unwrap();
    finish(sum.mul(&factor), p)
}

pub fn erfc(x: &BigFloat) -> BigFloat {
    let p = x.prec.max(10);
    finish(int(1, p + GUARD).sub(&erf(&x.with_prec(p + GUARD))), p)
}
