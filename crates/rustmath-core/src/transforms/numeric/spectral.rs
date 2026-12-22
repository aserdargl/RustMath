//! Independent real residue series for even quotients in z=sqrt(s).
//! The simple zeros of sinh(Lz), cosh(Lz) give s=-(n*pi/L)^2 and
//! s=-((n+1/2)*pi/L)^2. The constant term is the residue at s=0.
//! In particular 1/(s sinh(Lz)) is *odd* in z: a branch cut remains,
//! so use both contours there, never a pole-only sum.
use super::{Expr, PI, SumWithError, eval_const_real, fractional_power, linear, scaled_power};
use Expr::*;

fn root(e: &Expr, s: &str) -> Option<f64> {
    let (scale, p) = scaled_power(e, s)?;
    let (arg, 0.5) = fractional_power(p)? else {
        return None;
    };
    let (a, 0.) = linear(arg, s)? else {
        return None;
    };
    Some(scale * a.sqrt())
}

pub(super) fn residues(e: &Expr, s: &str, t: f64) -> Option<(f64, f64)> {
    let Div(num, den) = e else {
        return None;
    };
    let Mul(left, right) = den.as_ref() else {
        return None;
    };
    let split = |a: &Expr, b: &Expr| {
        let Call(f, arg) = b else {
            return None;
        };
        let half = match f.as_str() {
            "cosh" => true,
            "sinh" => false,
            _ => return None,
        };
        let l = root(arg, s)?;
        if !(l > 0. && l.is_finite()) {
            return None;
        }
        let heat = match a {
            Var(v) if v == s => false,
            _ if !half && root(a, s) == Some(1.) => true,
            _ => return None,
        };
        Some((half, heat, l))
    };
    let (half, heat, l) = split(left, right).or_else(|| split(right, left))?;
    let x = match num.as_ref() {
        Call(f, arg) if f == if heat || half { "cosh" } else { "sinh" } => root(arg, s)?,
        _ if (heat || half) && eval_const_real(num) == Some(1.) => 0.,
        _ => return None,
    };
    let r = x / l;
    let rate = (PI / l).powi(2) * t;
    if r.abs() > 1. || !rate.is_finite() || rate < 1e-5 {
        return None;
    }
    let mut sum = SumWithError::default();
    sum.add(if heat {
        1. / l
    } else if half {
        1.
    } else {
        r
    });
    let mut roundoff = sum.value().abs();
    for n in (if half { 0 } else { 1 })..=4096 {
        let k = n as f64 + if half { 0.5 } else { 0. };
        let phase = PI * k;
        let decay = (-rate * k * k).exp();
        let amplitude = if heat { 2. / l } else { 2. / phase };
        // Successive Gaussian envelope ratios decrease monotonically.
        let tail = amplitude * decay / (-(-rate * (2. * k + 1.)).exp_m1());
        if tail <= 1e-15 {
            return Some((sum.value(), tail + 16. * f64::EPSILON * roundoff));
        }
        let wave = if half {
            -(phase * r).cos()
        } else if heat {
            (phase * r).cos()
        } else {
            (phase * r).sin()
        };
        let sign = if n % 2 == 0 { 1. } else { -1. };
        sum.add(sign * amplitude * decay * wave);
        roundoff += amplitude * decay * (1. + phase + rate * k * k);
    }
    None
}
