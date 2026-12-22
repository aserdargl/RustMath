//! Finite real residues of repeated conjugate (or real) pole pairs.
//! For p=s-c, D=p^2+b, let A_j and B_j invert 1/D^j and p/D^j.
//! Differentiating both images gives, without root finding,
//! B_(j+1)=u A_j/(2j), A_(j+1)=((2j-1) A_j-u B_j)/(2j b).
//! A forward recurrence in doubles is badly conditioned for small b.
use super::{LIMIT, Q, Result, coefficients::Coefficient};
use crate::{BigFloat as F, BigRational as Big};

pub(super) fn pair(coef: &Coefficient, dt: Q, c: Q, b: Q) -> Result<F> {
    let m = coef.last_key_value().ok_or(LIMIT)?.0.div_ceil(2);
    let u = dt.to_f64();
    let w = b.to_f64().abs().sqrt();
    let growth = c.to_f64().abs() * u + if b.num < 0 { w * u } else { 0. };
    // Bound the infinity norm of each recurrence step by
    // (1+u)*max(1,1/|b|). Keep extra fractional digits for all possible
    // amplification, including the exponential and the final weights.
    let width = coef
        .values()
        .map(|v| {
            v.num
                .decimal_digits()
                .saturating_sub(v.den.decimal_digits())
        })
        .max()
        .unwrap_or(0);
    let digits = growth * std::f64::consts::LOG10_E
        + width as f64
        + (m + 2) as f64 * ((1. + u) * b.to_f64().abs().recip().max(1.)).log10();
    if !digits.is_finite() || digits > 450. || m > 512 {
        return Err(LIMIT);
    }
    let p = 64 + digits.ceil() as u32;
    let real = |v| F::from_big_rational(&Big::from_rational(v), p);
    let integer = |v| F::from_i64(v, p);
    let u = real(dt);
    let freq = real(b).abs().sqrt().ok_or(LIMIT)?;
    let theta = freq.mul(&u);
    let (sin, cos) = if b.num > 0 {
        (theta.sin(), theta.cos())
    } else {
        let (l, r) = (theta.exp(), theta.neg().exp());
        (
            l.sub(&r).div(&integer(2)).ok_or(LIMIT)?,
            l.add(&r).div(&integer(2)).ok_or(LIMIT)?,
        )
    };
    let mut a = sin.div(&freq).ok_or(LIMIT)?;
    let mut y = cos;
    let mut sum = F::zero(p);
    for j in 1..=m {
        for (n, f) in [(2 * j, &a), (2 * j - 1, &y)] {
            if let Some(v) = coef.get(&n) {
                sum = sum.add(&f.mul(&F::from_big_rational(v, p)));
            }
        }
        if j < m {
            let k = 2 * j as i64;
            let next = a
                .mul(&integer(k - 1))
                .sub(&u.mul(&y))
                .div(&real(b).mul(&integer(k)))
                .ok_or(LIMIT)?;
            y = u.mul(&a).div(&integer(k)).ok_or(LIMIT)?;
            a = next;
        }
    }
    Ok(if c.is_zero() {
        sum
    } else {
        sum.mul(&real(c).mul(&u).exp())
    })
}
