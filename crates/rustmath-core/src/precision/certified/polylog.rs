//! Real polylogarithms via a Mellin integral on a logarithmic mesh.
//! This avoids continuation across the cut at x=1, including for x<-1.
use super::{I, Z, exp, gamma, ln, point, special, z};

// P_k(y) = Li_{-k}(q), y=q/(1-q). Starting at P_0=y, apply
// q d/dq = y(1+y) d/dy. All coefficients are nonnegative integers.
fn coefficients(k: usize) -> Vec<Z> {
    let mut a = vec![z(1)];
    for _ in 0..k {
        let mut b = vec![z(0); a.len() + 1];
        for (i, c) in a.iter().enumerate() {
            let v = c.clone() * z(i as i64 + 1);
            b[i] = b[i].clone() + v.clone();
            b[i + 1] = v;
        }
        a = b;
    }
    a
}

fn quotient(a: &[Z], y: &I, s: &Z) -> I {
    a.iter().rev().fold(point(z(0)), |v, c| {
        v.mul(y, s).add(&point(c.clone() * s.clone()))
    })
}
fn polynomial(a: &[Z], y: &I, s: &Z) -> I {
    quotient(a, y, s).mul(y, s)
}

pub(super) fn li(order: &I, x: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if x.1 > *s || order.norm() > s.clone() * z(128) {
        return None;
    }
    if x.0 == *s && x.1 == *s {
        if order.0 <= *s {
            return None;
        }
        return special::zeta(order, s);
    }
    if x.1 == *s {
        return None;
    }
    if x.norm().is_zero() {
        return Some(point(z(0)));
    }
    let gap = one.add(&x.neg());
    if let Some(n) = special::as_integer(order, s)
        && n <= 1
    {
        if n == 1 {
            return Some(ln(&gap, s)?.neg());
        }
        return Some(polynomial(
            &coefficients((-n) as usize),
            &x.div(&gap, s)?,
            s,
        ));
    }

    // For r=order+k>0 integrate t^r P_k(x/(exp(t)-x)) du/Gamma(r),
    // t=exp(u). Termwise Mellin integration proves this for |x|<1;
    // both sides are analytic for real x<1. Raising r also shortens
    // the tail at -infinity, even for negative fractional orders.
    // Near 1 a large k would amplify rounding errors by (1-x)^(-k).
    let target = if gap.0.clone() * z(1000) < *s { 2 } else { 6 };
    let k = (target - (order.0.clone() / s.clone()).to_i128()?).max(0) as usize;
    let a = coefficients(k);
    let r = order.add(&one.times(k as i64));
    let upper = (r.1.clone() / s.clone()).to_i128()? as i64 + 1;
    // In |Im u|<=d=1/n, Re exp(u)>=t/2 where t=exp(Re u).
    // For x>=0 the denominator |1-x exp(-exp(u))| >= 1-x.
    // For x<0 it is >=1/2: either |x|exp(-Re exp(u))<=1/2,
    // or |Im exp(u)| <= ln(2|x|) tan(d) <= 3/2 < pi/2.
    // Use tan(d)<=2d. Thus |P_k|<=P_k(C) exp(-t/2)=M exp(-t/2).
    let mut n = 1i64;
    let magnitude = point(x.norm());
    if x.0.is_negative() && magnitude.0.clone() * z(2) > *s {
        let log = ln(&magnitude.times(2), s)?;
        n = super::ceil(log.1 * z(4), &(s.clone() * z(3))).to_i128()? as i64;
    }
    let c = if x.1.is_negative() {
        magnitude.times(2)
    } else {
        let y = magnitude.div(&gap, s)?;
        if x.0.is_negative() { y.times(2) } else { y }
    };
    let m = polynomial(&a, &c, s).norm();
    let p = m.decimal_digits() as i64 + upper + 4;
    if p > 2500 || n > 128 {
        return None;
    }
    // Trefethen-Weideman, Theorem 5.1: normalized strip L1 norm
    // <= M 2^r. With h=1/(n*N), error <= 2 M 2^r/(exp(2 pi N)-1).
    // exp(2 pi)>400, so this bound uses integers only.
    let mesh = (p * 2 + 4) / 5;
    let steps = mesh * n;
    let strip = super::ceil(
        m.clone() * z(2).pow((upper + 1) as u32),
        &(z(400).pow(mesh as u32) - z(1)),
    );
    let gr = if let Some(v) = special::as_integer(&r, s) {
        point((1..v).fold(s.clone(), |f, j| f * z(j)))
    } else {
        gamma(&r, s)?
    };
    // On the real axis |P_k|<=M exp(-t). For j<-L the omitted
    // h-weighted sum <= M exp(-r Lh)/r by a monotone integral.
    // Choose L so r Lh >= 5p/2, using exp(5/2)>10 and r>=1.
    let left = super::ceil(s.clone() * z(5 * p * steps), &(r.0.clone() * z(2))).to_i128()? as i64;
    if left > 50000 {
        return None;
    }
    let low = super::ceil(m.clone(), &z(10).pow(p as u32));
    // For t>=T>=2 ceil(r), the majorant decreases and
    // integral_T^inf t^(r-1) exp(-t) dt <= 2 T^ceil(r) exp(-T)
    // by ln(t/T)<=(t-T)/T. exp(T)>=10^floor(2T/5).
    let mut cutoff = (3 * p).max(2 * upper);
    let high = loop {
        let d = z(10).pow((2 * cutoff / 5) as u32);
        let error = m.clone() * z(2) * z(cutoff).pow(upper as u32);
        if error <= d {
            break super::ceil(error, &d);
        }
        cutoff += p;
        if cutoff > 8000 {
            return None;
        }
    };
    let h = one.over(&z(steps));
    let ratio = exp(&h, s)?;
    let weight = exp(&h.mul(&r, s), s)?;
    let mut sum = point(z(0));
    // Walk from zero in both directions. This keeps tiny left-hand
    // weights from ever being multiplied by a large growth factor.
    for backward in [true, false] {
        let (mut t, mut w) = (one.clone(), one.clone());
        for j in 0..=50000 {
            if j > 0 {
                if backward {
                    t = t.div(&ratio, s)?;
                    w = w.div(&weight, s)?
                } else {
                    t = t.mul(&ratio, s);
                    w = w.mul(&weight, s)
                }
            }
            if !backward || j > 0 {
                let den = exp(&t, s)?.add(&x.neg());
                let y = x.div(&den, s)?;
                let weighted = w.mul(x, s).div(&den, s)?;
                sum = sum.add(&weighted.mul(&quotient(&a, &y, s), s));
            }
            if (backward && j == left) || (!backward && t.0 >= s.clone() * z(cutoff)) {
                break;
            }
            if j == 50000 {
                return None;
            }
        }
    }
    let tail = low + high;
    let val = sum
        .over(&z(steps))
        .add(&I(-tail.clone(), tail))
        .div(&gr, s)?;
    Some(val.add(&I(-strip.clone(), strip)))
}
