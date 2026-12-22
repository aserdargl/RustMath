//! Real Legendre integrals and Jacobi functions, parameter m=k².
//! All iterations enclose their remainder, even on the last permitted step.
use super::{I, Z, asin_point, atan_point, exp, floor, increasing, ln, pi, point, sqrt, trig, z};

fn hull(a: &I, b: &I) -> I {
    I(a.0.clone().min(b.0.clone()), a.1.clone().max(b.1.clone()))
}

struct Agm {
    mean: I,
    correction: I,
    ratios: Vec<I>,
}

fn agm(m: &I, s: &Z) -> Option<Agm> {
    if m.1 >= *s {
        return None;
    }
    let mut a = point(s.clone());
    let mut b = sqrt(&a.add(&m.neg()), s)?;
    let mut correction = m.over(&z(2));
    let mut ratios = Vec::new();
    let mut scale = 1i64;
    for _ in 0..45 {
        let c = a.add(&b.neg()).over(&z(2));
        let term = c.mul(&c, s).abs().times(scale);
        // AGM stays between a and b. After the first step a>=b,
        // c_next=(sqrt(a)-sqrt(b))²/4 <= |c|/2, so the remaining
        // weighted sum for E, starting at this term, is <= 2 term.
        if c.norm() <= z(1024) || ratios.len() == 44 {
            correction = correction.add(&I(z(0), term.1 * z(2)));
            return Some(Agm {
                mean: hull(&a, &b),
                correction,
                ratios,
            });
        }
        correction = correction.add(&term);
        (a, b) = (a.add(&b).over(&z(2)), sqrt(&a.mul(&b, s), s)?);
        ratios.push(c.div(&a, s)?);
        scale *= 2;
    }
    None
}

pub(super) fn complete(second: bool, m: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if second && m.0 == *s && m.1 == *s {
        return Some(one);
    }
    let g = agm(m, s)?;
    let k = pi(s)?.over(&z(2)).div(&g.mean, s)?;
    Some(if second {
        k.mul(&one.add(&g.correction.neg()), s)
    } else {
        k
    })
}

pub(super) fn jacobi(u: &I, m: &I, s: &Z) -> Option<(I, I, I)> {
    let one = point(s.clone());
    if m.1.is_negative() {
        let delta = one.add(&m.neg());
        let k = sqrt(&delta, s)?;
        let (a, b, d) = jacobi(&u.mul(&k, s), &m.neg().div(&delta, s)?, s)?;
        return Some((a.div(&d.mul(&k, s), s)?, b.div(&d, s)?, one.div(&d, s)?));
    }
    if m.0 > *s {
        let k = sqrt(m, s)?;
        let (a, b, d) = jacobi(&u.mul(&k, s), &one.div(m, s)?, s)?;
        return Some((a.div(&k, s)?, d, b));
    }
    if m.0 == *s && m.1 == *s {
        let v = exp(u, s)?;
        let w = exp(&u.neg(), s)?;
        let den = v.add(&w);
        let sech = one.times(2).div(&den, s)?;
        return Some((v.add(&w.neg()).div(&den, s)?, sech.clone(), sech));
    }
    let g = agm(m, s)?;
    // Descending Landen recurrence (DLMF 22.20.4). The terminal
    // amplitude starts at zero and has derivative 2^N times
    // sqrt(a_N² cos²(phi_N)+b_N² sin²(phi_N)). Enclose that entire
    // range rather than replacing a_N and b_N by their common limit.
    let mut phi = g.mean.mul(u, s).times(1 << g.ratios.len());
    for ratio in g.ratios.iter().rev() {
        let v = ratio.mul(&trig(&phi, s)?.0, s);
        let angle = increasing(&v, |a| asin_point(a, s))?;
        phi = phi.add(&angle).over(&z(2));
    }
    let (a, b) = trig(&phi, s)?;
    let d = sqrt(&one.add(&m.mul(&a.mul(&a, s), s).neg()), s)?;
    Some((a, b, d))
}

// Carlson RC(a,b) for positive arguments.
fn rc(a: &I, b: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    let u = a.add(&b.neg()).div(a, s)?;
    if !b.0.is_positive() {
        return None;
    }
    let v = if u.norm() * z(2) <= *s {
        // RC sqrt(a) = sum u^j/(2j+1). When |u|<=1/2 the
        // omitted terms sum in magnitude to at most |u|^j.
        let mut sum = one.clone();
        let mut t = one;
        for j in 1..=20000 {
            t = t.mul(&u, s);
            sum = sum.add(&t.over(&z(2 * j + 1)));
            if t.norm() <= z(4) || j == 20000 {
                sum = sum.add(&I(-t.norm(), t.norm()));
                break;
            }
        }
        sum
    } else if u.1.is_negative() {
        let w = sqrt(&u.neg(), s)?;
        increasing(&w, |a| atan_point(a, s))?.div(&w, s)?
    } else {
        let w = sqrt(&u, s)?;
        let q = one.add(&w).div(&one.add(&w.neg()), s)?;
        ln(&q, s)?.over(&z(2)).div(&w, s)?
    };
    v.div(&sqrt(a, s)?, s)
}

// Simultaneous RF and optional RJ. For E, RJ(x,y,z,z) is RD.
fn carlson(mut x: I, mut y: I, mut p: Option<I>, s: &Z) -> Option<(I, I)> {
    let one = point(s.clone());
    let mut w = one.clone();
    let mut sum = point(z(0));
    let mut scale = z(1);
    if x.0.is_negative()
        || y.0.is_negative()
        || (x.0.is_zero() && y.0.is_zero())
        || p.as_ref().is_some_and(|v| !v.0.is_positive())
    {
        return None;
    }
    for i in 0..=(s.decimal_digits() * 2 + 64) {
        let mut range = hull(&x, &hull(&y, &w));
        if let Some(q) = &p {
            range = hull(&range, q)
        }
        if range.0.is_positive()
            && (range.1.clone() - range.0.clone() <= z(8192) || i == s.decimal_digits() * 2 + 64)
        {
            // Both Carlson integrals decrease in every argument.
            // At equal arguments v they are v^-1/2 and v^-3/2;
            // hence this interval includes the FULL residual integral.
            let rf = one.div(&sqrt(&range, s)?, s)?;
            if p.is_some() {
                sum = sum.add(&rf.div(&range, s)?.over(&scale))
            }
            return Some((rf, sum));
        }
        // Exact duplication (DLMF 19.26): RF is invariant, RJ equals
        // 3 RC(alpha,beta) plus one quarter of its duplicated value.
        let (a, b, c) = (sqrt(&x, s)?, sqrt(&y, s)?, sqrt(&w, s)?);
        let ab = a.mul(&b, s);
        let lambda = ab.add(&a.add(&b).mul(&c, s));
        let next = |v: &I| v.add(&lambda).over(&z(4));
        if let Some(q) = &p {
            let d = q.mul(&a.add(&b).add(&c), s).add(&ab.mul(&c, s));
            let e = q.add(&lambda);
            let alpha = d.mul(&d, s);
            let beta = q.mul(&e.mul(&e, s), s);
            sum = sum.add(&rc(&alpha, &beta, s)?.times(3).over(&scale));
            scale = scale * z(4);
            p = Some(next(q));
        }
        (x, y, w) = (next(&x), next(&y), next(&w));
    }
    None
}

#[derive(Clone, Copy)]
pub(super) enum Kind<'a> {
    First,
    Second,
    Third(&'a I),
}

fn legendre(kind: Kind, m: &I, sin: &I, cos: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    let sq = sin.mul(sin, s).abs();
    let y = one.add(&m.mul(&sq, s).neg());
    let (p, factor) = match kind {
        Kind::First => (None, None),
        Kind::Second => (Some(one), Some(m.neg())),
        Kind::Third(n) => (Some(one.add(&n.mul(&sq, s).neg())), Some(n.clone())),
    };
    let (rf, rj) = carlson(cos.mul(cos, s).abs(), y, p, s)?;
    let mut value = rf;
    if let Some(f) = factor {
        value = value.add(&rj.mul(&f, s).mul(&sq, s).over(&z(3)))
    }
    Some(sin.mul(&value, s))
}

pub(super) fn third(n: &I, m: &I, s: &Z) -> Option<I> {
    if m.1 >= *s || n.1 >= *s {
        return None;
    }
    legendre(Kind::Third(n), m, &point(s.clone()), &point(z(0)), s)
}

pub(super) fn incomplete(kind: Kind, phi: &I, m: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    let pi = pi(s)?;
    let half = pi.over(&z(2));
    let periods = i64::try_from(floor(phi.0.clone() + half.0.clone(), &pi.1).to_i128()?).ok()?;
    if periods.unsigned_abs() > 1_000_000_000 {
        return None;
    }
    let t = phi.add(&pi.times(periods).neg());
    let full = || match kind {
        Kind::First => complete(false, m, s),
        Kind::Second => complete(true, m, s),
        Kind::Third(n) => third(n, m, s),
    };
    let whole = if periods == 0 {
        point(z(0))
    } else {
        full()?.times(2 * periods)
    };
    let part = if t.norm() >= half.0 {
        // Period reduction may straddle a half-period. Bound the short
        // uncertain segment by its length times a global integrand bound.
        let min = one.add(&I(z(0), m.1.clone().max(z(0))).neg());
        let bound = match kind {
            Kind::Second => sqrt(&one.add(&m.abs()), s)?,
            Kind::First => one.div(&sqrt(&min, s)?, s)?,
            Kind::Third(n) => one
                .div(&sqrt(&min, s)?, s)?
                .div(&one.add(&I(z(0), n.1.clone().max(z(0))).neg()), s)?,
        };
        let value = full()?;
        let err = t.abs().add(&half.neg()).abs().mul(&bound, s).norm();
        let endpoint = if t.0.is_positive() {
            value
        } else if t.1.is_negative() {
            value.neg()
        } else {
            return None;
        };
        endpoint.add(&I(-err.clone(), err))
    } else {
        let (sin, cos) = trig(&t, s)?;
        if matches!(kind, Kind::Second) && m.0 == *s && m.1 == *s {
            sin
        } else {
            legendre(kind, m, &sin, &cos, s)?
        }
    };
    Some(whole.add(&part))
}
