//! Real constants of the algebraic integrator: exact while rational, otherwise an expression
//! together with its value. Signs and orderings use the value; every result is verified later.
use super::*;

/// `a + b√f` exactly, `f` a square-free integer (1 when `b = 0`).
type Surd = (Q, Q, i128);

#[derive(Clone, Debug)]
pub(super) struct Real {
    exact: Option<Surd>,
    pub e: Expr,
    pub v: f64,
}

impl Real {
    pub fn new(a: Q) -> Self {
        Self::surd((a, q(0), 1))
    }
    fn surd((a, b, f): Surd) -> Self {
        let f = if b.is_zero() { 1 } else { f };
        let root = call("sqrt", num(f as i64));
        let e = if b.signum() < 0 { minus(rat(&a), times(rat(&b.abs()), root)) } else { plus(rat(&a), times(rat(&b), root)) };
        let v = a.to_f64() + b.to_f64() * (f as f64).sqrt();
        Self { e, v, exact: Some((a, b, f)) }
    }
    pub fn int(n: i64) -> Self {
        Self::new(q(n))
    }
    pub fn of(f: &F) -> Result<Self> {
        Ok(Self::new(f.as_q().ok_or("Gerçel rasyonel katsayı gerekli")?.clone()))
    }
    pub fn zero(&self) -> bool {
        match &self.exact {
            Some((a, b, _)) => a.is_zero() && b.is_zero(),
            None => self.v.abs() < 1e-11,
        }
    }
    /// Both operands in one quadratic field.
    fn pair(&self, b: &Self) -> Option<(Surd, Surd)> {
        let (x, y) = (self.exact.clone()?, b.exact.clone()?);
        (x.2 == y.2 || x.2 == 1 || y.2 == 1).then_some((x, y))
    }
    pub fn add(&self, b: &Self) -> Self {
        if let Some((x, y)) = self.pair(b) {
            return Self::surd((x.0 + y.0, x.1 + y.1, x.2.max(y.2)));
        }
        Self { exact: None, e: plus(self.e.clone(), b.e.clone()), v: self.v + b.v }
    }
    pub fn neg(&self) -> Self {
        if let Some((a, b, f)) = &self.exact {
            return Self::surd((q(0) - a.clone(), q(0) - b.clone(), *f));
        }
        Self { exact: None, e: neg(self.e.clone()), v: -self.v }
    }
    pub fn sub(&self, b: &Self) -> Self {
        self.add(&b.neg())
    }
    pub fn mul(&self, b: &Self) -> Self {
        if self.zero() || b.zero() {
            return Self::int(0);
        }
        if let Some((x, y)) = self.pair(b) {
            let f = x.2.max(y.2);
            let ff = Q::from_int(BigInt::from_i128(f));
            let whole = x.0.clone() * y.0.clone() + x.1.clone() * y.1.clone() * ff;
            return Self::surd((whole, x.0 * y.1 + x.1 * y.0, f));
        }
        Self { exact: None, e: times(self.e.clone(), b.e.clone()), v: self.v * b.v }
    }
    pub fn div(&self, b: &Self) -> Result<Self> {
        if b.zero() {
            return Err("Sıfır payda".into());
        }
        if self.zero() {
            return Ok(Self::int(0));
        }
        if self.pair(b).is_some()
            && let Some((x, y, f)) = b.exact.clone()
        {
            // 1/(x + y√f) = (x − y√f)/(x² − f y²)
            let n = x.clone() * x.clone() - y.clone() * y.clone() * Q::from_int(BigInt::from_i128(f));
            let (Some(x), Some(y)) = (x / n.clone(), (q(0) - y) / n) else { return Err("Sıfır payda".into()) };
            return Ok(self.mul(&Self::surd((x, y, f))));
        }
        Ok(Self { exact: None, e: over(self.e.clone(), b.e.clone()), v: self.v / b.v })
    }
    pub fn abs(&self) -> Self {
        if self.v < 0. { self.neg() } else { self.clone() }
    }
    pub fn sqrt(&self) -> Self {
        let v = self.v.max(0.).sqrt();
        if let Some((a, b, _)) = &self.exact
            && b.is_zero()
            && let (Some(p), Some(d)) = (a.num.to_i128(), a.den.to_i128())
        {
            // √(p/d) = s·√f / d with square-free f for small numbers
            if let Some(r) = rational_sqrt(&F::real(a.clone())).and_then(|r| r.as_q().cloned()) {
                return Self::new(r);
            }
            if let Some(mut f) = p.checked_mul(d).filter(|f| (1..4_000_000_000_000).contains(f)) {
                let mut s = 1i128;
                let mut k = 2i128;
                while k * k <= f && k < 2_000 {
                    while f % (k * k) == 0 {
                        f /= k * k;
                        s *= k;
                    }
                    k += 1;
                }
                if let Some(front) = Q::new(BigInt::from_i128(s), BigInt::from_i128(d)) {
                    return Self::surd((q(0), front, f));
                }
            }
        }
        Self { exact: None, e: call("sqrt", self.e.clone()), v }
    }
}

/// Horner value of a rational polynomial at a real constant.
pub(super) fn at(p: &P, x: &Real) -> Result<Real> {
    p.0.iter().rev().try_fold(Real::int(0), |s, c| Ok(s.mul(x).add(&Real::of(c)?)))
}

/// All complex roots of a square-free rational polynomial (Durand–Kerner).
fn numeric_roots(p: &P) -> Result<Vec<(f64, f64)>> {
    let lead = Real::of(&p.lc())?.v;
    let c: Vec<f64> = p.0.iter().map(|a| Ok(Real::of(a)?.v / lead)).collect::<Result<_>>()?;
    let n = c.len() - 1;
    let size = (0..n).map(|i| c[i].abs().powf(1. / (n - i) as f64)).fold(1e-3, f64::max);
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let mut z: Vec<(f64, f64)> =
        (0..n).map(|k| (0.4 + std::f64::consts::TAU * k as f64 / n as f64).sin_cos()).map(|(s, c)| (c * size, s * size)).collect();
    for _ in 0..400 {
        let mut change = 0f64;
        for i in 0..n {
            let value = c.iter().rev().fold((0., 0.), |s, a| {
                let m = mul(s, z[i]);
                (m.0 + a, m.1)
            });
            let den = (0..n).filter(|j| *j != i).fold((1., 0.), |s, j| mul(s, (z[i].0 - z[j].0, z[i].1 - z[j].1)));
            let d = (den.0 * den.0 + den.1 * den.1).max(1e-300);
            let step = mul(value, (den.0 / d, -den.1 / d));
            z[i] = (z[i].0 - step.0, z[i].1 - step.1);
            change = change.max(step.0.abs().max(step.1.abs()));
        }
        if change < 1e-15 * size {
            break;
        }
    }
    Ok(z)
}

/// Small fraction next to `v`.
fn nearby(v: f64) -> Option<Q> {
    let (mut h, mut k, mut x) = ((1f64, v.floor()), (0f64, 1f64), v);
    for _ in 0..24 {
        if (h.1 / k.1 - v).abs() <= 1e-10 * v.abs().max(1e-6) {
            return Q::new(BigInt::from_i128(h.1 as i128), BigInt::from_i128(k.1 as i128));
        }
        x = 1. / (x - x.floor());
        let a = x.floor();
        (h, k) = ((h.1, a * h.1 + h.0), (k.1, a * k.1 + k.0));
        if !a.is_finite() || k.1 > 1e8 || h.1.abs() > 1e14 {
            return None;
        }
    }
    None
}

/// Factors of degree one and two over ℚ; what does not split stays as one last factor.
pub(super) fn factor(p: &P) -> Result<Vec<P>> {
    let mut rest = p.monic()?;
    let mut out = vec![];
    if rest.deg() < 1 {
        return Ok(out);
    }
    let roots = numeric_roots(&rest)?;
    for z in roots.iter().filter(|z| z.1.abs() < 1e-7 * (1. + z.0.abs())) {
        if let Some(r) = nearby(z.0) {
            let w = P::new(vec![F::real(r).neg(), int(1)]);
            if rest.deg() > 0 && rest.rem(&w)?.zero() {
                rest = rest.exact(&w)?;
                out.push(w);
            }
        }
    }
    for (i, a) in roots.iter().enumerate() {
        for b in &roots[..i] {
            if rest.deg() < 3 || (a.1 + b.1).abs() > 1e-7 * (1. + a.1.abs()) {
                continue;
            }
            let (Some(s), Some(m)) = (nearby(-(a.0 + b.0)), nearby(a.0 * b.0 - a.1 * b.1)) else { continue };
            let w = P::new(vec![F::real(m), F::real(s), int(1)]);
            if rest.rem(&w)?.zero() {
                rest = rest.exact(&w)?;
                out.push(w);
            }
        }
    }
    if rest.deg() > 0 {
        out.push(rest);
    }
    Ok(out)
}

/// Real and imaginary part.
pub(super) type Pair = (Real, Real);

/// Real roots and complex pairs `u ± iv` of a polynomial whose factors have degree at most two.
pub(super) fn roots(p: &P) -> Result<(Vec<Real>, Vec<Pair>)> {
    let (mut real, mut pairs) = (vec![], vec![]);
    for w in factor(p)? {
        match w.deg() {
            1 => real.push(Real::of(&w.at(0).neg())?),
            2 => {
                let u = Real::of(&w.at(1).neg())?.div(&Real::int(2))?;
                let d = u.mul(&u).sub(&Real::of(&w.at(0))?);
                if d.v > 0. {
                    real.push(u.add(&d.sqrt()));
                    real.push(u.sub(&d.sqrt()));
                } else {
                    pairs.push((u, d.neg().sqrt()));
                }
            }
            _ => return Err("Kökler ikinci dereceden köklerle yazılamadı".into()),
        }
    }
    real.sort_by(|a, b| a.v.total_cmp(&b.v));
    Ok((real, pairs))
}
