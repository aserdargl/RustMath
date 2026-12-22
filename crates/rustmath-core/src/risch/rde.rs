//! Parametric Risch differential equations, including limited integration.
//!
//! Solve Dy + f y = sum(c_j g_j) over K_l, returning a basis of pairs (c,y).
//! We keep f = Du + sum(a_i Dv_i/v_i) throughout descent. This certificate
//! gives normal residues and the exceptional leading powers without guessing
//! an ansatz size. A missing bound is an error, never an empty solution space.
use super::*;
use linear::{Row, clear, combine, divisors, dot, kernel, unit};

#[derive(Clone)]
struct Rate {
    u: F,
    logs: Vec<(F, F)>,
}
impl Rate {
    fn new(u: F) -> Self {
        Self { u, logs: vec![] }
    }
    fn value(&self, t: &Tower) -> Result<F> {
        let mut f = t.d(&self.u)?;
        for (a, v) in &self.logs {
            f = f.add(&a.mul(&t.d(v)?)?.div(v)?)?;
        }
        Ok(f)
    }
    // A solution pole of order m at a normal divisor raises the pole
    // order by at least one, unless f has simple residue m there.
    fn normal(&self, t: &Tower, l: usize, den: &P) -> Result<P> {
        let exp = t.exp(l);
        let mut h = den.gcd(&den.partial()?)?;
        if exp {
            h = P(h.0[h.ord()..].to_vec());
        }
        let mut factors = vec![];
        for (_, v) in &self.logs {
            let (n, d) = v.parts(l);
            factors.extend([n, d]);
        }
        for (mut b, orders) in divisors(&factors)? {
            if exp {
                b = P(b.0[b.ord()..].to_vec());
            }
            if b.deg() == 0 {
                continue;
            }
            let mut r = int(0);
            for ((a, _), w) in self.logs.iter().zip(orders.as_chunks::<2>().0) {
                r = r.add(&a.mul(&w[0].sub(&w[1])?)?)?;
            }
            t.integer_exception(&r)?;
            if let Some(n) = r.as_q().filter(|n| n.is_integer() && n.signum() > 0) {
                for _ in 0..small(n)? {
                    h = h.mul(&b)?;
                }
            }
        }
        Ok(h)
    }

    // In K(t), Dt=w t, the only possible cancellation of a lowest
    // (highest) term t^k requires f(0) (resp. f(infinity)) + k w to
    // be a logarithmic derivative in K. Project modulo dlog(K) over Q.
    fn resonance(&self, t: &Tower, l: usize, infinity: bool) -> Result<Option<i32>> {
        let (a, b) = self.u.parts(l);
        let g = if infinity {
            a.qr(&b)?.0.at(0)
        } else {
            if b.ord() > 0 {
                return Ok(None);
            }
            a.at(0).div(&b.at(0))?
        };
        let mut shift = int(0);
        for (c, v) in &self.logs {
            if c.as_q().is_none() {
                return Err("Karmaşık rezonans sınırı belirlenemedi".into());
            }
            let (p, q) = v.parts(l);
            let k = if infinity {
                p.deg() - q.deg()
            } else {
                p.ord() as i32 - q.ord() as i32
            };
            shift = shift.add(&c.mul(&int(k as i64))?)?;
        }
        let Some(coords) = t.coordinates(l, &g)? else {
            return Ok(None);
        };
        let k = shift.add(coords.last().ok_or(LIMIT)?)?.neg();
        let n = k.as_q().ok_or(LIMIT)?;
        if n.is_integer() {
            Ok(Some(small(n)?))
        } else {
            Ok(None)
        }
    }

    fn bounds(&self, t: &Tower, l: usize, f: &F, gs: &[F]) -> Result<(P, i32)> {
        let (den, nums) = clear(l, gs)?;
        let degree = nums.iter().map(P::deg).max().unwrap_or(-1) - den.deg();
        let mut h = self.normal(t, l, &den)?;
        let (a, b) = f.parts(l);
        let growing = a.deg() > b.deg();
        // If f grows at infinity, fy strictly dominates Dy. No leading
        // cancellation is possible, even for a parametric right-hand side.
        let mut bound = degree - (a.deg() - b.deg()).max(0);
        if t.exp(l) {
            let mut m = den.ord() as i32;
            if let Some(k) = self.resonance(t, l, false)? {
                m = m.max(-k);
            }
            h = h.shift(m as usize)?;
            if !growing && let Some(k) = self.resonance(t, l, true)? {
                bound = bound.max(k);
            }
        } else if !growing {
            // If the leading coefficient solves the homogeneous equation,
            // the next equation contains (k + sum a_i deg v_i) Dt plus
            // an exact derivative. Dt has no primitive in the lower field.
            bound = (degree + 1).max(0);
            let mut r = int(0);
            for (c, v) in &self.logs {
                let (n, d) = v.parts(l);
                r = r.sub(&c.mul(&int((n.deg() - d.deg()) as i64))?)?;
            }
            t.integer_exception(&r)?;
            if let Some(n) = r.as_q().filter(|n| n.is_integer() && n.signum() > 0) {
                bound = bound.max(small(n)?);
            }
        }
        let n = bound + h.deg();
        if n > 96 {
            return Err(LIMIT.into());
        }
        Ok((h, n))
    }

    // The coefficient of t^0 at infinity. The SPDE multipliers are
    // monic, so only their degree contributes, and only for exponentials.
    fn descend(&self, t: &Tower, l: usize, shift: i32) -> Result<Self> {
        let (p, q) = self.u.parts(l);
        let poly = p.qr(&q)?.0;
        let mut next = Self::new(poly.at(0));
        let mut weight = int(shift as i64);
        for (c, v) in &self.logs {
            let (a, b) = v.parts(l);
            weight = weight.add(&c.mul(&int((a.deg() - b.deg()) as i64))?)?;
            let lead = a.lc().div(&b.lc())?;
            if lead.level() >= t.base {
                next.logs.push((c.clone(), lead));
            }
        }
        match &t.step(l).kind {
            Kind::Exp(g, _) => next.u = next.u.add(&weight.mul(g)?)?,
            Kind::Log(v) if poly.deg() > 0 => {
                if poly.deg() > 1 || poly.at(1).level() >= t.base {
                    return Err("İlkel derece indirgenemedi".into());
                }
                next.logs.push((poly.at(1), v.clone()));
            }
            Kind::Base => {}
            _ => {}
        }
        Ok(next)
    }
}

struct Space {
    base: usize,
    // Each column represents the original parameters, an accumulated
    // particular solution, and the residual right-hand side.
    params: Vec<Row>,
    ys: Row,
    rhs: Vec<P>,
}
impl Space {
    fn restrict(&mut self, mut basis: Vec<Row>) -> Result<()> {
        // Even when all old parameters vanish, lower coefficients can
        // still supply homogeneous solutions. Retain a zero column.
        if basis.is_empty() {
            basis.push(vec![int(0); self.params.len()]);
        }
        let mut next = Self {
            base: self.base,
            params: vec![],
            ys: vec![],
            rhs: vec![],
        };
        for v in basis {
            next.params.push(combine(&v, &self.params)?);
            next.ys.push(dot(&v, &self.ys)?);
            let mut r = P::default();
            for (c, p) in v.iter().zip(&self.rhs) {
                r = r.add(&p.scale(c)?)?;
            }
            next.rhs.push(r);
        }
        *self = next;
        Ok(())
    }
    fn constrain(&mut self, eq: Vec<Row>) -> Result<()> {
        if !eq.is_empty() {
            self.restrict(kernel(self.rhs.len(), eq, Some(self.base))?)?;
        }
        Ok(())
    }
    fn subtract(
        &mut self,
        t: &Tower,
        l: usize,
        a: &P,
        b: &P,
        mult: &F,
        terms: Vec<P>,
    ) -> Result<()> {
        for ((y, r), u) in self.ys.iter_mut().zip(&mut self.rhs).zip(terms) {
            *y = y.add(&mult.mul(&F::poly(l, u.clone()))?)?;
            *r = r.sub(&a.mul(&t.dp(l, &u)?)?)?.sub(&b.mul(&u)?)?;
        }
        Ok(())
    }
    fn finish(mut self) -> Result<Vec<(Row, F)>> {
        let eq = coefficients(&self.rhs);
        self.constrain(eq)?;
        Ok(self
            .params
            .into_iter()
            .zip(self.ys)
            .filter(|(c, y)| !y.is_zero() || c.iter().any(|v| !v.is_zero()))
            .collect())
    }
}
fn coefficients(v: &[P]) -> Vec<Row> {
    (0..=v.iter().map(P::deg).max().unwrap_or(-1))
        .map(|i| v.iter().map(|p| p.at(i as usize)).collect())
        .collect()
}

impl Tower {
    fn prde(
        &self,
        l: usize,
        rate: &Rate,
        gs: Row,
        trace: &mut Vec<String>,
    ) -> Result<Vec<(Row, F)>> {
        let f = rate.value(self)?;
        let count = gs.len();
        if count > 64 {
            return Err(LIMIT.into());
        }
        let (h, mut n) = rate.bounds(self, l, &f, &gs)?;
        if trace.len() < 6 {
            trace.push(format!(
                "t{l}: H={}, deg(Hy)≤{n}",
                self.show(&F::poly(l, h.clone()))?
            ));
        }
        let hf = F::poly(l, h.clone());
        let mut mult = hf.inv()?;
        let reduced = f.sub(&self.d(&hf)?.div(&hf)?)?;
        let mut terms = vec![reduced];
        for g in &gs {
            terms.push(g.mul(&hf)?);
        }
        let (mut a, mut nums) = clear(l, &terms)?;
        let mut b = nums.remove(0);
        let mut s = Space {
            base: self.base,
            params: (0..count).map(|i| unit(count, i)).collect(),
            ys: vec![int(0); count],
            rhs: nums,
        };
        let mut shift = -h.deg();

        // SPDE: after gcd constraints, B is a unit modulo A. All solutions
        // have Y = U + A Z, U = G/B mod A. This decreases the degree bound.
        while n >= 0 && a.deg() > 0 && !s.params.is_empty() {
            let gcd = a.gcd(&b)?;
            if gcd.deg() > 0 {
                let remainders = s
                    .rhs
                    .iter()
                    .map(|p| p.rem(&gcd))
                    .collect::<Result<Vec<_>>>()?;
                s.constrain(coefficients(&remainders))?;
                a = a.exact(&gcd)?;
                b = b.exact(&gcd)?;
                for p in &mut s.rhs {
                    *p = p.exact(&gcd)?;
                }
                continue;
            }
            let inv = b.inv_mod(&a)?;
            let residues = s
                .rhs
                .iter()
                .map(|p| p.mul(&inv)?.rem(&a))
                .collect::<Result<Vec<_>>>()?;
            s.constrain(
                coefficients(&residues)
                    .into_iter()
                    .skip(n as usize + 1)
                    .collect(),
            )?;
            let u = s
                .rhs
                .iter()
                .map(|p| p.mul(&inv)?.rem(&a))
                .collect::<Result<_>>()?;
            s.subtract(self, l, &a, &b, &mult, u)?;
            for p in &mut s.rhs {
                *p = p.exact(&a)?;
            }
            b = b.add(&self.dp(l, &a)?)?;
            n -= a.deg();
            shift += a.deg();
            mult = mult.mul(&F::poly(l, a.clone()))?;
        }
        if n < 0 || s.params.is_empty() {
            return s.finish();
        }
        if a != P::one() {
            return Err("SPDE normalleştirilemedi".into());
        }
        if b.deg() > 0 {
            // Positive-degree multiplier: every leading term is forced.
            for k in (0..=n).rev() {
                let u = s
                    .rhs
                    .iter()
                    .map(|r| P::from(r.at((k + b.deg()) as usize).div(&b.lc())?).shift(k as usize))
                    .collect::<Result<_>>()?;
                s.subtract(self, l, &a, &b, &mult, u)?;
            }
        } else {
            let high = coefficients(&s.rhs)
                .into_iter()
                .skip(n as usize + 1)
                .collect();
            s.constrain(high)?;
            for k in (0..=n).rev() {
                if s.params.is_empty() {
                    break;
                }
                let target = if self.exp(l) {
                    b.at(0).add(&self.step(l).rate.mul(&int(k as i64))?)?
                } else {
                    b.at(0)
                };
                let mut gs: Row = s.rhs.iter().map(|p| p.at(k as usize)).collect();
                let sol = if l == self.base {
                    // The constants have zero derivation. The multiplier
                    // need not be the derivative of a constant (D x = 1).
                    let m = gs.len();
                    gs.push(target.neg());
                    kernel(m + 1, vec![gs], Some(self.base))?
                        .into_iter()
                        .map(|mut v| {
                            let y = v.remove(m);
                            (v, y)
                        })
                        .collect()
                } else {
                    let r = rate.descend(self, l, shift + k)?;
                    if r.value(self)? != target {
                        return Err("Alt kule katsayısı doğrulanamadı".into());
                    }
                    self.prde(l - 1, &r, gs, trace)?
                };
                let (basis, u): (Vec<_>, Vec<_>) = sol.into_iter().unzip();
                s.restrict(basis)?;
                let u = u
                    .into_iter()
                    .map(|c| P::from(c).shift(k as usize))
                    .collect::<Result<_>>()?;
                s.subtract(self, l, &a, &b, &mult, u)?;
            }
        }
        s.finish()
    }

    // Either a particular solution with parameter zero fixed to one,
    // or a certificate that every solution has parameter zero equal to zero.
    pub fn solve(&self, l: usize, u: F, gs: Row) -> Result<(F, Row)> {
        self.solve_rate(l, Rate::new(u), gs)
    }
    pub fn solve_radical(&self, p: F, weight: F, r: F) -> Result<F> {
        let rate = Rate {
            u: int(0),
            logs: vec![(weight, p)],
        };
        Ok(self.solve_rate(self.steps.len(), rate, vec![r])?.0)
    }
    fn solve_rate(&self, l: usize, rate: Rate, gs: Row) -> Result<(F, Row)> {
        let f = rate.value(self)?;
        let mut trace = vec![];
        let sol = self.prde(l, &rate, gs.clone(), &mut trace)?;
        for (c, y) in sol {
            if c[0].is_zero() {
                continue;
            }
            let y = y.div(&c[0])?;
            let c = c.iter().map(|a| a.div(&c[0])).collect::<Result<Row>>()?;
            if self.d(&y)?.add(&f.mul(&y)?)? != dot(&c, &gs)? {
                return Err("Risch denklemi doğrulanamadı".into());
            }
            return Ok((y, c));
        }
        self.leading(&f)?;
        for g in &gs {
            self.leading(g)?;
        }
        let equation = if let [(weight, _)] = rate.logs.as_slice() {
            format!(
                "v' + ({})·(p'/p)·v = {}, p=yⁿ",
                self.show(weight)?,
                self.show(&gs[0])?
            )
        } else if gs.len() == 2 {
            format!(
                "y' = {} + c·({}), c sabit",
                self.show(&gs[0])?,
                self.show(&gs[1])?
            )
        } else {
            format!("y' + ({})·y = {}", self.show(&f)?, self.show(&gs[0])?)
        };
        let (a, b) = f.parts(l);
        let (_, d) = gs[0].parts(l);
        let why = if gs.len() == 1
            && d.deg() > 0
            && d.gcd(&d.partial()?)?.deg() == 0
            && b.deg() == 0
            && (!self.exp(l) || d.ord() == 0)
        {
            "Sağda basit normal kutup var. y kutupsuzsa sol taraf düzenli, kutupluysa kutup mertebesi en az iki."
        } else if gs.len() == 1 && a.deg() > b.deg() && rate.bounds(self, l, &f, &gs)?.1 < 0 {
            "Çarpımın derecesi türevinkinden büyük. Negatif derece sınırı yalnız y=0 bırakıyor, sağ taraf sıfır değil."
        } else if gs.len() == 2
            && l == self.base
            && d.deg() > 0
            && d.gcd(&d.partial()?)?.deg() == 0
            && d.gcd(&gs[1].parts(self.base).1)?.deg() == 0
        {
            "İlk terimin basit kutbunu c terimi gideremez. Rasyonel bir türevin kalıntıları sıfırdır."
        } else {
            "SPDE katsayı sisteminde ilk sağ tarafın çarpanı zorunlu olarak 0."
        };
        Err(Failure::Proof(format!(
            "Liouville–Risch: {equation} denkleminin K{l} içinde çözümü yok. {}. {why}",
            trace.join(", ")
        )))
    }
}
