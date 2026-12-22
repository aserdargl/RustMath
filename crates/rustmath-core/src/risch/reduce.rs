//! Hermite reduction, Rothstein-Trager residues and polynomial descent.
use super::*;

impl Tower {
    fn hermite(&self, l: usize, mut r: F) -> Result<(F, F)> {
        let mut exact = int(0);
        loop {
            let (a, b) = r.parts(l);
            let mut normal = b.clone();
            if self.exp(l) {
                normal = P(b.0[b.ord()..].to_vec());
            }
            let mut repeat = normal.gcd(&normal.partial()?)?;
            if repeat.deg() == 0 {
                break;
            }
            let mut m = 2;
            while repeat.gcd(&repeat.partial()?)?.deg() > 0 {
                repeat = repeat.gcd(&repeat.partial()?)?;
                m += 1;
            }
            // The last gcd is the square-free block of maximal multiplicity.
            let w = repeat;
            let mut den = P::one();
            for _ in 1..m {
                den = den.mul(&w)?;
            }
            let rest = b.exact(&den.mul(&w)?)?;
            let lead = rest.mul(&self.dp(l, &w)?)?.scale(&int(1 - m))?;
            let u = a.mul(&lead.inv_mod(&w)?)?.rem(&w)?;
            let term = F::frac(l, u, den)?;
            r = r.sub(&self.d(&term)?)?;
            exact = exact.add(&term)?;
        }
        Ok((exact, r))
    }

    // R = a/(Db) modulo the square-free normal denominator. Its values
    // at the roots are the residues. Newton sums of multiplication by R
    // give the monic RT resultant without adjoining roots or factoring b.
    fn resultant(&self, l: usize, b: &P, r: &P) -> Result<P> {
        if b.deg() > 32 {
            return Err(LIMIT.into());
        }
        let mut powers = vec![int(0)];
        let mut coeff = vec![int(1)];
        let mut rp = P::one();
        let db = b.partial()?;
        for k in 1..=b.deg() as usize {
            rp = rp.mul(r)?.rem(b)?;
            // Euler trace: Tr(h) = [t^(n-1)] (h b' mod b).
            let tr = rp.mul(&db)?.rem(b)?.at(b.deg() as usize - 1);
            if tr.level() >= self.base {
                if l == self.base {
                    return Err("Rasyonel kalıntı doğrulanamadı".into());
                }
                self.leading(&self.d(&tr)?)?;
                return Err(Failure::Proof(format!(
                    "Liouville ve Rothstein–Trager: {} modülünde kalıntı {}. Kalıntıların {k}. kuvvet toplamı {} sabit değil.",
                    self.show(&F::poly(l, b.clone()))?,
                    self.show(&F::poly(l, r.clone()))?,
                    self.show(&tr)?
                )));
            }
            powers.push(tr);
            let mut c = int(0);
            for j in 1..=k {
                c = c.sub(&coeff[k - j].mul(&powers[j])?)?;
            }
            coeff.push(c.div(&int(k as i64))?);
        }
        coeff.reverse();
        P(coeff).radical()
    }

    fn residues(&self, l: usize, mut f: F, out: &mut Expr) -> Result<F> {
        let (a, d) = f.parts(l);
        let m = if self.exp(l) { d.ord() } else { 0 };
        let mut b = P(d.0[m..].to_vec());
        if b.deg() == 0 {
            return Ok(f);
        }
        let db = self.dp(l, &b)?.shift(m)?;
        let mut r = a.mul(&db.inv_mod(&b)?)?.rem(&b)?;
        let mut rt = self.resultant(l, &b, &r)?;
        while b.deg() > 0 {
            if let Some(c) = if r.deg() <= 0 {
                Some(r.at(0))
            } else if rt.0.iter().all(|v| v.as_q().is_some()) {
                rational_root(&rt)?
            } else {
                None
            } {
                let gcd = b.gcd(&r.sub(&P::from(c.clone()))?)?;
                if gcd.deg() < 1 {
                    return Err("Kalıntı çarpanı doğrulanamadı".into());
                }
                let v = F::poly(l, gcd.clone());
                let term = self.log_term(&c, &v)?;
                *out = plus(out.clone(), term);
                f = f.sub(&c.mul(&self.d(&v)?)?.div(&v)?)?;
                b = b.exact(&gcd)?;
                rt = rt.exact(&P(vec![c.neg(), int(1)]))?;
                r = r.rem(&b)?;
            } else if l == self.base
                && (b.deg() == 3 || (b.deg() == 4 && b.at(1).is_zero() && b.at(3).is_zero()))
                && b.0.iter().chain(r.0.iter()).all(|v| v.as_q().is_some())
            {
                let proper = r.mul(&b.partial()?)?.rem(&b)?;
                let term = if b.deg() == 3 {
                    rational::cubic(self, &proper, &b)?
                } else {
                    rational::biquadratic(self, &proper, &b)?
                };
                *out = plus(out.clone(), term);
                f = f.sub(&F::frac(l, proper, b)?)?;
                break;
            } else if b.deg() == 2 && l == self.base && self.base > 1 && r.deg() == 1 {
                let proper = r.mul(&b.partial()?)?.rem(&b)?;
                let term = rational::parameter_pair(self, &proper, &b)?;
                *out = plus(out.clone(), term);
                f = f.sub(&F::frac(l, proper, b)?)?;
                break;
            } else if b.deg() == 2 && r.deg() == 1 {
                // Two conjugate residues m ± sqrt(c). Centering the variable
                // at the midpoint gives v^2-c = h^2 b and real log/atan forms.
                let h = r.at(1);
                let half = b.at(1).div(&int(2))?;
                let mean = r.at(0).sub(&h.mul(&half)?)?;
                let c = half.pow(2)?.sub(&b.at(0))?.mul(&h.pow(2)?)?;
                let v = F::t(l).add(&half)?.mul(&h)?;
                let w = F::poly(l, b);
                if self.steps[..l]
                    .iter()
                    .any(|s| matches!(s.kind, Kind::Exp(_, true)))
                {
                    return Err("Karmaşık kalıntı çifti için gerçel dal belirlenemedi".into());
                }
                let pair = if let Some(s) = rational_sqrt(&c.neg()) {
                    times(
                        self.real(&s.mul(&int(2))?)?,
                        call("arctan", self.real(&v.neg().div(&s)?)?),
                    )
                } else {
                    quadratic_log(&self.real(&v)?, c.as_q().ok_or(ROOT_SUM)?)?
                };
                *out = plus(out.clone(), plus(self.log_term(&mean, &w)?, pair));
                f = f.sub(&mean.mul(&self.d(&w)?)?.div(&w)?)?.sub(
                    &int(2)
                        .mul(&c)?
                        .mul(&self.d(&v)?)?
                        .div(&v.pow(2)?.sub(&c)?)?,
                )?;
                break;
            } else {
                return Err(ROOT_SUM.into());
            }
        }
        Ok(f)
    }

    pub fn integrate(&self, l: usize, f: F) -> Result<Expr> {
        if f.level() < self.base {
            return Ok(times(self.real(&f)?, self.step(self.base).symbol.clone()));
        }
        if l > f.level() {
            return self.integrate(f.level(), f);
        }
        let (mut exact, r) = self.hermite(l, f)?;
        let mut out = num(0);
        let mut rem = self.residues(l, r, &mut out)?;
        let (a, b) = rem.parts(l);
        let t = F::t(l);
        match &self.step(l).kind {
            Kind::Constant(_) => return Err(LIMIT.into()),
            Kind::Base => {
                if b.deg() > 0 {
                    return Err(ROOT_SUM.into());
                }
                for (i, c) in a.0.iter().enumerate() {
                    let k = i as i32 + 1;
                    exact = exact.add(&t.pow(k)?.mul(c)?.div(&int(k as i64))?)?;
                }
                rem = int(0);
            }
            Kind::Log(_) => {
                if b.deg() > 0 {
                    return Err("Hermite indirgemesi tamamlanamadı".into());
                }
                // A logarithmic derivative has no positive primitive degree.
                // At degree k the only freedom above it is c t^(k+1).
                for k in (1..=a.deg()).rev() {
                    let g = rem.parts(l).0.at(k as usize);
                    if g.is_zero() {
                        continue;
                    }
                    let w = self.step(l).rate.mul(&int((k + 1) as i64))?;
                    let (y, c) = self.solve(l - 1, int(0), vec![g, w.neg()])?;
                    let term = t.pow(k)?.mul(&y.add(&t.mul(&c[1])?)?)?;
                    rem = rem.sub(&self.d(&term)?)?;
                    exact = exact.add(&term)?;
                }
            }
            Kind::Exp(g, _) => {
                if b.ord() as i32 != b.deg() {
                    return Err("Normal payda kaldı".into());
                }
                for (j, c) in a.0.iter().enumerate() {
                    let k = j as i32 - b.deg();
                    if k == 0 || c.is_zero() {
                        continue;
                    }
                    let (y, _) = self.solve(l - 1, g.mul(&int(k as i64))?, vec![c.clone()])?;
                    let term = y.mul(&t.pow(k)?)?;
                    rem = rem.sub(&self.d(&term)?)?;
                    exact = exact.add(&term)?;
                }
            }
        }
        if rem.level() >= l {
            return Err("Kule derecesi düşmedi".into());
        }
        out = plus(out, self.real(&exact)?);
        if !rem.is_zero() {
            out = plus(out, self.integrate(l - 1, rem)?);
        }
        Ok(out)
    }
}

const ROOT_SUM: &str = "Sabit kalıntılar için desteklenmeyen cebirsel çarpan (RootSum)";

// Rational root theorem. A search limit only affects representation of
// elementary logarithms. It never certifies an irreducible polynomial.
fn rational_root(p: &P) -> Result<Option<F>> {
    if p.deg() == 1 {
        return Ok(Some(p.at(0).neg().div(&p.lc())?));
    }
    if p.at(0).is_zero() {
        return Ok(Some(int(0)));
    }
    let mut den = BigInt::one();
    for c in &p.0 {
        den = den.lcm(&c.as_q().ok_or(ROOT_SUM)?.den);
    }
    let scaled = |v: F| -> Result<Vec<i64>> {
        let a = v.mul(&F::real(Q::from_int(den.clone())))?;
        let n = a
            .as_q()
            .ok_or(ROOT_SUM)?
            .num
            .abs()
            .to_u64()
            .filter(|&n| n <= 10_000_000)
            .ok_or(ROOT_SUM)?;
        let mut divs = vec![];
        for i in 1..=n {
            if i * i > n {
                break;
            }
            if n % i == 0 {
                divs.push(i as i64);
                if n != i * i {
                    divs.push((n / i) as i64);
                }
            }
        }
        Ok(divs)
    };
    let (Ok(nums), Ok(dens)) = (scaled(p.at(0)), scaled(p.lc())) else {
        return Ok(None);
    };
    for n in nums {
        for d in &dens {
            for sign in [1, -1] {
                let c = int(n * sign).div(&int(*d))?;
                if p.eval(&c)?.is_zero() {
                    return Ok(Some(c));
                }
            }
        }
    }
    Ok(None)
}

fn quadratic_log(v: &Expr, c: &Q) -> Result<Expr> {
    if c.is_zero() {
        return Err(ROOT_SUM.into());
    }
    let s = sqrt_expr(&c.abs());
    if c.signum() > 0 {
        Ok(times(
            s.clone(),
            log_abs(over(minus(v.clone(), s.clone()), plus(v.clone(), s))),
        ))
    } else {
        Ok(times(
            times(num(-2), s.clone()),
            call("arctan", over(v.clone(), s)),
        ))
    }
}
