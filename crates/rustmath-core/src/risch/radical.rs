//! One Kummer extension y^n=p. Work after extending constants to their
//! algebraic closure. Conjugate by y -> ζy and Fourier-project Liouville's
//! identity. Each character is elementary separately, and its exact part
//! must have the form v y^j (trace down any further algebraic extension).
//! A failed RDE alone says nothing about logarithms.
use super::*;
use mixed::Root;

struct Extension<'a> {
    root: &'a Root<'a>,
    p: F,
    modulus: P,
}

impl Extension<'_> {
    fn read(&self, t: &mut Tower, e: &Expr) -> Result<P> {
        use Expr::*;
        if let Some(k) = self.root.degree(e)? {
            let n = self.root.n;
            return P::from(self.p.pow(k.div_euclid(n))?).shift(k.rem_euclid(n) as usize);
        }
        if !algebraic::needed(e)? {
            return Ok(P::from(t.read(e)?));
        }
        match e {
            Neg(a) => Ok(self.read(t, a)?.neg()),
            Add(a, b) => self.read(t, a)?.add(&self.read(t, b)?),
            Sub(a, b) => self.read(t, a)?.sub(&self.read(t, b)?),
            Mul(a, b) => self.read(t, a)?.mul(&self.read(t, b)?)?.rem(&self.modulus),
            Div(a, b) => self
                .read(t, a)?
                .mul(&self.read(t, b)?.inv_mod(&self.modulus)?)?
                .rem(&self.modulus),
            Pow(a, b) => {
                let v = algebraic::constant(b)?.ok_or("Kök üzerinde değişken üs")?;
                let mut k = small(v.as_q().ok_or(LIMIT)?)?;
                let mut x = self.read(t, a)?;
                if k < 0 {
                    x = x.inv_mod(&self.modulus)?;
                    k = -k;
                }
                let mut y = P::one();
                while k > 0 {
                    if k % 2 == 1 {
                        y = y.mul(&x)?.rem(&self.modulus)?;
                    }
                    k /= 2;
                    if k > 0 {
                        x = x.mul(&x)?.rem(&self.modulus)?;
                    }
                }
                Ok(y)
            }
            _ => Err("Kök rasyonel bir kule katsayısına indirgenemedi".into()),
        }
    }
}

fn order(a: &F, b: &F) -> Result<i32> {
    small(a.sub(b)?.as_q().ok_or(LIMIT)?)
}

// If gcd(n, all valuations of p)=1 then no prime divisor of n can
// divide all valuations. Hence p is not a corresponding power, even
// after extending the constants. This is a sufficient irreducibility test.
fn irreducible(p: &F, mut n: i32) -> Result<bool> {
    let (a, b) = p.parts(p.level());
    for (_, m) in linear::divisors(&[a, b])? {
        let mut k = order(&m[0], &m[1])?.abs();
        while k != 0 {
            (n, k) = (k, n % k);
        }
    }
    Ok(n == 1)
}

fn partial(l: usize, v: &F) -> Result<F> {
    let (a, b) = v.parts(l);
    F::frac(
        l,
        a.partial()?.mul(&b)?.sub(&a.mul(&b.partial()?)?)?,
        b.mul(&b)?,
    )
}

fn modulo(l: usize, v: &F, w: &P) -> Result<P> {
    let (a, b) = v.parts(l);
    a.mul(&b.inv_mod(w)?)?.rem(w)
}

fn blocks(l: usize, r: &F, p: &F) -> Result<Vec<(P, linear::Row)>> {
    let (a, b) = r.parts(l);
    let (c, d) = p.parts(l);
    linear::divisors(&[a, b, c, d])
}

// At a normal place with simple pole in this character the differential
// residue is the value of R_unit * p_unit^(j/n) / Dw. Test its n-th power
// in the separable quotient. The induced derivation is D - (Dw/w') ∂t.
// A nonconstant residue anywhere rules out Liouville logarithms.
fn varying_residue(t: &Tower, l: usize, p: &F, r: &F, j: i32, n: i32) -> Result<Option<String>> {
    for (w, m) in blocks(l, r, p)? {
        let a = order(&m[0], &m[1])?;
        let b = order(&m[2], &m[3])?;
        if n * a + j * b != -n {
            continue;
        }
        let z = F::poly(l, w.clone());
        let dz = t.d(&z)?;
        if w.gcd(&dz.parts(l).0)?.deg() > 0 {
            continue;
        }
        let h = r
            .div(&z.pow(a)?)?
            .div(&dz)?
            .pow(n)?
            .mul(&p.div(&z.pow(b)?)?.pow(j)?)?;
        let v = F::poly(l, modulo(l, &h, &w)?);
        let d = t
            .d(&v)?
            .sub(&dz.mul(&partial(l, &v)?)?.div(&F::poly(l, w.partial()?))?)?;
        let derivative = F::poly(l, modulo(l, &d, &w)?);
        if !derivative.is_zero() {
            t.leading(&derivative)?;
            return Ok(Some(format!(
                "{} modülünde kalıntının {n}. kuvveti {}, türevi {} olduğundan sabit değil.",
                t.show(&z)?,
                t.show(&v)?,
                t.show(&derivative)?
            )));
        }
    }
    Ok(None)
}

// In the constant-coefficient curve case write the form as r p^(j/n) dt.
// At w=0 a fractional order cannot contribute a residue: on passing to
// w=s^e the exponent becomes e*(order+1)-1 modulo e. For integral
// negative order -k take the (k-1)st derivative of the unit in w,
// omitting its nonvanishing p_unit^(j/n) factor and the factorial.
fn zero_at(l: usize, r: &F, p: &F, w: &P, a: i32, b: i32, weight: (i32, i32)) -> Result<bool> {
    let (j, n) = weight;
    if (j * b) % n != 0 {
        return Ok(true);
    }
    let k = -a - j * b / n;
    if k <= 0 {
        return Ok(true);
    }
    if k > 16 {
        return Err(LIMIT.into());
    }
    let z = F::poly(l, w.clone());
    let dw = F::poly(l, w.partial()?);
    let unit = p.div(&z.pow(b)?)?;
    let rate = partial(l, &unit)?
        .mul(&int(j as i64))?
        .div(&unit.mul(&int(n as i64))?)?;
    let mut g = r.div(&z.pow(a)?)?.div(&dw)?;
    for _ in 1..k {
        g = partial(l, &g)?.add(&rate.mul(&g)?)?.div(&dw)?;
    }
    Ok(modulo(l, &g, w)?.zero())
}

fn reciprocal(l: usize, v: &F) -> Result<F> {
    let (a, b) = v.parts(l);
    let s = F::t(l).inv()?;
    a.eval(&s)?.div(&b.eval(&s)?)
}

fn pure(l: usize, base: usize, v: &F) -> bool {
    let (a, b) = v.parts(l);
    a.0.iter().chain(&b.0).all(|c| c.level() < base)
}

fn residue_free(t: &Tower, l: usize, p: &F, r: &F, j: i32, n: i32) -> Result<bool> {
    if !t.exp(l) || t.step(l).rate.level() >= t.base || !pure(l, t.base, p) || !pure(l, t.base, r) {
        return Ok(false);
    }
    // dt/(rate*t) includes the special place t=0, also when it is
    // ramified. The scale 1/rate is nonzero and constant.
    let f = r.div(&F::t(l))?;
    for (w, m) in blocks(l, &f, p)? {
        if !zero_at(
            l,
            &f,
            p,
            &w,
            order(&m[0], &m[1])?,
            order(&m[2], &m[3])?,
            (j, n),
        )? {
            return Ok(false);
        }
    }
    // Infinity: t=1/s, dt=-ds/s². There are no other possible poles.
    let g = reciprocal(l, &f)?.div(&F::t(l).pow(2)?)?.neg();
    let h = reciprocal(l, p)?;
    let ord = |v: &F| {
        let (a, b) = v.parts(l);
        a.ord() as i32 - b.ord() as i32
    };
    zero_at(l, &g, &h, &P::t(), ord(&g), ord(&h), (j, n))
}

// For a double zero on a single Fourier harmonic, p=c+b*z^m+d/z^m
// with 4bd=c². Set u=Dp/(k*y), k=m*phase'. Then u²=2c-p and
// Du=-k*y/2 on either sign interval. This also handles the logarithmic
// primitive of 1/y, which is not an exact derivative on the curve.
fn folded_phase(t: &Tower, l: usize, p: &F, r: &F, y: &Expr) -> Result<Option<Expr>> {
    if !matches!(t.step(l).kind, Kind::Exp(_, true)) || t.step(l).rate.level() >= t.base {
        return Ok(None);
    }
    let (a, b) = p.parts(l);
    let m = b.ord();
    if m == 0
        || b.deg() != m as i32
        || a.deg() != (2 * m) as i32
        || a.0
            .iter()
            .enumerate()
            .any(|(i, v)| v.level() >= t.base || (i % m != 0 && !v.is_zero()))
        || a.at(m).pow(2)? != int(4).mul(&a.lc())?.mul(&a.at(0))?
    {
        return Ok(None);
    }
    let coeff = r.mul(p)?;
    if coeff.level() >= t.base {
        return Ok(None);
    }
    let k = t.step(l).rate.mul(&int(m as i64))?.div(&F::i())?;
    let u = over(t.real(&t.d(p)?.div(&k)?)?, y.clone());
    let mut sub = Tower::with_constants(&t.var, &t.constant_names());
    sub.steps[t.base - 1].symbol = u;
    let den = a.at(m).mul(&int(2))?.sub(&F::t(t.base).pow(2)?)?;
    let f = int(-2).mul(&coeff)?.div(&k.mul(&den)?)?;
    Ok(sub.integrate(t.base, f).ok())
}

pub(super) fn integrate(t: &mut Tower, e: &Expr, root: &Root) -> Result<Expr> {
    let p = t.build(root.p)?;
    let n = root.n;
    if p.level() < t.base {
        return Err("Sabit kökün dalı belirlenemedi".into());
    }
    let modulus = P::one().shift(n as usize)?.sub(&P::from(p.clone()))?;
    let parts = Extension {
        root,
        p: p.clone(),
        modulus,
    }
    .read(t, e)?;
    let l = t.steps.len();
    let full = irreducible(&p, n)?;
    let mut out = num(0);
    for (j, r) in parts.0.iter().enumerate().skip(1) {
        if r.is_zero() {
            continue;
        }
        let j = j as i32;
        if n == 2
            && let Some(term) = folded_phase(t, l, &p, r, &root.y)?
        {
            out = plus(out, term);
            continue;
        }
        let weight = int(j as i64).div(&int(n as i64))?;
        match t.solve_radical(p.clone(), weight, r.clone()) {
            Ok(v) => {
                let mut term = times(t.real(&v)?, power(root.y.clone(), num(j as i64)));
                if v.parts(l).1.deg() > 0 {
                    let alt = over(
                        t.real(&v.mul(&p)?)?,
                        power(root.y.clone(), num((n - j) as i64)),
                    );
                    if crate::expr_to_latex(&alt).len() < crate::expr_to_latex(&term).len() {
                        term = alt;
                    }
                }
                out = plus(out, term);
            }
            Err(Failure::Proof(why)) => {
                if !full || p.level() != l || l <= t.base {
                    return Err("Kökün indirgenemezliği veya üst kule koşulu doğrulanamadı".into());
                }
                let criterion = if residue_free(t, l, &p, r, j, n)? {
                    // On a complete curve zero residues kill the log part:
                    // expand constants in a Q-basis, clear denominators, and
                    // each product has zero divisor, hence is constant.
                    format!(
                        "Dallanma noktaları, t{l}=0 ve sonsuz dahil tüm kalıntılar sıfır. Logaritmik kısım yok. {why}"
                    )
                } else if let Some(witness) = varying_residue(t, l, &p, r, j, n)? {
                    witness
                } else {
                    return Err(
                        "Kalıntıların sıfır olduğu veya bölenin torsiyonu kanıtlanamadı".into(),
                    );
                };
                t.leading(r)?;
                t.leading(&t.step(l).rate)?;
                return Err(Failure::Proof(format!(
                    "{} y^{n}={}, y→ζy iz ayrışımı, j={j}. Liouville–Rosenlicht. {criterion}",
                    t.description(),
                    crate::expr_to_latex(root.p)
                )));
            }
            Err(e) => return Err(e),
        }
    }
    match t.integrate(l, parts.at(0)) {
        Ok(a) => Ok(plus(out, a)),
        Err(Failure::Proof(s)) if full => Err(Failure::Proof(format!(
            "{} İz bileşeni. {s}",
            t.description()
        ))),
        Err(Failure::Proof(_)) => Err("Kökün derecesi doğrulanamadı".into()),
        r => r,
    }
}
