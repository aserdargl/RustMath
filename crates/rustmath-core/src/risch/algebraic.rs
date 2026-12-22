//! A single quadratic function field and Chebyshev binomial differentials.
use super::*;

pub(super) fn constant(e: &Expr) -> Result<Option<F>> {
    use Expr::*;
    Ok(match e {
        Num(_) | ExactInt(_) => Some(literal(e)?),
        Neg(a) => constant(a)?.map(|c| c.neg()),
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
            let (Some(x), Some(y)) = (constant(a)?, constant(b)?) else {
                return Ok(None);
            };
            Some(match e {
                Add(..) => x.add(&y)?,
                Sub(..) => x.sub(&y)?,
                Mul(..) => x.mul(&y)?,
                Div(..) => x.div(&y)?,
                _ => x.pow(small(y.as_q().ok_or(LIMIT)?)?)?,
            })
        }
        _ => None,
    })
}
pub(super) fn needed(e: &Expr) -> Result<bool> {
    use Expr::*;
    Ok(match e {
        Call(n, a) => matches!(n.as_str(), "sqrt" | "cbrt") || needed(a)?,
        Neg(a) | Abs(a) => needed(a)?,
        Pow(a, b) => {
            (!matches!(&**a,Var(s) if s=="e")
                && constant(b)?.is_some_and(|c| c.as_q().is_some_and(|q| !q.is_integer())))
                || needed(a)?
                || needed(b)?
        }
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => needed(a)? || needed(b)?,
        _ => false,
    })
}

fn base_power(e: &Expr) -> Result<(&Expr, F)> {
    match e {
        Expr::Call(n, a) if n == "sqrt" => Ok((a, int(1).div(&int(2))?)),
        Expr::Call(n, a) if n == "cbrt" => Ok((a, int(1).div(&int(3))?)),
        Expr::Pow(a, b) => Ok((a, constant(b)?.ok_or("Cebirsel ve aşkın kuleler karışık")?)),
        _ => Ok((e, int(1))),
    }
}

#[derive(Clone)]
struct Quad(F, F); // a + b y
impl Quad {
    fn mul(&self, b: &Self, p: &F) -> Result<Self> {
        Ok(Self(
            self.0.mul(&b.0)?.add(&self.1.mul(&b.1)?.mul(p)?)?,
            self.0.mul(&b.1)?.add(&self.1.mul(&b.0)?)?,
        ))
    }
    fn inv(&self, p: &F) -> Result<Self> {
        let norm = self.0.pow(2)?.sub(&self.1.pow(2)?.mul(p)?)?;
        Ok(Self(self.0.div(&norm)?, self.1.neg().div(&norm)?))
    }
}

struct Curve<'a> {
    var: &'a str,
    radicand: Option<F>,
}
impl Curve<'_> {
    fn p(&self) -> F {
        self.radicand.clone().unwrap_or_else(|| int(0))
    }
    fn read(&mut self, e: &Expr) -> Result<Quad> {
        use Expr::*;
        match e {
            Num(_) | ExactInt(_) => Ok(Quad(literal(e)?, int(0))),
            Var(s) if s == self.var => Ok(Quad(F::t(1), int(0))),
            Neg(a) => {
                let v = self.read(a)?;
                Ok(Quad(v.0.neg(), v.1.neg()))
            }
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
                let x = self.read(a)?;
                let y = self.read(b)?;
                match e {
                    Add(..) => Ok(Quad(x.0.add(&y.0)?, x.1.add(&y.1)?)),
                    Sub(..) => Ok(Quad(x.0.sub(&y.0)?, x.1.sub(&y.1)?)),
                    Mul(..) => x.mul(&y, &self.p()),
                    _ => x.mul(&y.inv(&self.p())?, &self.p()),
                }
            }
            Pow(..) | Call(..) => {
                let (base, k) = base_power(e)?;
                if std::ptr::eq(base, e) {
                    return Err("Cebirsel ve aşkın kuleler karışık".into());
                }
                let mut x = self.read(base)?;
                let mut n = if k.as_q().ok_or(LIMIT)?.is_integer() {
                    small(k.as_q().ok_or(LIMIT)?)?
                } else {
                    let n = small(k.mul(&int(2))?.as_q().ok_or(LIMIT)?)?;
                    let (p, d) = x.0.parts(1);
                    if !x.1.is_zero()
                        || d.deg() > 0
                        || p.deg() < 1
                        || p.gcd(&p.partial()?)?.deg() > 0
                        || self.radicand.as_ref().is_some_and(|u| *u != x.0)
                    {
                        return Err("Tek bir kare-serbest polinom kökü gerekli".into());
                    }
                    self.radicand = Some(x.0);
                    x = Quad(int(0), int(1));
                    n
                };
                if n < 0 {
                    x = x.inv(&self.p())?;
                    n = -n;
                }
                let mut v = Quad(int(1), int(0));
                while n > 0 {
                    if n % 2 == 1 {
                        v = v.mul(&x, &self.p())?;
                    }
                    n /= 2;
                    if n > 0 {
                        x = x.mul(&x, &self.p())?;
                    }
                }
                Ok(v)
            }
            _ => Err("Desteklenmeyen cebirsel uzantı".into()),
        }
    }
}

// R dx/y modulo d(B y) = (P B' + P' B/2) dx/y.
// At a branch divisor w|P a pole of order m is removed with w^-m;
// elsewhere w^(1-m) removes a repeated pole. Simple unbranched poles
// have nonzero residues on the two sheets and require a divisor test.
fn curve_reduce(t: &Tower, p: &P, mut r: F) -> Result<(F, P)> {
    let poly = F::poly(1, p.clone());
    let half = F::poly(1, p.partial()?).div(&int(2))?;
    let mut primitive = int(0);
    loop {
        let (a, b) = r.parts(1);
        if b.deg() == 0 {
            break;
        }
        let mut term = None;
        for (w, m) in linear::divisors(&[b.clone(), p.clone()])? {
            let k = small(m[0].as_q().ok_or(LIMIT)?)?;
            if k == 0 {
                continue;
            }
            let branch = !m[1].is_zero();
            if k == 1 && !branch {
                return Err("Sıfır olmayan sonlu kalıntı: bölenin torsiyonu kanıtlanmadı".into());
            }
            let z = F::poly(1, w.clone());
            let den = z.pow(k)?.parts(1).0;
            let rest = b.exact(&den)?;
            let lead = if branch {
                p.exact(&w)?
                    .mul(&w.partial()?)?
                    .scale(&int(1 - 2 * k as i64).div(&int(2))?)?
            } else {
                p.mul(&w.partial()?)?.scale(&int(1 - k as i64))?
            };
            let u = a.mul(&rest.mul(&lead)?.inv_mod(&w)?)?.rem(&w)?;
            term = Some(F::poly(1, u).div(&z.pow(if branch { k } else { k - 1 })?)?);
            break;
        }
        let v = term.ok_or(LIMIT)?;
        r = r.sub(&poly.mul(&t.d(&v)?)?.add(&half.mul(&v)?)?)?;
        primitive = primitive.add(&v)?;
    }
    let mut a = r.parts(1).0;
    let dp = p.partial()?;
    while a.deg() >= p.deg() - 1 {
        let k = a.deg() + 1 - p.deg();
        let c = a
            .lc()
            .mul(&int(2))?
            .div(&p.lc().mul(&int((2 * k + p.deg()) as i64))?)?;
        let u = P::from(c).shift(k as usize)?;
        a = a.sub(
            &p.mul(&u.partial()?)?
                .add(&dp.mul(&u)?.scale(&int(1).div(&int(2))?)?)?,
        )?;
        primitive = primitive.add(&F::poly(1, u))?;
    }
    Ok((primitive, a))
}

// At odd degree there is one ramified infinity and no residue. At even
// degree 2d use s=1/x and expand (s^(2d) P(1/s)/lc(P))^(-1/2)
// by 2 A B' + A' B = 0. The two residues differ only by sign.
fn infinity(p: &P, a: &P) -> Result<F> {
    if p.deg() % 2 == 1 {
        return Ok(int(0));
    }
    let d = p.deg() / 2;
    let mut series = vec![int(1)];
    let mut r = int(0);
    for j in 0..=a.deg() - d + 1 {
        if j > 0 {
            let mut c = int(0);
            for k in 1..=j {
                let h = p
                    .at((p.deg() - k) as usize)
                    .mul(&series[(j - k) as usize])?;
                c = c.sub(&h.mul(&int((2 * j - k) as i64))?)?;
            }
            series.push(c.div(&p.lc().mul(&int(2 * j as i64))?)?);
        }
        r = r.add(&a.at((j + d - 1) as usize).mul(&series[j as usize])?)?;
    }
    Ok(r)
}

// Euler parametrizations for genus zero, including simple poles. Pull
// back R(x) dx/y without adjoining a second algebraic generator.
fn conic(t: &Tower, p: &P, y: Expr, r: F) -> Result<Expr> {
    let (a, b, c) = (p.at(2), p.at(1), p.at(0));
    let z = F::t(1);
    let x = t.step(1).symbol.clone();
    let (param, u, jac) = if let Some(s) = rational_sqrt(&a) {
        // y = sx + z; the linear case s=0 is included.
        let d = b.sub(&s.mul(&z)?.mul(&int(2))?)?;
        (
            minus(y, times(t.real(&s)?, x)),
            z.pow(2)?.sub(&c)?.div(&d)?,
            int(2).div(&d)?,
        )
    } else if let Some(s) = rational_sqrt(&c) {
        // y = s + zx; rationalize (y-s)/x at x=0.
        let d = z.pow(2)?.sub(&a)?;
        (
            over(
                plus(t.real(&b)?, times(t.real(&a)?, x)),
                plus(y, t.real(&s)?),
            ),
            b.sub(&s.mul(&z)?.mul(&int(2))?)?.div(&d)?,
            int(-2).div(&d)?,
        )
    } else if let Some(s) = rational_sqrt(&b.pow(2)?.sub(&a.mul(&c)?.mul(&int(4))?)?) {
        let root = s.sub(&b)?.div(&a.mul(&int(2))?)?;
        let d = z.pow(2)?.sub(&a)?;
        (
            over(y, minus(x, t.real(&root)?)),
            root.add(&s.div(&d)?)?,
            int(-2).div(&d)?,
        )
    } else {
        return Err("Konik için rasyonel parametre bulunamadı".into());
    };
    let (num, den) = r.parts(1);
    let g = num.eval(&u)?.div(&den.eval(&u)?)?.mul(&jac)?;
    let mut sub = Tower::new(&t.var);
    sub.steps[0].symbol = param;
    sub.integrate(1, g)
}

fn curve(e: &Expr, var: &str) -> Result<Expr> {
    let t = Tower::new(var);
    let mut c = Curve {
        var,
        radicand: None,
    };
    let Quad(a, b) = c.read(e)?;
    let poly = c.radicand.ok_or("Kök belirlenemedi")?;
    let p = poly.parts(1).0;
    let y = call("sqrt", t.real(&poly)?);
    let odd = b.mul(&poly)?;
    if p.deg() <= 2 && odd.parts(1).1.deg() > 0 {
        return Ok(plus(conic(&t, &p, y, odd)?, t.integrate(1, a)?));
    }
    let (u, r) = curve_reduce(&t, &p, odd)?;
    let mut ans = times(t.real(&u)?, y.clone());
    if !r.zero() {
        if p.deg() == 2 {
            // Complete the square. The asinh branch is real on the whole
            // line, the log branch uses absolute value on both outer rays.
            let a = p.lc().as_q().ok_or(LIMIT)?.clone();
            let v = t.real(&F::t(1).mul(&p.lc())?.add(&p.at(1).div(&int(2))?)?)?;
            let delta = p.at(1).pow(2)?.div(&int(4))?.sub(&p.lc().mul(&p.at(0))?)?;
            let d = delta.as_q().ok_or(LIMIT)?;
            let root = sqrt_expr(&a.abs());
            let z = if a.signum() < 0 {
                if d.signum() <= 0 {
                    return Err("Gerçel karekök aralığı yok".into());
                }
                neg(call("arcsin", over(v, sqrt_expr(d))))
            } else if d.signum() < 0 {
                call("asinh", over(v, sqrt_expr(&d.abs())))
            } else {
                log_abs(plus(v, times(root.clone(), y)))
            };
            ans = plus(ans, times(t.real(&r.at(0))?, over(z, root)));
        } else if !infinity(&p, &r)?.is_zero() {
            return Err("Sonsuzda sıfır olmayan kalıntı: torsiyon kanıtlanmadı".into());
        } else {
            return Err(Failure::Proof(format!(
                "Q({var},y), y²={}. Hermite indirgemesi: ({}) d{var}/y. Sonlu noktalarda ve sonsuzda kalıntılar sıfır. Kalan sıfır değil ve derecesi {} < {} olduğundan tam diferansiyel olamaz. Liouville ölçütü.",
                t.show(&poly)?,
                t.show(&F::poly(1, r.clone()))?,
                r.deg(),
                p.deg() - 1
            )));
        }
    }
    Ok(plus(ans, t.integrate(1, a)?))
}

pub(super) fn integrate(e: &Expr, var: &str) -> Result<Expr> {
    match curve(e, var) {
        Err(Failure::Unknown(reason)) if reason != LIMIT => {
            match super::binomial::integrate(e, var) {
                Err(Failure::Unknown(r)) if r != LIMIT => Err(Failure::Unknown(reason)),
                other => other,
            }
        }
        other => other,
    }
}

pub(super) fn factors(e: &Expr) -> Result<(&Expr, F)> {
    base_power(e)
}
