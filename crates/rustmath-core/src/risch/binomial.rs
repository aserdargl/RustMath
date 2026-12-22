//! Chebyshev transformations of C x^m (a+b x^n)^p dx to rational forms.
use super::*;
use algebraic::factors;

const SHAPE: &str = "İki terimli diferansiyel biçimi bulunamadı";
fn rational(x: &F) -> Result<&Q> {
    x.as_q().ok_or_else(|| SHAPE.into())
}
fn integer(x: &F) -> Result<i32> {
    small(rational(x)?)
}

fn monomial(e: &Expr, var: &str) -> Result<(F, F)> {
    use Expr::*;
    match e {
        Num(_) | ExactInt(_) => Ok((literal(e)?, int(0))),
        Var(s) if s == var => Ok((int(1), int(1))),
        Neg(a) => {
            let (c, m) = monomial(a, var)?;
            Ok((c.neg(), m))
        }
        Mul(a, b) | Div(a, b) => {
            let (c, m) = monomial(a, var)?;
            let (d, n) = monomial(b, var)?;
            if matches!(e, Div(..)) {
                Ok((c.div(&d)?, m.sub(&n)?))
            } else {
                Ok((c.mul(&d)?, m.add(&n)?))
            }
        }
        Pow(..) | Call(..) => {
            let (base, p) = factors(e)?;
            if matches!(base,Var(s) if s==var) {
                return Ok((int(1), p));
            }
            if std::ptr::eq(base, e) {
                return Err(SHAPE.into());
            }
            let k = integer(&p)?;
            let (c, m) = monomial(base, var)?;
            Ok((c.pow(k)?, m.mul(&p)?))
        }
        _ => Err(SHAPE.into()),
    }
}

struct Form {
    c: F,
    m: F,
    bin: Option<(F, F, F, F)>,
}
impl Form {
    fn parse(&mut self, e: &Expr, var: &str, sign: i64) -> Result<()> {
        use Expr::*;
        match e {
            Mul(a, b) | Div(a, b) => {
                self.parse(a, var, sign)?;
                self.parse(b, var, if matches!(e, Div(..)) { -sign } else { sign })
            }
            Neg(a) => {
                self.c = self.c.neg();
                self.parse(a, var, sign)
            }
            _ => {
                let (base, p) = factors(e)?;
                if let Add(a, b) | Sub(a, b) = base {
                    if self.bin.is_some() {
                        return Err(SHAPE.into());
                    }
                    let (mut c, mut m) = monomial(a, var)?;
                    let (mut d, mut n) = monomial(b, var)?;
                    if matches!(base, Sub(..)) {
                        d = d.neg();
                    }
                    if !m.is_zero() {
                        std::mem::swap(&mut c, &mut d);
                        std::mem::swap(&mut m, &mut n);
                    }
                    if !m.is_zero() || n.is_zero() || c.is_zero() || d.is_zero() {
                        return Err(SHAPE.into());
                    }
                    self.bin = Some((c, d, n, p.mul(&int(sign))?));
                } else {
                    let (c, m) = monomial(e, var)?;
                    self.c = self.c.mul(&c.pow(sign as i32)?)?;
                    self.m = self.m.add(&m.mul(&int(sign))?)?;
                }
                Ok(())
            }
        }
    }
}

pub(super) fn integrate(e: &Expr, var: &str) -> Result<Expr> {
    let mut form = Form {
        c: int(1),
        m: int(0),
        bin: None,
    };
    form.parse(e, var, 1)?;
    let Form { c, m, bin } = form;
    let x = Expr::Var(var.into());
    if c.is_zero() {
        return Ok(num(0));
    }
    let Some((a, b, n, p)) = bin else {
        let k = m.add(&int(1))?;
        return if k.is_zero() {
            Ok(times(rat(rational(&c)?), log_abs(x)))
        } else {
            Ok(times(
                rat(rational(&c.div(&k)?)?),
                power(x, rat(rational(&k)?)),
            ))
        };
    };
    let r = m.add(&int(1))?.div(&n)?;
    let sum = p.add(&r)?;
    // The substitution u=x^(n/2) avoids an artificial pole at x=0
    // in the reciprocal Chebyshev substitution for r = -p = 1/2.
    if sum.is_zero() && r.mul(&int(2))?.is_one() && rational(&a)?.signum() > 0 {
        let h = n.div(&int(2))?;
        let scale = sqrt_expr(&rational(&b)?.abs());
        let arg = times(
            sqrt_expr(&rational(&b.div(&a)?)?.abs()),
            power(x, rat(rational(&h)?)),
        );
        let name = if rational(&b)?.signum() > 0 {
            "asinh"
        } else {
            "arcsin"
        };
        return Ok(times(
            over(rat(rational(&c.div(&h)?)?), scale),
            call(name, arg),
        ));
    }
    let t = F::t(1);
    let mut field = Tower::new(var);
    let (sub, g) = if rational(&p)?.is_integer() {
        let l = F::real(Q::from_int(rational(&m)?.den.lcm(&rational(&n)?.den)));
        let exp = integer(&m.add(&int(1))?.mul(&l)?)? - 1;
        let base = a.add(&b.mul(&t.pow(integer(&n.mul(&l)?)?)?)?)?;
        (
            power(x, rat(rational(&l.inv()?)?)),
            c.mul(&l)?
                .mul(&t.pow(exp)?)?
                .mul(&base.pow(integer(&p)?)?)?,
        )
    } else if rational(&r)?.is_integer() || rational(&sum)?.is_integer() {
        let s = F::real(Q::from_int(rational(&p)?.den.clone()));
        let exp = integer(&p.add(&int(1))?.mul(&s)?)? - 1;
        let polynomial = plus(
            rat(rational(&a)?),
            times(rat(rational(&b)?), power(x.clone(), rat(rational(&n)?))),
        );
        let root = power(polynomial, rat(rational(&s.inv()?)?));
        let z = t.pow(integer(&s)?)?;
        if rational(&r)?.is_integer() {
            let v = z.sub(&a)?.div(&b)?;
            (
                root,
                c.mul(&s)?
                    .div(&n.mul(&b)?)?
                    .mul(&t.pow(exp)?)?
                    .mul(&v.pow(integer(&r)? - 1)?)?,
            )
        } else {
            let h = n.div(&s)?;
            let v = z.sub(&b)?.div(&a)?;
            let sub = over(root, power(x, rat(rational(&h)?)));
            (
                sub,
                c.neg()
                    .mul(&s)?
                    .div(&n.mul(&a)?)?
                    .mul(&t.pow(exp)?)?
                    .mul(&v.pow(-integer(&sum)? - 1)?)?,
            )
        }
    } else {
        return Err(Failure::Proof(format!(
            "Q({var}) üzerinde Chebyshev ölçütü: m={}, n={}, p={}. p, (m+1)/n={} ve toplamları {} tam sayı değil.",
            rational(&m)?,
            rational(&n)?,
            rational(&p)?,
            rational(&r)?,
            rational(&sum)?
        )));
    };
    field.steps[0].symbol = sub;
    field.integrate(1, g)
}
