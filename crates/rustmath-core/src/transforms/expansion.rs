//! Causal expansion of rational functions of s and real exponentials.
//!
//! A key d denotes exp(-d*s). Collect equal delays exactly, including
//! commensurate paths such as 3*0.1 and 0.3. Subtracting the denominator's
//! earliest delay from both sides also handles Laurent polynomials. After
//! this shift, no numerator delay may be negative. Every delayed D_j/D_0
//! must be bounded at infinity. Thus, uniformly for Re s >= sigma beyond
//! the finitely many zeros of D_0, sum |D_j/D_0| exp(-d_j sigma) tends to
//! zero as sigma increases. The reciprocal geometric series converges
//! there. Its causal inverse is locally finite, even for unrelated delays.
//!
//! At a jump the unilateral image does not determine a point value. Refuse
//! the jump, but allow a continuous onset (zero initial value).
use super::{Expr, Rational as Q, UniPoly as Poly, has_var};
use crate::{BigFloat, BigRational, eval_exact_rational};
use Expr::*;
use std::collections::BTreeMap;

mod coefficients;
mod quadratic;
mod summation;
pub(crate) use summation::gated_sum;
mod symbolic;
pub(super) use coefficients::evaluate;
pub(super) use symbolic::formula;

const ZERO: Q = Q { num: 0, den: 1 };
const ONE: Q = Q { num: 1, den: 1 };
const LIMIT: &str = "Gecikme açılımı derece, hassasiyet veya işlem sınırını aşıyor";
const ADVANCE: &str = "İleri zamanlı dönüşüm: negatif gecikme veya sınırsız gecikmeli katsayı";
const IMPULSE: &str = "Gecikme açılımı Dirac delta veya türevini içeriyor";
const JUMP: &str = "Gecikme serisinin sıçrama noktasında değer belirsiz";
const HINT: &str = "Gecikme serisinin genel terimi bulunamadı, --at ile pozitif bir zaman verin";
const MAX_DELAYS: usize = 4096;
const MAX_DEGREE: usize = 32;

type Series = BTreeMap<Q, Poly>;
type Result<T> = std::result::Result<T, &'static str>;

// Avoid polynomial expansion for ordinary (non-delay) inversions.
pub(super) fn candidate(e: &Expr, include_exp: bool) -> bool {
    match e {
        Call(name, _)
            if matches!(
                name.as_str(),
                "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch"
            ) || include_exp && name == "exp" =>
        {
            true
        }
        Pow(a, _) if include_exp && matches!(&**a,Var(v) if v=="e") => true,
        Neg(v) | Call(_, v) => candidate(v, include_exp),
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
            candidate(a, include_exp) || candidate(b, include_exp)
        }
        _ => false,
    }
}

// Plain input such as "s sinh sqrt s" arrives as a left-associated
// product. Interpret reserved function names only immediately before
// the transform variable (or a square root of it). Parameter bindings
// are substituted by prepare() before this pass.
pub(super) fn implicit_calls(e: &Expr, s: &str) -> Expr {
    let expr = e.map_children(&mut |v| implicit_calls(v, s));
    let Mul(left, right) = &expr else {
        return expr;
    };
    if !(matches!(&**right,Var(v) if v==s)
        || matches!(&**right,Call(f,a) if f=="sqrt" && matches!(&**a,Var(v) if v==s)))
    {
        return expr;
    }
    let mut prefix = Some(left.as_ref());
    let mut arg = right.clone();
    while let Some(head) = prefix {
        let (rest, func) = match head {
            Mul(p, f) => (Some(p.as_ref()), f.as_ref()),
            _ => (None, head),
        };
        let Var(f) = func else {
            break;
        };
        if f == s
            || !matches!(
                f.as_str(),
                "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch" | "sqrt"
            )
        {
            break;
        }
        arg = Call(f.clone(), arg).into();
        prefix = rest;
        if f != "sqrt" {
            break;
        }
    }
    match prefix {
        Some(p) => Mul(p.clone().into(), arg),
        None => *arg,
    }
}

#[derive(Clone)]
struct Fraction {
    num: Series,
    den: Series,
}

fn single(d: Q, p: Poly) -> Series {
    if p.is_zero() {
        Series::new()
    } else {
        Series::from([(d, p)])
    }
}

fn insert(sum: &mut Series, delay: Q, term: Poly) -> Result<()> {
    let p = match sum.remove(&delay) {
        Some(prev) => prev.add(&term).ok_or(LIMIT)?,
        None => term,
    };
    if p.degree() > MAX_DEGREE || p.coeffs.iter().any(|v| v.num == i128::MIN) {
        return Err(LIMIT);
    }
    if !p.is_zero() {
        sum.insert(delay, p);
    }
    if sum.len() > 256 {
        return Err(LIMIT);
    }
    Ok(())
}

fn product(l: &Series, r: &Series) -> Result<Series> {
    let mut out = Series::new();
    for (&a, p) in l {
        for (&b, q) in r {
            insert(&mut out, (a + b).ok_or(LIMIT)?, p.mul(q).ok_or(LIMIT)?)?;
        }
    }
    Ok(out)
}

impl Fraction {
    fn plain(p: Poly) -> Self {
        Self {
            num: single(ZERO, p),
            den: single(ZERO, Poly::constant(ONE)),
        }
    }

    fn reciprocal(self) -> Result<Self> {
        if self.num.is_empty() {
            return Err("Gecikmeli dönüşümde sıfıra bölme");
        }
        Ok(Self {
            num: self.den,
            den: self.num,
        })
    }

    fn times(&self, rhs: &Self) -> Result<Self> {
        Ok(Self {
            num: product(&self.num, &rhs.num)?,
            den: product(&self.den, &rhs.den)?,
        })
    }

    fn plus(mut self, mut rhs: Self, subtract: bool) -> Result<Self> {
        if self.den != rhs.den {
            self.num = product(&self.num, &rhs.den)?;
            rhs.num = product(&rhs.num, &self.den)?;
            self.den = product(&self.den, &rhs.den)?;
        }
        for (d, p) in rhs.num {
            insert(
                &mut self.num,
                d,
                if subtract {
                    p.scale(-ONE).ok_or(LIMIT)?
                } else {
                    p
                },
            )?;
        }
        Ok(self)
    }

    fn power(mut self, n: i32) -> Result<Self> {
        if n < 0 {
            self = self.reciprocal()?;
        }
        let mut out = Self::plain(Poly::constant(ONE));
        let mut k = n.unsigned_abs();
        while k > 0 {
            if k % 2 == 1 {
                out = out.times(&self)?;
            }
            k /= 2;
            if k > 0 {
                self = self.times(&self)?;
            }
        }
        Ok(out)
    }
}

// Only the numeric path may approximate an irrational delay. Re-evaluate
// the full expansion at two precisions to detect sensitivity to that input.
const COARSE: u32 = 16;
const FINE: u32 = 26;

fn rounded(x: BigFloat, digits: u32) -> Option<Q> {
    let c = Q::from_decimal(&x.rounded(digits).to_decimal_string(digits))?;
    (!c.is_zero() || x.mantissa.is_zero()).then_some(c)
}

fn constant(e: &Expr, digits: u32) -> Option<Q> {
    let prec = digits + 16;
    let value = match e {
        Var(v) if v == "pi" || v == "π" => BigFloat::pi(prec),
        Var(v) if v == "e" => BigFloat::from_i64(1, prec).exp(),
        Call(f, arg) if f == "sqrt" => {
            let q = eval_exact_rational(arg, &Default::default())?;
            BigFloat::from_big_rational(&BigRational::from_rational(q), prec).sqrt()?
        }
        _ => return None,
    };
    rounded(value, digits)
}

fn affine(e: &Expr, s: &str, digits: Option<u32>) -> Option<(Q, Q)> {
    if !has_var(e, s)
        && let Some(c) =
            eval_exact_rational(e, &Default::default()).or_else(|| constant(e, digits?))
    {
        return (c.num != i128::MIN).then_some((ZERO, c));
    }
    let rec = |v| affine(v, s, digits);
    match e {
        Var(v) if v == s => Some((ONE, ZERO)),
        Neg(a) => {
            let (m, b) = rec(a)?;
            Some(((ZERO - m)?, (ZERO - b)?))
        }
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
            let ((m, u), (n, v)) = (rec(a)?, rec(b)?);
            match e {
                Add(..) => Some(((m + n)?, (u + v)?)),
                Sub(..) => Some(((m - n)?, (u - v)?)),
                Mul(..) if m.is_zero() || n.is_zero() => Some((((m * v)? + (n * u)?)?, (u * v)?)),
                Div(..) if n.is_zero() => Some(((m / v)?, (u / v)?)),
                _ => None,
            }
        }
        _ => None,
    }
}

fn exponential(name: &str, m: Q, offset: Q, digits: Option<u32>) -> Result<Fraction> {
    let exp = |m: Q, b: Q| {
        let c = if b.is_zero() {
            ONE
        } else if let Some(digits) = digits {
            if b.to_f64().abs() > 90. {
                return Err(LIMIT);
            }
            let x = BigFloat::from_big_rational(&BigRational::from_rational(b), digits + 16);
            rounded(x.exp(), digits)
                .filter(|x| !x.is_zero())
                .ok_or(LIMIT)?
        } else {
            return Err(HINT);
        };
        Ok(Fraction {
            num: single((ZERO - m).ok_or(LIMIT)?, Poly::constant(c)),
            ..Fraction::plain(Poly::zero())
        })
    };
    let e = exp(m, offset)?;
    if name == "exp" {
        return Ok(e);
    }
    let inv = e.clone().reciprocal()?;
    let twice = |odd| e.clone().plus(inv.clone(), odd);
    let two = Fraction::plain(Poly::constant(Q::from_int(2)));
    match name {
        "sinh" | "cosh" => twice(name == "sinh")?.times(&two.reciprocal()?),
        "sech" | "csch" => two.times(&twice(name == "csch")?.reciprocal()?),
        "tanh" | "coth" => twice(name == "tanh")?.times(&twice(name == "coth")?.reciprocal()?),
        _ => Err(HINT),
    }
}

// None leaves non-delay transforms (e.g. exp(-sqrt(s))) to the
// independent contour methods. Once recognized, invalid quotients and
// failed resource checks are errors, never permission to omit a term.
fn parse(e: &Expr, s: &str, digits: Option<u32>) -> Option<Result<Fraction>> {
    if !candidate(e, true) {
        return None;
    }
    fn read(e: &Expr, s: &str, digits: Option<u32>, seen: &mut bool) -> Result<Fraction> {
        if !has_var(e, s) {
            let c = eval_exact_rational(e, &Default::default()).ok_or(HINT)?;
            if c.num == i128::MIN {
                return Err(LIMIT);
            }
            return Ok(Fraction::plain(Poly::constant(c)));
        }
        let (name, arg) = match e {
            Call(f, a)
                if matches!(
                    f.as_str(),
                    "exp" | "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch"
                ) =>
            {
                (f.as_str(), Some(a))
            }
            Pow(b, a) if s != "e" && matches!(&**b,Var(v) if v=="e") => ("exp", Some(a)),
            _ => ("", None),
        };
        if let Some(a) = arg {
            let (m, b) = affine(a, s, digits).ok_or(HINT)?;
            *seen = true;
            return exponential(name, m, b, digits);
        }
        let mut rec = |v| read(v, s, digits, seen);
        match e {
            Var(v) if v == s => Ok(Fraction::plain(Poly::var())),
            Call(f, a) if f == s => Fraction::plain(Poly::var()).times(&rec(a)?),
            Neg(a) => Fraction::plain(Poly::constant(-ONE)).times(&rec(a)?),
            Add(a, b) | Sub(a, b) => rec(a)?.plus(rec(b)?, matches!(e, Sub(..))),
            Mul(a, b) => rec(a)?.times(&rec(b)?),
            Div(a, b) => rec(a)?.times(&rec(b)?.reciprocal()?),
            Pow(a, b) => {
                let k = eval_exact_rational(b, &Default::default()).ok_or(HINT)?;
                if !k.is_integer() {
                    return Err(HINT);
                }
                if k.num.unsigned_abs() > MAX_DEGREE as u128 {
                    return Err(LIMIT);
                }
                rec(a)?.power(k.num as i32)
            }
            _ => Err(HINT),
        }
    }
    let mut seen = false;
    let result = read(e, s, digits, &mut seen);
    (seen && !matches!(result, Err(HINT))).then_some(result)
}

struct Expansion {
    num: Series,
    base: Poly,
    feedback: Series,
    // p = s - pole. For a single repeated pole the basis is just 1/p^n.
    pole: Q,
}

fn shift(p: &Poly, c: Q) -> Result<Poly> {
    if c.is_zero() {
        return Ok(p.clone());
    }
    let linear = Poly::from_coeffs(vec![c, ONE]);
    p.coeffs.iter().rev().try_fold(Poly::zero(), |acc, &v| {
        acc.mul(&linear)
            .and_then(|a| a.add(&Poly::constant(v)))
            .ok_or(LIMIT)
    })
}

impl Expansion {
    fn new(mut f: Fraction) -> Result<Self> {
        let (origin, base) = f.den.pop_first().ok_or("Gecikmeli dönüşümde sıfır payda")?;
        let d = base.degree();
        if f.num.keys().any(|a| *a < origin) || f.den.values().any(|p| p.degree() > d) {
            return Err(ADVANCE);
        }
        let scale = (ONE / base.leading_coeff()).ok_or(LIMIT)?;
        let mut base = base.scale(scale).ok_or(LIMIT)?;
        let mut pole = ZERO;
        if d > 0 {
            let c = (base.coeffs[d - 1] / Q::from_int(-(d as i128))).ok_or(LIMIT)?;
            let p = shift(&base, c)?;
            if d == 2 || p.coeffs[..d].iter().all(Q::is_zero) {
                base = p;
                pole = c;
            }
        }
        let normalize = |terms: Series, k: Q| {
            terms
                .into_iter()
                .map(|(a, p)| {
                    let q = shift(&p, pole)?.scale(k).ok_or(LIMIT)?;
                    if q.coeffs.iter().any(|v| v.num == i128::MIN) {
                        return Err(LIMIT);
                    }
                    Ok(((a - origin).ok_or(LIMIT)?, q))
                })
                .collect::<Result<Series>>()
        };
        Ok(Self {
            num: normalize(f.num, scale)?,
            base,
            feedback: normalize(f.den, (ZERO - scale).ok_or(LIMIT)?)?,
            pole,
        })
    }

    fn single_pole(&self) -> bool {
        self.base.coeffs[..self.base.degree()]
            .iter()
            .all(Q::is_zero)
    }
}
