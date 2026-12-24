//! `∫ R(t)·√P₁(t)·√P₂(t)… dt` over ℚ(t), where `t` is the variable itself or a circular or
//! hyperbolic function of a linear argument. Square roots are combined into one curve
//! `y² = P(t)`, `P` square-free; Hermite reduction then leaves differentials of the first,
//! second and third kind: logarithms and arctangents for degree ≤ 2, elliptic integrals in
//! Legendre form for degree 3 and 4 (Byrd & Friedman, 250–260 and 336).
//!
//! `y` always carries its own expression, so algebraic primitives hold on every branch; the
//! remaining choices (interval between branch points, sign of `y`) are settled by verification.
use std::collections::BTreeMap;

use super::real::{Pair, Real, at, factor, roots};
use super::*;

type Elem = BTreeMap<u32, F>;

const FORM: &str = "Tek değişkenli karekök biçimi değil";

#[derive(Clone, Copy, PartialEq, Debug)]
enum Chart {
    Plain,
    Cos,
    Sin,
    Tan,
    Cosh,
    Sinh,
    Tanh,
    Exp,
}
use Chart::*;

struct Reader<'a> {
    var: &'a str,
    chart: Chart,
    /// slope and shift of the argument
    line: (Q, Q),
    arg: Expr,
    gens: Vec<(F, Expr)>,
}

fn one(f: F) -> Elem {
    if f.is_zero() { Elem::new() } else { Elem::from([(0, f)]) }
}

/// `e` as `a·var + b` with rational constants.
fn linear_form(e: &Expr, var: &str) -> Option<(Q, Q)> {
    use Expr::*;
    let pair = |a: &Expr, b: &Expr| Some((linear_form(a, var)?, linear_form(b, var)?));
    Some(match e {
        Var(v) if v == var => (q(1), q(0)),
        Num(_) | ExactInt(_) => (q(0), literal(e).ok()?.as_q()?.clone()),
        Neg(a) => {
            let (a, b) = linear_form(a, var)?;
            (q(0) - a, q(0) - b)
        }
        Add(a, b) => {
            let (x, y) = pair(a, b)?;
            (x.0 + y.0, x.1 + y.1)
        }
        Sub(a, b) => {
            let (x, y) = pair(a, b)?;
            (x.0 - y.0, x.1 - y.1)
        }
        Mul(a, b) => {
            let (x, y) = pair(a, b)?;
            if x.0.is_zero() {
                (y.0 * x.1.clone(), y.1 * x.1)
            } else if y.0.is_zero() {
                (x.0 * y.1.clone(), x.1 * y.1)
            } else {
                return None;
            }
        }
        Div(a, b) => {
            let (x, y) = pair(a, b)?;
            if !y.0.is_zero() || y.1.is_zero() {
                return None;
            }
            ((x.0 / y.1.clone())?, (x.1 / y.1)?)
        }
        _ => return None,
    })
}

/// `f = s²·P` with a square-free polynomial `P`.
fn split_square(f: &F) -> Result<(F, P)> {
    let (n, d) = f.parts(1);
    let whole = n.mul(&d)?;
    let (mut s, mut p) = (P::one(), P::from(whole.lc()));
    for (w, m) in linear::divisors(&[whole])? {
        let k = small(m[0].as_q().ok_or(LIMIT)?)?;
        for _ in 0..k / 2 {
            s = s.mul(&w)?;
        }
        if k % 2 == 1 {
            p = p.mul(&w)?;
        }
    }
    let mut s = F::poly(1, s).div(&F::poly(1, d))?;
    if p.deg() == 0
        && let Some(r) = rational_sqrt(&p.at(0))
    {
        s = s.mul(&r)?;
        p = P::one();
    }
    Ok((s, p))
}

/// Polynomial in primitives (inverse functions, logarithms, the variable itself) over [Elem].
type Poly = BTreeMap<Vec<u8>, Elem>;

impl Reader<'_> {
    fn base(&self, mask: u32) -> Result<F> {
        (0..self.gens.len()).filter(|k| mask >> k & 1 == 1).try_fold(int(1), |f, k| f.mul(&self.gens[k].0))
    }
    fn collect(&self, out: &mut Poly, m: Vec<u8>, c: &Elem) -> Result<()> {
        let sum = self.add(&out.remove(&m).unwrap_or_default(), c, 1)?;
        if !sum.is_empty() {
            out.insert(m, sum);
        }
        Ok(())
    }
    fn poly_mul(&self, a: &Poly, b: &Poly) -> Result<Poly> {
        let mut out = Poly::new();
        for (i, x) in a {
            for (j, y) in b {
                self.collect(&mut out, i.iter().zip(j).map(|(p, q)| p + q).collect(), &self.mul(x, y)?)?;
            }
        }
        if out.len() > 64 { Err(LIMIT.into()) } else { Ok(out) }
    }
    /// Read `e` as a polynomial in `funcs`; everything else must lie in the algebraic field.
    fn poly(&mut self, e: &Expr, funcs: &[Expr]) -> Result<Poly> {
        use Expr::*;
        let mut index = vec![0u8; funcs.len()];
        if let Some(k) = funcs.iter().position(|f| f == e) {
            index[k] = 1;
            return Ok(Poly::from([(index, one(int(1)))]));
        }
        if !funcs.iter().any(|f| contains(e, f)) {
            let a = self.read(e)?;
            return Ok(if a.is_empty() { Poly::new() } else { Poly::from([(index, a)]) });
        }
        match e {
            Neg(a) => {
                let a = self.poly(a, funcs)?;
                self.poly_mul(&a, &Poly::from([(index, one(int(-1)))]))
            }
            Add(a, b) | Sub(a, b) => {
                let (mut x, y) = (self.poly(a, funcs)?, self.poly(b, funcs)?);
                for (m, c) in y {
                    let c = if matches!(e, Sub(..)) { self.add(&Elem::new(), &c, -1)? } else { c };
                    self.collect(&mut x, m, &c)?;
                }
                Ok(x)
            }
            Mul(a, b) => {
                let (x, y) = (self.poly(a, funcs)?, self.poly(b, funcs)?);
                self.poly_mul(&x, &y)
            }
            Div(a, b) => {
                let x = self.poly(a, funcs)?;
                let y = self.read(b)?;
                let y = self.inv(&y)?;
                self.poly_mul(&x, &Poly::from([(index, y)]))
            }
            Pow(a, b) => {
                let n = small(&literal_ratio(b)?)?;
                if !(0..=12).contains(&n) {
                    return Err(FORM.into());
                }
                let x = self.poly(a, funcs)?;
                let mut out = Poly::from([(index, one(int(1)))]);
                for _ in 0..n {
                    out = self.poly_mul(&out, &x)?;
                }
                Ok(out)
            }
            _ => Err(FORM.into()),
        }
    }
    fn mul(&self, a: &Elem, b: &Elem) -> Result<Elem> {
        let mut out = Elem::new();
        for (i, x) in a {
            for (j, y) in b {
                let mut c = x.mul(y)?;
                for (k, g) in self.gens.iter().enumerate() {
                    if i & j & (1 << k) != 0 {
                        c = c.mul(&g.0)?;
                    }
                }
                self.put(&mut out, i ^ j, c)?;
            }
        }
        Ok(out)
    }
    fn put(&self, out: &mut Elem, mask: u32, c: F) -> Result<()> {
        let sum = match out.remove(&mask) {
            Some(old) => old.add(&c)?,
            None => c,
        };
        if !sum.is_zero() {
            out.insert(mask, sum);
        }
        Ok(())
    }
    fn add(&self, a: &Elem, b: &Elem, sign: i64) -> Result<Elem> {
        let mut out = a.clone();
        for (m, c) in b {
            self.put(&mut out, *m, c.mul(&int(sign))?)?;
        }
        Ok(out)
    }
    fn inv(&self, a: &Elem) -> Result<Elem> {
        let (mut top, mut low) = (one(int(1)), a.clone());
        while low.len() > 1 {
            let bit = low.keys().fold((0, u32::MAX), |s, m| (s.0 | m, s.1 & m));
            let k = (bit.0 & !bit.1).trailing_zeros();
            let conj: Elem = low.iter().map(|(m, c)| (*m, if m >> k & 1 == 1 { c.neg() } else { c.clone() })).collect();
            top = self.mul(&top, &conj)?;
            low = self.mul(&low, &conj)?;
        }
        let (m, c) = low.into_iter().next().ok_or("Sıfır payda")?;
        let mut c = int(1).div(&c)?;
        for (k, g) in self.gens.iter().enumerate() {
            if m >> k & 1 == 1 {
                c = c.div(&g.0)?;
            }
        }
        self.mul(&top, &Elem::from([(m, c)]))
    }
    fn pow(&self, a: &Elem, n: i32) -> Result<Elem> {
        let mut x = if n < 0 { self.inv(a)? } else { a.clone() };
        let (mut out, mut n) = (one(int(1)), n.unsigned_abs());
        while n > 0 {
            if n % 2 == 1 {
                out = self.mul(&out, &x)?;
            }
            n /= 2;
            if n > 0 {
                x = self.mul(&x, &x)?;
            }
        }
        Ok(out)
    }
    /// Common sign of `value / (s·roots)` over the samples.
    fn side(&self, value: &Expr, s: &F, mask: u32) -> Option<i64> {
        let name = match self.chart {
            Plain => None,
            Cos => Some("cos"),
            Sin => Some("sin"),
            Tan => Some("tan"),
            Cosh => Some("cosh"),
            Sinh => Some("sinh"),
            Tanh => Some("tanh"),
            Exp => Some("exp"),
        };
        let t = name.map_or_else(|| Expr::Var(self.var.into()), |f| call(f, self.arg.clone()));
        let (n, d) = s.parts(1);
        let mut sign = 0;
        let mut env = std::collections::HashMap::new();
        for x in SAMPLES.iter().copied().chain((0..60).map(|k| k as f64 * 0.0517 - 1.5)) {
            env.insert(self.var.to_owned(), x);
            let value_of = |e: &Expr| crate::eval(e, &env).ok().filter(|v| v.is_finite());
            let (Some(v), Some(t)) = (value_of(value), value_of(&t)) else { continue };
            let roots = (0..self.gens.len()).filter(|k| mask >> k & 1 == 1).try_fold(1., |p, k| Some(p * value_of(&self.gens[k].1)?));
            let poly = |p: &P| p.0.iter().rev().try_fold(0., |a, c| Some(a * t + c.as_q()?.to_f64()));
            let (Some(roots), Some(n), Some(d)) = (roots, poly(&n), poly(&d)) else { continue };
            let here = v * roots * n * d;
            if here == 0. || !here.is_finite() {
                continue;
            }
            let here = if here > 0. { 1 } else { -1 };
            if sign == -here {
                return None;
            }
            sign = here;
        }
        (sign != 0).then_some(sign)
    }
    /// Adjoin or recognise the square root of a rational function; `value` renders it.
    fn root(&mut self, a: &Elem, value: Expr) -> Result<Elem> {
        let f = match a.iter().next() {
            None => return Ok(Elem::new()),
            Some((0, f)) if a.len() == 1 => f.clone(),
            _ => return Err(FORM.into()),
        };
        for mask in 1..1u32 << self.gens.len() {
            let (s, p) = split_square(&f.div(&self.base(mask)?)?)?;
            if p.deg() > 0 {
                continue;
            }
            // √f = ±s·√c·(known roots); the sign must be the same wherever all are real
            let Some(sign) = self.side(&value, &s, mask) else { continue };
            let s = s.mul(&int(sign))?;
            if p == P::one() {
                return Ok(Elem::from([(mask, s)]));
            }
            // the same curve up to a constant: adjoin √c instead of a second curve
            if f.level() > 0 && self.gens.len() < 6 {
                let c = p.at(0);
                if c.as_q().is_some_and(|c| c.signum() > 0) {
                    let known = (1..1u32 << self.gens.len()).find(|m| self.base(*m).is_ok_and(|b| b == c));
                    let bit = known.unwrap_or(1 << self.gens.len());
                    if known.is_none() {
                        let v = Real::of(&c)?.sqrt().e;
                        self.gens.push((c, v));
                    }
                    return self.mul(&Elem::from([(mask, s)]), &Elem::from([(bit, int(1))]));
                }
            }
        }
        if let (s, p) = split_square(&f)?
            && p == P::one()
            && s.level() == 0
        {
            return Ok(one(s));
        }
        if self.gens.len() >= 6 {
            return Err(LIMIT.into());
        }
        self.gens.push((f, value));
        Ok(Elem::from([(1 << (self.gens.len() - 1), int(1))]))
    }
    fn power(&mut self, base: &Expr, k: &Q, value: Option<Expr>) -> Result<Elem> {
        let a = self.read(base)?;
        if k.is_integer() {
            return self.pow(&a, small(k)?);
        }
        let twice = small(&(k.clone() * q(2))).map_err(|_| FORM)?;
        let r = self.root(&a, value.unwrap_or_else(|| call("sqrt", base.clone())))?;
        self.pow(&r, twice)
    }
    /// (sine, cosine) or (sinh, cosh) of the chart argument
    fn basic(&mut self) -> Result<(Elem, Elem)> {
        let t = F::t(1);
        let t2 = t.pow(2)?;
        let base = match self.chart {
            Cos | Sin | Tanh => int(1).sub(&t2)?,
            Cosh => t2.sub(&int(1))?,
            _ => t2.add(&int(1))?,
        };
        if self.gens.is_empty() && self.chart != Exp {
            let (name, flip) = match self.chart {
                Cos => ("sin", false),
                Sin => ("cos", false),
                Tan => ("cos", true),
                Cosh => ("sinh", false),
                Sinh => ("cosh", false),
                _ => ("cosh", true),
            };
            let v = call(name, self.arg.clone());
            self.gens.push((base.clone(), if flip { over(num(1), v) } else { v }));
        }
        let g = Elem::from([(1, int(1))]);
        Ok(match self.chart {
            Cos | Cosh => (g, one(t)),
            Sin | Sinh => (one(t), g),
            Tan => (Elem::from([(1, t.div(&base)?)]), Elem::from([(1, int(1).div(&base)?)])),
            Tanh => (Elem::from([(1, t.div(&base)?)]), Elem::from([(1, int(1).div(&base)?)])),
            _ => {
                let r = int(1).div(&t)?;
                (one(t.sub(&r)?.div(&int(2))?), one(t.add(&r)?.div(&int(2))?))
            }
        })
    }
    fn function(&mut self, name: &str, arg: &Expr) -> Result<Elem> {
        let circular = matches!(self.chart, Cos | Sin | Tan);
        let hyper = matches!(self.chart, Cosh | Sinh | Tanh | Exp);
        let trig = matches!(name, "sin" | "cos" | "tan" | "cot" | "sec" | "csc");
        let hyp = matches!(name, "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch");
        if !(circular && trig || hyper && hyp) {
            return Err(FORM.into());
        }
        let (a, b) = linear_form(arg, self.var).ok_or(FORM)?;
        let k = ratio(a, &self.line.0)?;
        if b != self.line.1.clone() * k.clone() {
            return Err(FORM.into());
        }
        let n = small(&k).map_err(|_| FORM)?;
        let (s1, c1) = self.basic()?;
        let (mut s, mut c) = (Elem::new(), one(int(1)));
        for _ in 0..n.unsigned_abs() {
            (s, c) = (
                self.add(&self.mul(&s, &c1)?, &self.mul(&c, &s1)?, 1)?,
                self.add(&self.mul(&c, &c1)?, &self.mul(&s, &s1)?, if trig { -1 } else { 1 })?,
            );
        }
        if n < 0 {
            s = self.add(&Elem::new(), &s, -1)?;
        }
        match name {
            "sin" | "sinh" => Ok(s),
            "cos" | "cosh" => Ok(c),
            "tan" | "tanh" => self.mul(&s, &self.inv(&c)?),
            "cot" | "coth" => self.mul(&c, &self.inv(&s)?),
            "sec" | "sech" => self.inv(&c),
            _ => self.inv(&s),
        }
    }
    fn exponential(&mut self, arg: &Expr) -> Result<Elem> {
        if self.chart == Plain {
            // exp(k·artanh v) = ((1+v)/(1−v))^(k/2) and the like
            let (k, inner) = match arg {
                Expr::Call(..) => (q(1), arg),
                Expr::Mul(a, b) if matches!(&**b, Expr::Call(..)) => (literal_ratio(a)?, &**b),
                Expr::Div(b, a) if matches!(&**b, Expr::Call(..)) => (ratio(q(1), &literal_ratio(a)?)?, &**b),
                Expr::Neg(a) => {
                    let x = self.exponential(a)?;
                    return self.inv(&x);
                }
                _ => return Err(FORM.into()),
            };
            let Expr::Call(name, v) = inner else { return Err(FORM.into()) };
            let v = v.as_ref().clone();
            let square = |s: Expr| call("sqrt", s);
            return match name.as_str() {
                "atanh" | "artanh" | "arctanh" => {
                    self.power(&over(plus(num(1), v.clone()), minus(num(1), v)), &ratio(k, &q(2))?, None)
                }
                "acoth" | "arcoth" | "arccoth" => {
                    self.power(&over(plus(v.clone(), num(1)), minus(v, num(1))), &ratio(k, &q(2))?, None)
                }
                "asinh" | "arsinh" | "arcsinh" => {
                    self.power(&plus(v.clone(), square(plus(power(v, num(2)), num(1)))), &k, None)
                }
                "acosh" | "arcosh" | "arccosh" => {
                    let r = times(square(minus(v.clone(), num(1))), square(plus(v.clone(), num(1))));
                    self.power(&plus(v, r), &k, None)
                }
                _ => Err(FORM.into()),
            };
        }
        if self.chart != Exp {
            return Err(FORM.into());
        }
        let (a, b) = linear_form(arg, self.var).ok_or(FORM)?;
        let k = ratio(a, &self.line.0)?;
        if b != self.line.1.clone() * k.clone() {
            return Err(FORM.into());
        }
        Ok(one(F::t(1).pow(small(&k).map_err(|_| FORM)?)?))
    }
    /// A product whose half-integer powers are combined under one root.
    fn merged(&mut self, e: &Expr) -> Result<Elem> {
        fn walk(e: &Expr, sign: i32, whole: &mut Vec<(Expr, i32)>, half: &mut Vec<(Expr, i32)>) -> Result<()> {
            use Expr::*;
            match e {
                Mul(a, b) | Div(a, b) => {
                    walk(a, sign, whole, half)?;
                    walk(b, if matches!(e, Div(..)) { -sign } else { sign }, whole, half)
                }
                Pow(a, b) if !matches!(&**a, Var(s) if s == "e") => {
                    let k = literal_ratio(b)?;
                    if k.is_integer() {
                        whole.push((a.as_ref().clone(), sign * small(&k)?));
                    } else {
                        half.push((a.as_ref().clone(), sign * small(&(k * q(2))).map_err(|_| FORM)?));
                    }
                    Ok(())
                }
                Call(f, a) if f == "sqrt" => {
                    half.push((a.as_ref().clone(), sign));
                    Ok(())
                }
                _ => {
                    whole.push((e.clone(), sign));
                    Ok(())
                }
            }
        }
        let (mut whole, mut half) = (vec![], vec![]);
        walk(e, 1, &mut whole, &mut half)?;
        if half.len() < 2 {
            return Err(FORM.into());
        }
        let (mut out, mut under, mut value) = (one(int(1)), one(int(1)), num(1));
        for (a, k) in whole {
            let a = self.read(&a)?;
            out = self.mul(&out, &self.pow(&a, k)?)?;
        }
        for (b, k) in half {
            let a = self.read(&b)?;
            out = self.mul(&out, &self.pow(&a, k.div_euclid(2))?)?;
            if k.rem_euclid(2) == 1 {
                under = self.mul(&under, &a)?;
                value = times(value, call("sqrt", b));
            }
        }
        let root = self.root(&under, value)?;
        self.mul(&out, &root)
    }
    fn read(&mut self, e: &Expr) -> Result<Elem> {
        use Expr::*;
        match e {
            Num(_) | ExactInt(_) => Ok(one(literal(e)?)),
            Var(v) if v == self.var && self.chart == Plain => Ok(one(F::t(1))),
            Neg(a) => {
                let a = self.read(a)?;
                self.add(&Elem::new(), &a, -1)
            }
            Add(a, b) | Sub(a, b) => {
                let (x, y) = (self.read(a)?, self.read(b)?);
                self.add(&x, &y, if matches!(e, Add(..)) { 1 } else { -1 })
            }
            Mul(a, b) | Div(a, b) => {
                let gens = self.gens.len();
                match self.read(a).and_then(|x| Ok((x, self.read(b)?))) {
                    Ok((x, y)) => {
                        let y = if matches!(e, Div(..)) { self.inv(&y)? } else { y };
                        self.mul(&x, &y)
                    }
                    Err(_) => {
                        self.gens.truncate(gens.max(usize::from(self.gens.len() > gens && gens == 0 && self.chart != Exp && self.chart != Plain)));
                        self.merged(e)
                    }
                }
            }
            Pow(a, b) if matches!(&**a, Var(s) if s == "e") => self.exponential(b),
            Pow(a, b) => self.power(a, &literal_ratio(b)?, None),
            Call(f, a) if f == "sqrt" => self.power(a, &ratio(q(1), &q(2))?, Some(e.clone())),
            Call(f, a) if f == "exp" => self.exponential(a),
            Call(f, a) => self.function(f, a),
            _ => Err(FORM.into()),
        }
    }
}

fn ratio(a: Q, b: &Q) -> Result<Q> {
    Ok((a / b.clone()).ok_or("Sıfır payda")?)
}

fn literal_ratio(e: &Expr) -> Result<Q> {
    match linear_form(e, "") {
        Some((_, b)) => Ok(b),
        None => Err(FORM.into()),
    }
}

/// One differential `R dt / y`, `y² = P`, with expressions for `t` and `y`.
struct Curve<'a> {
    t: &'a Tower,
    p: P,
    y: Expr,
    /// which interval between branch points, and whether `y` may be negative there
    interval: usize,
    signed: bool,
}

/// Remove factors one at a time: every proper fraction with small factors is elementary.
fn rational(t: &Tower, f: F) -> Result<Expr> {
    if let Ok(e) = t.integrate(1, f.clone()) {
        return Ok(e);
    }
    let (n, d) = f.parts(1);
    let (whole, mut rest) = n.qr(&d)?;
    let mut out = t.integrate(1, F::poly(1, whole))?;
    let mut parts = vec![];
    for (w, m) in linear::divisors(std::slice::from_ref(&d))? {
        let k = small(m[0].as_q().ok_or(LIMIT)?)?;
        for g in factor(&w)? {
            let mut block = P::one();
            for _ in 0..k {
                block = block.mul(&g)?;
            }
            parts.push(block);
        }
    }
    let mut den = d.monic()?;
    rest = rest.scale(&int(1).div(&d.lc())?)?;
    for b in parts {
        let other = den.exact(&b)?;
        let top = rest.mul(&other.inv_mod(&b)?)?.rem(&b)?;
        rest = rest.sub(&top.mul(&other)?)?.exact(&b)?;
        out = plus(out, t.integrate(1, F::frac(1, top, b)?)?);
        den = other;
    }
    Ok(out)
}

fn even_part(f: &F, sign: i64) -> Result<F> {
    f.add(&mirrored(f)?.mul(&int(sign))?)?.div(&int(2))
}

fn mirrored(f: &F) -> Result<F> {
    let (n, d) = f.parts(1);
    let flip = |p: P| P::new(p.0.into_iter().enumerate().map(|(i, c)| if i % 2 == 1 { c.neg() } else { c }).collect());
    F::frac(1, flip(n), flip(d))
}

/// `f(t)` as a function of `t²`.
fn halve(f: &F) -> Result<F> {
    let (n, d) = f.parts(1);
    let take = |p: P| P::new(p.0.into_iter().step_by(2).collect());
    // both odd: multiply through by t
    let (n, d) = if d.0.iter().step_by(2).all(F::is_zero) { (n.shift(1)?, d.shift(1)?) } else { (n, d) };
    F::frac(1, take(n), take(d))
}

impl Curve<'_> {
    fn x(&self) -> Expr {
        self.t.step(1).symbol.clone()
    }

    fn integrate(&self, r: F) -> Result<Expr> {
        if r.is_zero() {
            return Ok(num(0));
        }
        match self.p.deg() {
            0 => return Ok(over(rational(self.t, r)?, self.y.clone())),
            1 => return self.straight(r),
            _ => {}
        }
        if self.p.deg() > 2 && self.p.0.iter().skip(1).step_by(2).all(F::is_zero) {
            return self.folded(&r);
        }
        if let Some(done) = self.compressed(&r)? {
            return Ok(done);
        }
        let (exact, whole, poles) = self.reduce(r)?;
        let b = times(self.t.real(&exact)?, self.y.clone());
        let rest = match self.p.deg() {
            2 => self.conic(&whole, &poles)?,
            3 | 4 if !whole.zero() || !poles.is_zero() => self.elliptic(&whole, &poles)?,
            _ if whole.zero() && poles.is_zero() => num(0),
            _ => return Err("Hipereliptik integral".into()),
        };
        Ok(plus(b, rest))
    }

    /// `y² = at + b`: rational in `y`.
    fn straight(&self, r: F) -> Result<Expr> {
        let (a, b) = (self.p.at(1), self.p.at(0));
        let t = F::t(1).pow(2)?.sub(&b)?.div(&a)?;
        let (n, d) = r.parts(1);
        let g = n.eval(&t)?.div(&d.eval(&t)?)?.mul(&int(2).div(&a)?)?;
        let mut sub = Tower::new(&self.t.var);
        sub.steps[0].symbol = self.y.clone();
        rational(&sub, g)
    }

    /// `P` even: `u = t²` halves the degree, once with `y` and once with `t·y`.
    fn folded(&self, r: &F) -> Result<Expr> {
        let p = P::new(self.p.0.iter().step_by(2).cloned().collect());
        let mut t = Tower::new(&self.t.var);
        t.steps[0].symbol = power(self.x(), num(2));
        let half = int(1).div(&int(2))?;
        let odd = halve(&even_part(r, -1)?.div(&F::t(1))?)?.mul(&half)?;
        let even = halve(&even_part(r, 1)?)?.mul(&half)?;
        let same = Curve { t: &t, p: p.clone(), y: self.y.clone(), ..*self }.integrate(odd)?;
        let (s, lifted) = split_square(&F::poly(1, p.shift(1)?))?;
        let y = over(times(self.x(), self.y.clone()), t.real(&s)?);
        let other = Curve { t: &t, p: lifted, y, ..*self }.integrate(even.div(&s)?)?;
        Ok(plus(same, other))
    }

    /// `t^{k−1}·R(tᵏ) dt/√P(tᵏ)` for an odd `k`.
    fn compressed(&self, r: &F) -> Result<Option<Expr>> {
        let step = |p: &P, k: usize| p.0.iter().enumerate().all(|(i, c)| i % k == 0 || c.is_zero());
        let (n, d) = r.mul(&F::t(1))?.parts(1);
        let Some(k) = [3usize, 5, 7].into_iter().find(|&k| step(&self.p, k) && step(&n, k) && step(&d, k)) else {
            return Ok(None);
        };
        let take = |p: &P| P::new(p.0.iter().step_by(k).cloned().collect());
        let mut t = Tower::new(&self.t.var);
        t.steps[0].symbol = power(self.x(), num(k as i64));
        let r = F::frac(1, take(&n), take(&d))?.div(&F::t(1).mul(&int(k as i64))?)?;
        Curve { t: &t, p: take(&self.p), y: self.y.clone(), ..*self }.integrate(r).map(Some)
    }

    /// Hermite reduction: `B·y`, a polynomial of degree ≤ deg P − 2 and simple poles.
    fn reduce(&self, mut r: F) -> Result<(F, P, F)> {
        let p = &self.p;
        let poly = F::poly(1, p.clone());
        let dp = p.partial()?;
        let half = int(1).div(&int(2))?;
        let mut exact = int(0);
        'outer: loop {
            let (a, b) = r.parts(1);
            for (w, m) in linear::divisors(&[b.clone(), p.clone()])? {
                let k = small(m[0].as_q().ok_or(LIMIT)?)?;
                let branch = !m[1].is_zero();
                if k == 0 || k == 1 && !branch {
                    continue;
                }
                let z = F::poly(1, w.clone());
                let rest = b.exact(&z.pow(k)?.parts(1).0)?;
                let lead = if branch {
                    p.exact(&w)?.mul(&w.partial()?)?.scale(&int(1 - 2 * k as i64).mul(&half)?)?
                } else {
                    p.mul(&w.partial()?)?.scale(&int(1 - k as i64))?
                };
                let u = a.mul(&rest.mul(&lead)?.inv_mod(&w)?)?.rem(&w)?;
                let v = F::poly(1, u).div(&z.pow(if branch { k } else { k - 1 })?)?;
                r = r.sub(&poly.mul(&self.t.d(&v)?)?.add(&F::poly(1, dp.clone()).mul(&half)?.mul(&v)?)?)?;
                exact = exact.add(&v)?;
                continue 'outer;
            }
            break;
        }
        let (n, d) = r.parts(1);
        let (mut a, rest) = n.qr(&d)?;
        while !a.zero() && a.deg() >= p.deg() - 1 {
            let k = a.deg() + 1 - p.deg();
            let c = a.lc().mul(&int(2))?.div(&p.lc().mul(&int((2 * k + p.deg()) as i64))?)?;
            let u = P::from(c).shift(k as usize)?;
            a = a.sub(&p.mul(&u.partial()?)?.add(&dp.mul(&u)?.scale(&half)?)?)?;
            exact = exact.add(&F::poly(1, u))?;
        }
        Ok((exact, a, F::frac(1, rest, d)?))
    }

    fn conic(&self, whole: &P, poles: &F) -> Result<Expr> {
        let (a, b) = (Real::of(&self.p.at(2))?, Real::of(&self.p.at(1))?);
        let (x, y) = (self.x(), self.y.clone());
        let mut out = num(0);
        if !whole.zero() {
            let s = a.abs().sqrt();
            let slope = plus(times(a.add(&a).e, x.clone()), b.e.clone());
            let root = times(times(num(2), s.e.clone()), y.clone());
            // a sum of squares: ln|…| would cancel for large negative arguments
            let gap = Real::int(4).mul(&a).mul(&Real::of(&self.p.at(0))?).sub(&b.mul(&b));
            let v = if a.v > 0. && gap.v > 0. {
                self.oriented(call("asinh", over(slope, gap.sqrt().e)))
            } else if a.v > 0. {
                log_abs(plus(slope, root))
            } else {
                neg(call("arctan", over(slope, root)))
            };
            out = times(self.t.real(&whole.at(0))?, over(v, s.e));
        }
        if poles.is_zero() {
            return Ok(out);
        }
        let (n, d) = poles.parts(1);
        let (real, pairs) = roots(&d)?;
        let (dd, dp) = (d.partial()?, self.p.partial()?);
        for s in real {
            let c = at(&n, &s)?.div(&at(&dd, &s)?)?;
            let v = at(&self.p, &s)?;
            let shift = minus(x.clone(), s.e.clone());
            let r = v.abs().sqrt();
            let line = plus(v.add(&v).e, times(at(&dp, &s)?.e, shift.clone()));
            let root = times(times(num(2), r.e.clone()), y.clone());
            let part = if v.v > 0. { neg(log_abs(over(plus(line, root), shift))) } else { call("arctan", over(line, root)) };
            out = plus(out, times(c.div(&r)?.e, part));
        }
        for (u, w) in pairs {
            // twice the real part of −c/√v · Log((2v + P'(s)(t−s) + 2√v·y)/(t−s)), s = u + iw
            let s = (u, w);
            let c = divide(&at_pair(&n, &s)?, &at_pair(&dd, &s)?)?;
            let v = at_pair(&self.p, &s)?;
            let size = v.0.mul(&v.0).add(&v.1.mul(&v.1)).sqrt();
            let two = Real::int(2);
            let re = size.add(&v.0).div(&two)?.sqrt();
            let im = size.sub(&v.0).div(&two)?.sqrt();
            let r = (re, if v.1.v < 0. { im.neg() } else { im });
            let g = at_pair(&dp, &s)?;
            // P'(s)(t−s) + 2v = g·t + (2v − g·s)
            let gs = product(&g, &s);
            let line = |g: &Real, v: &Real, gs: &Real, r: &Real| {
                plus(plus(times(g.e.clone(), x.clone()), v.add(v).sub(gs).e), times(r.add(r).e, y.clone()))
            };
            let (top, side) = (line(&g.0, &v.0, &gs.0, &r.0), line(&g.1, &v.1, &gs.1, &r.1));
            let shift = minus(x.clone(), s.0.e.clone());
            let sq = |e: &Expr| power(e.clone(), num(2));
            let norm = plus(sq(&top), sq(&side));
            let ratio = over(norm.clone(), plus(sq(&shift), sq(&s.1.e)));
            // half-angle form: no jump where the real part changes sign
            let half = call("arctan", over(side, plus(call("sqrt", norm), top)));
            let angle = minus(times(num(2), half), call("arctan", over(shift, s.1.e.clone())));
            let k = divide(&c, &r)?;
            out = plus(out, plus(neg(times(k.0.e.clone(), call("ln", ratio))), times(k.1.add(&k.1).e, angle)));
        }
        Ok(out)
    }

    fn elliptic(&self, whole: &P, poles: &F) -> Result<Expr> {
        let (real, pairs) = roots(&self.p)?;
        let (n, d) = poles.parts(1);
        let (points, bad) = roots(&d)?;
        if !bad.is_empty() {
            return Err("Üçüncü tür eliptik integralin kutbu karmaşık".into());
        }
        let dd = d.partial()?;
        let points = points
            .into_iter()
            .map(|s| Ok((at(&n, &s)?.div(&at(&dd, &s)?)?, s)))
            .collect::<Result<Vec<_>>>()?;
        let lead = Real::of(&self.p.lc())?;
        let a = [0, 1, 2].map(|i| Real::of(&whole.at(i)));
        let [a0, a1, a2] = [a[0].as_ref(), a[1].as_ref(), a[2].as_ref()].map(|r| r.cloned().unwrap_or_else(|_| Real::int(0)));
        if !pairs.is_empty() {
            return self.one_real(&real, &pairs, &lead, (&a0, &a1), &points);
        }
        // projective ring of branch points; None is infinity
        let mut ring: Vec<Option<Real>> = real.into_iter().map(Some).collect();
        if ring.len() == 3 {
            ring.push(None);
        }
        // the sign of P alternates; after the largest root it is the sign of the leading term
        let positive: Vec<usize> = (0..4)
            .filter(|&i| {
                let above = if ring[3].is_none() { 2 - i as i64 } else { 3 - i as i64 };
                (lead.v > 0.) == (above.rem_euclid(2) == 0)
            })
            .collect();
        let start = *positive.get(self.interval).ok_or("Gerçel aralık bulunamadı")?;
        let up: Vec<_> = (0..4).map(|k| ring[(start + k) % 4].clone()).collect();
        let down: Vec<_> = (0..4).map(|k| ring[(start + 5 - k) % 4].clone()).collect();
        let score = |o: &[Option<Real>]| match (&o[0], &o[3]) {
            (None, _) => 3,
            (_, None) => 0,
            (Some(e), _) if e.v == 1. => 1,
            _ => 2,
        };
        let o = if score(&down) < score(&up) { down } else { up };
        let [Some(e0), e1, e2, e3] = &o[..] else { return Err(LIMIT.into()) };
        let x = self.x();
        let gap = |a: &Option<Real>, b: &Option<Real>| match (a, b) {
            (Some(a), Some(b)) => a.sub(b),
            _ => Real::int(1),
        };
        let first = Some(e0.clone());
        // z = κ (t−e0)/(t−e3), mapping e0, e1, e2, e3 to 0, 1, 1/m, ∞
        let kappa = gap(e1, e3).div(&gap(e1, &first))?;
        let value = |s: &Option<Real>| -> Result<Real> {
            Ok(match (s, e3) {
                (Some(s), Some(e3)) => kappa.mul(&s.sub(e0)).div(&s.sub(e3))?,
                (Some(s), None) => kappa.mul(&s.sub(e0)),
                (None, _) => kappa.clone(),
            })
        };
        let m = Real::int(1).div(&value(e2)?)?;
        if !(m.v > 0. && m.v < 1.) {
            return Err(LIMIT.into());
        }
        let from = minus(x.clone(), e0.e.clone());
        let to = e3.as_ref().map(|e| minus(x.clone(), e.e.clone()));
        let z = match &to {
            Some(d) => over(times(kappa.e.clone(), from), d.clone()),
            None => times(kappa.e.clone(), from),
        };
        // dz/dt = κ(e0−e3)/(t−e3)²
        let rate = kappa.mul(&gap(&first, e3));
        let scale = Real::int(2).div(&lead.abs().mul(&gap(&first, e2).abs()).mul(&gap(e1, e3).abs()).sqrt())?;
        let front = if rate.v < 0. { scale.neg() } else { scale.clone() };
        let phi = call("arcsin", call("sqrt", z.clone()));
        let one = Real::int(1);
        // coefficients of F, E and the third kind; `algebraic` multiplies y
        let (mut cf, mut ce) = (a0.clone(), Real::int(0));
        let mut third: Vec<(Real, Real)> = vec![];
        let mut algebraic = num(0);
        let bend = scale.mul(&scale).mul(&rate).div(&Real::int(2))?;
        match e3 {
            None => {
                let c = a1.mul(&gap(e1, &first)).div(&m)?;
                cf = cf.add(&a1.mul(e0)).add(&c);
                ce = ce.sub(&c);
            }
            Some(e3) => {
                let n = one.div(&kappa)?;
                let h = e0.sub(e3);
                cf = cf.add(&a1.mul(e3)).add(&a2.mul(e3).mul(e3));
                let mut c1 = a1.mul(&h).add(&a2.mul(e3).mul(&h).mul(&Real::int(2)));
                let c2 = a2.mul(&h).mul(&h);
                let square = power(to.clone().unwrap_or(num(1)), num(2));
                let low = minus(num(1), times(n.e.clone(), z.clone()));
                if e1.is_none() {
                    // n = 1: Π(1; φ | m) = F + (Δ tan φ − E)/(1 − m)
                    let c = c1.div(&one.sub(&m))?;
                    cf = cf.add(&c1);
                    ce = ce.sub(&c);
                    algebraic = times(c.mul(&bend).e, over(num(1), times(square, low)));
                } else {
                    if !c2.zero() {
                        let k = c2.div(&n.sub(&one).mul(&m.sub(&n)).mul(&Real::int(2)))?;
                        let two = Real::int(2);
                        cf = cf.add(&k.mul(&m.sub(&n)));
                        ce = ce.add(&k.mul(&n));
                        c1 = c1.add(&k.mul(&two.mul(&n).mul(&m).add(&two.mul(&n)).sub(&n.mul(&n)).sub(&Real::int(3).mul(&m))));
                        algebraic = neg(times(k.mul(&n).mul(&n).mul(&bend).e, over(num(1), times(square, low))));
                    }
                    third.push((c1, n));
                }
            }
        }
        for (c, s) in points {
            let c = c.div(&e0.sub(&s))?;
            let n = match (e1, e3) {
                (_, Some(e3)) => {
                    let share = e0.sub(&s).div(&e3.sub(&s))?;
                    cf = cf.add(&c.mul(&share));
                    let n = one.div(&kappa.mul(&share))?;
                    third.push((c.mul(&one.sub(&share)), n));
                    continue;
                }
                (Some(e1), None) => e1.sub(e0).div(&s.sub(e0))?,
                _ => return Err(LIMIT.into()),
            };
            third.push((c, n));
        }
        let mut body = num(0);
        let mut put = |c: &Real, f: Expr| {
            if !c.zero() {
                let c = front.mul(c);
                body = plus(std::mem::replace(&mut body, num(0)), times(c.e, f));
            }
        };
        put(&cf, Expr::CallMulti("EllipticF".into(), vec![phi.clone(), m.e.clone()]));
        put(&ce, Expr::CallMulti("EllipticE".into(), vec![phi.clone(), m.e.clone()]));
        for (c, n) in third {
            put(&c, Expr::CallMulti("EllipticPi".into(), vec![n.e, phi.clone(), m.e.clone()]));
        }
        Ok(plus(times(algebraic, self.y.clone()), self.oriented(body)))
    }

    fn oriented(&self, body: Expr) -> Expr {
        if self.signed && body != num(0) {
            times(over(self.y.clone(), Expr::Abs(Box::new(self.y.clone()))), body)
        } else {
            body
        }
    }

    /// Cubic with one real root `a` and the pair `b ± ih` (Byrd & Friedman 239/240).
    fn one_real(&self, real: &[Real], pairs: &[(Real, Real)], lead: &Real, whole: (&Real, &Real), points: &[(Real, Real)]) -> Result<Expr> {
        let ([a], [(b, h)]) = (real, pairs) else { return Err("Eliptik eğrinin dal noktaları karmaşık".into()) };
        if !points.is_empty() || self.interval > 0 {
            return Err("Üçüncü tür eliptik integral desteklenmiyor".into());
        }
        let up = lead.v > 0.;
        let turn = |r: Real| if up { r } else { r.neg() };
        let u = turn(b.sub(a));
        let big = u.mul(&u).add(&h.mul(h)).sqrt();
        let m = big.add(&u).div(&big.add(&big))?;
        let line = minus(self.x(), a.e.clone());
        let s = if up { line } else { neg(line) };
        let phi = call("arccos", over(minus(big.e.clone(), s.clone()), plus(big.e.clone(), s.clone())));
        let front = turn(Real::int(1).div(&lead.abs().mul(&big).sqrt())?);
        // t = a ± A(1−cn)/(1+cn) and ∫(1−cn)/(1+cn) = F − 2E + 2 sn·dn/(1+cn)
        let c = turn(whole.1.mul(&big));
        let cf = whole.0.add(&whole.1.mul(a)).add(&c);
        let ce = c.mul(&Real::int(-2));
        let mut body = num(0);
        if !cf.zero() {
            body = times(front.mul(&cf).e, Expr::CallMulti("EllipticF".into(), vec![phi.clone(), m.e.clone()]));
        }
        if !ce.zero() {
            body = plus(body, times(front.mul(&ce).e, Expr::CallMulti("EllipticE".into(), vec![phi, m.e.clone()])));
        }
        // 2 sn·dn/(1+cn) = 2y/(√(|c|A)·(A+s))
        let k = c.mul(&front).mul(&Real::int(2)).div(&lead.abs().mul(&big).sqrt())?;
        let algebraic = if k.zero() { num(0) } else { times(k.e, over(self.y.clone(), plus(big.e.clone(), s))) };
        Ok(plus(algebraic, self.oriented(body)))
    }
}

fn product(a: &Pair, b: &Pair) -> Pair {
    (a.0.mul(&b.0).sub(&a.1.mul(&b.1)), a.0.mul(&b.1).add(&a.1.mul(&b.0)))
}
fn divide(a: &Pair, b: &Pair) -> Result<Pair> {
    let n = b.0.mul(&b.0).add(&b.1.mul(&b.1));
    let c = product(a, &(b.0.clone(), b.1.neg()));
    Ok((c.0.div(&n)?, c.1.div(&n)?))
}
fn at_pair(p: &P, x: &Pair) -> Result<Pair> {
    p.0.iter().rev().try_fold((Real::int(0), Real::int(0)), |s, c| {
        let m = product(&s, x);
        Ok((m.0.add(&Real::of(c)?), m.1))
    })
}

fn arguments<'a>(e: &'a Expr, var: &str, out: &mut Vec<(&'a str, &'a Expr)>) {
    use Expr::*;
    match e {
        Call(f, a) => {
            if parameters::names(a, "").iter().any(|s| s == var) {
                out.push((f, a));
            }
            arguments(a, var, out);
        }
        Pow(a, b) if matches!(&**a, Var(s) if s == "e") => {
            out.push(("exp", b));
            arguments(b, var, out);
        }
        Neg(a) | Abs(a) => arguments(a, var, out),
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
            arguments(a, var, out);
            arguments(b, var, out);
        }
        _ => {}
    }
}

fn contains(e: &Expr, f: &Expr) -> bool {
    use Expr::*;
    e == f
        || match e {
            Neg(a) | Abs(a) | Call(_, a) => contains(a, f),
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => contains(a, f) || contains(b, f),
            _ => false,
        }
}

/// The differentials `Σ R dt / y` of one element, one curve per product of roots.
struct Forms<'a> {
    r: Reader<'a>,
    t: Tower,
    interval: usize,
    signed: bool,
}

impl Forms<'_> {
    fn curve(&self, mask: u32, c: &F) -> Result<(Curve<'_>, F, F)> {
        let y = (0..self.r.gens.len()).filter(|k| mask >> k & 1 == 1).fold(num(1), |y, k| times(y, self.r.gens[k].1.clone()));
        let (s, p) = split_square(&self.r.base(mask)?)?;
        let y = over(y, self.t.real(&s)?);
        let weight = c.mul(&s)?.mul(&F::poly(1, p.clone()))?;
        Ok((Curve { t: &self.t, p, y, interval: self.interval, signed: self.signed }, weight, s))
    }

    fn integrate(&self, e: &Elem) -> Result<Expr> {
        let mut out = num(0);
        for (mask, c) in e {
            let part = if *mask == 0 {
                rational(&self.t, c.clone())?
            } else {
                let (curve, weight, _) = self.curve(*mask, c)?;
                curve.integrate(weight)?
            };
            out = plus(out, part);
        }
        Ok(out)
    }

    /// `e dt = dB + rest`, where `rest` is zero exactly when `e` has an algebraic primitive.
    fn split(&self, e: &Elem) -> Result<(Elem, Elem)> {
        let (mut exact, mut rest) = (Elem::new(), Elem::new());
        for (mask, c) in e {
            let (curve, weight, s) = self.curve(*mask, c)?;
            let (b, whole, poles) = curve.reduce(weight)?;
            self.r.put(&mut exact, *mask, b.div(&s)?)?;
            let left = F::poly(1, whole).add(&poles)?;
            // back from R dt/y to a multiple of the root itself
            self.r.put(&mut rest, *mask, left.div(&s)?.div(&F::poly(1, curve.p.clone()))?)?;
        }
        Ok((exact, rest))
    }

    fn show(&self, e: &Elem) -> Result<Expr> {
        let mut out = num(0);
        for (mask, c) in e {
            let y = (0..self.r.gens.len()).filter(|k| mask >> k & 1 == 1).fold(num(1), |y, k| times(y, self.r.gens[k].1.clone()));
            out = plus(out, times(self.t.real(c)?, y));
        }
        Ok(out)
    }

    /// Integration by parts, highest degree first: with `A = B' + λf'`,
    /// `∫f^k A = f^k B + λf^{k+1}/(k+1) − k∫f^{k−1} f' B`.
    fn descend(&self, mut poly: Poly, funcs: &[Expr], slopes: &[Elem]) -> Result<Expr> {
        let mut out = num(0);
        let rests = slopes.iter().map(|s| Ok(self.split(s)?.1)).collect::<Result<Vec<_>>>()?;
        while let Some(m) = poly.keys().max_by_key(|m| m.iter().map(|k| *k as u32).sum::<u32>()).cloned() {
            let a = poly.remove(&m).unwrap_or_default();
            if m.iter().all(|k| *k == 0) {
                out = plus(out, self.integrate(&a)?);
                continue;
            }
            let monomial = funcs.iter().zip(&m).fold(num(1), |s, (f, k)| times(s, power(f.clone(), num(*k as i64))));
            let (b, rest) = self.split(&a)?;
            if !rest.is_empty() {
                // only a multiple of the derivative of the function itself can be absorbed
                let only: Vec<usize> = (0..m.len()).filter(|&j| m[j] > 0).collect();
                let [j] = only[..] else { return Err("Temel olmayan ara integral".into()) };
                let Some(ratio) = self.multiple(&rest, &rests[j])? else {
                    if m[j] > 1 {
                        return Err("Temel olmayan ara integral".into());
                    }
                    out = plus(out, plus(times(self.show(&b)?, monomial), self.dilogarithms(&rest, &funcs[j], &slopes[j])?));
                    self.lower(&mut poly, &m, &b, slopes)?;
                    continue;
                };
                let k = m[j] as i64 + 1;
                let share = self.r.mul(&ratio, &one(int(1).div(&int(k))?))?;
                out = plus(out, times(self.show(&share)?, power(funcs[j].clone(), num(k))));
                // λf' = A − B' − (algebraic part of λf'): shift B accordingly
                let (own, _) = self.split(&slopes[j])?;
                let b = self.r.add(&b, &self.r.mul(&own, &ratio)?, -1)?;
                out = plus(out, times(self.show(&b)?, monomial));
                self.lower(&mut poly, &m, &b, slopes)?;
                continue;
            }
            out = plus(out, times(self.show(&b)?, monomial));
            self.lower(&mut poly, &m, &b, slopes)?;
        }
        Ok(out)
    }

    /// `∫ f·Σρ/(t−s)` for a function with `f' = Σc/(t−r)`, all poles real:
    /// `f·ln|t−s| − Σ c∫ln|t−s|/(t−r)`, the last integral being a dilogarithm.
    fn dilogarithms(&self, rest: &Elem, f: &Expr, slope: &Elem) -> Result<Expr> {
        const NONE: &str = "Dilogaritma için gerçel basit kutuplar gerekli";
        let fractions = |e: &Elem| -> Result<Vec<(Real, Real)>> {
            let (Some(c), 1) = (e.get(&0), e.len()) else { return Err(NONE.into()) };
            let (n, d) = c.parts(1);
            let (real, pairs) = roots(&d)?;
            if !pairs.is_empty() || n.deg() >= d.deg() || d.gcd(&d.partial()?)?.deg() > 0 {
                return Err(NONE.into());
            }
            let dd = d.partial()?;
            real.into_iter().map(|s| Ok((at(&n, &s)?.div(&at(&dd, &s)?)?, s))).collect()
        };
        let x = self.t.step(1).symbol.clone();
        let own = fractions(slope)?;
        let mut out = num(0);
        for (rho, s) in fractions(rest)? {
            let log = log_abs(minus(x.clone(), s.e.clone()));
            let mut part = times(f.clone(), log.clone());
            for (c, r) in &own {
                let gap = s.sub(r);
                let inner = if gap.zero() {
                    over(power(log.clone(), num(2)), num(2))
                } else {
                    let w = over(minus(x.clone(), r.e.clone()), gap.e.clone());
                    let li = |a: Expr| Expr::CallMulti("polylog".into(), vec![num(2), a]);
                    // beyond 1 the real part, up to a constant
                    let far = minus(neg(over(power(call("ln", w.clone()), num(2)), num(2))), li(over(num(1), w.clone())));
                    let near = crate::Condition::Compare(Box::new(w.clone()), crate::CmpOp::Le, Box::new(num(1)));
                    let real_part = Expr::Piecewise(vec![(li(w), near), (far, crate::Condition::Always)]);
                    minus(times(call("ln", gap.abs().e), log_abs(minus(x.clone(), r.e.clone()))), real_part)
                };
                part = minus(part, times(c.e.clone(), inner));
            }
            out = plus(out, times(rho.e, part));
        }
        Ok(out)
    }

    /// Constant `c` (possibly with constant roots) such that `a = c·b`.
    fn multiple(&self, a: &Elem, b: &Elem) -> Result<Option<Elem>> {
        for (m, x) in a {
            for (n, y) in b {
                if self.r.base(m ^ n)?.level() > 0 {
                    continue;
                }
                let raw = self.r.mul(&Elem::from([(*m, x.clone())]), &self.r.inv(&Elem::from([(*n, y.clone())]))?)?;
                if raw.values().all(|c| c.level() == 0) && self.r.add(a, &self.r.mul(b, &raw)?, -1)?.is_empty() {
                    return Ok(Some(raw));
                }
            }
        }
        Ok(None)
    }

    fn lower(&self, poly: &mut Poly, m: &[u8], b: &Elem, slopes: &[Elem]) -> Result<()> {
        for (j, slope) in slopes.iter().enumerate().filter(|(j, _)| m[*j] > 0) {
            let mut next = m.to_vec();
            next[j] -= 1;
            let c = self.r.mul(&self.r.mul(b, slope)?, &one(int(-(m[j] as i64))))?;
            self.r.collect(poly, next, &c)?;
        }
        Ok(())
    }
}

fn attempt(e: &Expr, var: &str, chart: Chart, line: (Q, Q), interval: usize, signed: bool) -> Result<Expr> {
    let shift = rat(&line.1);
    let arg = plus(times(rat(&line.0), Expr::Var(var.into())), shift);
    let mut r = Reader { var, chart, line: line.clone(), arg: arg.clone(), gens: vec![] };
    let funcs = primitives(e, var, chart);
    let value = r.poly(e, &funcs)?;
    let slopes = funcs
        .iter()
        .map(|f| r.read(&crate::differentiate(f, var).map_err(|_| FORM)?))
        .collect::<Result<Vec<_>>>()?;
    let t = F::t(1);
    let t2 = t.pow(2)?;
    // dx = weight · g^k dt / slope
    let (symbol, mask, weight) = match chart {
        Plain => (Expr::Var(var.into()), 0, int(1)),
        Cos => (call("cos", arg), 1, int(-1).div(&int(1).sub(&t2)?)?),
        Sin => (call("sin", arg), 1, int(1).div(&int(1).sub(&t2)?)?),
        Tan => (call("tan", arg), 0, int(1).div(&int(1).add(&t2)?)?),
        Cosh => (call("cosh", arg), 1, int(1).div(&t2.sub(&int(1))?)?),
        Sinh => (call("sinh", arg), 1, int(1).div(&t2.add(&int(1))?)?),
        Tanh => (call("tanh", arg), 0, int(1).div(&int(1).sub(&t2)?)?),
        Exp => (call("exp", arg), 0, int(1).div(&t)?),
    };
    let slope = if chart == Plain { int(1) } else { F::real(line.0) };
    if mask > 0 {
        r.basic()?;
    }
    let step = Elem::from([(mask, weight.div(&slope)?)]);
    let slopes = slopes.iter().map(|s| r.mul(s, &step)).collect::<Result<Vec<_>>>()?;
    let value = value.into_iter().map(|(m, c)| Ok((m, r.mul(&c, &step)?))).collect::<Result<Poly>>()?;
    let mut tower = Tower::new(var);
    tower.steps[0].symbol = symbol;
    Forms { r, t: tower, interval, signed }.descend(value, &funcs, &slopes)
}

/// Functions with an algebraic derivative on this chart, outermost first.
fn primitives(e: &Expr, var: &str, chart: Chart) -> Vec<Expr> {
    fn walk(e: &Expr, var: &str, chart: Chart, out: &mut Vec<Expr>) {
        use Expr::*;
        let mut add = |e: &Expr| {
            if !out.contains(e) {
                out.push(e.clone());
            }
        };
        match e {
            Var(v) if v == var && chart != Plain => add(e),
            Call(f, a) if parameters::names(a, "").iter().any(|s| s == var) => match f.as_str() {
                "sqrt" => walk(a, var, chart, out),
                "sin" | "cos" | "tan" | "cot" | "sec" | "csc" | "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch" | "exp" => {}
                _ => add(e),
            },
            Pow(a, _) if matches!(&**a, Var(s) if s == "e") => {}
            Neg(a) => walk(a, var, chart, out),
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                walk(a, var, chart, out);
                walk(b, var, chart, out);
            }
            _ => {}
        }
    }
    let mut out = vec![];
    walk(e, var, chart, &mut out);
    out
}

/// Long products with square roots or high circular powers, where trying the general rules
/// first costs seconds.
pub(crate) fn heavy(e: &Expr) -> bool {
    fn scan(e: &Expr, size: &mut usize, hard: &mut bool) {
        use Expr::*;
        *size += 1;
        match e {
            Call(f, a) => {
                *hard |= f == "sqrt";
                scan(a, size, hard);
            }
            Pow(a, b) => {
                *hard |= match (&**a, literal_ratio(b)) {
                    (Call(..), Ok(k)) => !k.is_integer() || k.to_f64().abs() >= 4.,
                    (Add(..) | Sub(..), Ok(k)) => !k.is_integer() || k.to_f64().abs() >= 6.,
                    _ => false,
                };
                scan(a, size, hard);
                scan(b, size, hard);
            }
            Neg(a) => scan(a, size, hard),
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
                scan(a, size, hard);
                scan(b, size, hard);
            }
            _ => {}
        }
    }
    let (mut size, mut hard) = (0, false);
    scan(e, &mut size, &mut hard);
    hard && size >= 18
}

/// Verified primitive of a function with square roots over one of the charts above.
pub(crate) fn integrate(e: &Expr, var: &str) -> Option<Expr> {
    check_size(e, 1024).ok()?;
    let mut found = vec![];
    arguments(e, var, &mut found);
    let has = |names: &[&str]| found.iter().any(|(f, _)| names.contains(f));
    let circular = has(&["sin", "cos", "tan", "cot", "sec", "csc"]);
    let hyper = has(&["sinh", "cosh", "tanh", "coth", "sech", "csch"]);
    let mut line = (q(1), q(0));
    if circular || hyper || has(&["exp"]) {
        let lines: Vec<_> = found.iter().filter(|(f, _)| *f != "sqrt").filter_map(|(_, a)| linear_form(a, var)).collect();
        if let Some(l) = lines.into_iter().filter(|l| !l.0.is_zero()).min_by(|a, b| a.0.to_f64().abs().total_cmp(&b.0.to_f64().abs())) {
            line = l;
        } else if circular || hyper {
            return None;
        }
    }
    let charts: &[Chart] = match (circular, hyper, has(&["exp"])) {
        (true, false, false) => &[Cos, Sin, Tan],
        (false, true, false) => &[Cosh, Sinh, Tanh, Exp],
        (false, _, true) => &[Exp, Plain],
        (false, false, false) => &[Plain],
        _ => return None,
    };
    let mut best: Option<(usize, Expr)> = None;
    for &chart in charts {
        'options: for interval in 0..2 {
            for signed in [false, true] {
                field::reset();
                let out = attempt(e, var, chart, line.clone(), interval, signed);
                let Ok(out) = out else { break 'options };
                let shown = format!("{out:?}");
                let elliptic = shown.contains("Elliptic") || shown.contains("asinh");
                if check_size_multi(&out)
                    && let Some(doubtful) = confirmed(e, &out, var)
                {
                    if doubtful == 0 {
                        return Some(out);
                    }
                    if best.as_ref().is_none_or(|b| doubtful < b.0) {
                        best = Some((doubtful, out));
                    }
                    break 'options;
                }
                if !elliptic {
                    break 'options;
                }
            }
        }
    }
    best.map(|b| b.1)
}

/// The derivative of `out` reproduces `e` at every sample where both are real, and at three or
/// more. Derivatives of the answers are elementary, so doubtful samples are settled in
/// higher precision instead of being skipped.
///
/// Returns how many samples needed the higher precision: a formula like
/// `cosh⁴ u − cosh³ u·sinh u` is right but useless in ordinary arithmetic.
fn confirmed(e: &Expr, out: &Expr, var: &str) -> Option<usize> {
    let slope = crate::differentiate(out, var).ok()?;
    let mut doubtful = 0;
    let mut env = std::collections::HashMap::new();
    let mut good = 0;
    let dense = (0..240).map(|k| ((k as f64 * 0.618_033_988_749_895).fract() - 0.5) * if k % 2 == 0 { 3. } else { 14. });
    for (k, x) in SAMPLES.iter().copied().chain(dense).enumerate() {
        if k >= SAMPLES.len() && good >= 8 || doubtful >= 3 && good >= 6 {
            break;
        }
        env.insert(var.to_owned(), x);
        let value = |e: &Expr| crate::eval(e, &env).ok().filter(|v| v.is_finite());
        let (Some(want), Some(_)) = (value(e), value(out)) else { continue };
        let near = |v: f64, tol: f64| (v - want).abs() <= tol * want.abs().max(1e-300);
        if value(&slope).is_some_and(|v| near(v, 1e-8)) {
            good += 1;
            continue;
        }
        let Some(point) = Q::from_f64_exact(x) else { continue };
        let exact = |e: &Expr| crate::precision::sample(e, var, &point);
        match (exact(e), exact(&slope)) {
            (Some(a), Some(b)) if (a - b).abs() <= 1e-8 * a.abs().max(1e-300) => {
                good += 1;
                doubtful += 1;
            }
            (Some(_), Some(_)) => return None,
            _ => {}
        }
    }
    (good >= 3).then_some(doubtful)
}

fn check_size_multi(e: &Expr) -> bool {
    fn count(e: &Expr) -> usize {
        let mut n = 1;
        e.map_children(&mut |a| {
            n += count(a);
            a.clone()
        });
        n
    }
    count(e) < 12_000
}
