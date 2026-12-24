//! Normal form of rational expressions in several variables and kernels such as `sin u`, `e^u`.
//!
//! Cancelling a factor assumes that it is not zero, so this is used only by the modules whose
//! results are rational identities (curvature, moments), never by the general simplifier.
use std::collections::HashMap;

use crate::build::{call, div, mul, n, neg, pow};
use crate::cas::{Expr, eval, expr_to_latex, simplify};
use crate::poly::{Monomial, MultiPoly};
use crate::rational::{Rational, eval_exact_rational};

/// Irreducible factors that contain a variable, without multiplicities.
pub(crate) fn factors(p: &MultiPoly) -> Vec<MultiPoly> {
    fn split(e: &Expr, out: &mut Vec<Expr>) {
        match e {
            Expr::Mul(a, b) => {
                split(a, out);
                split(b, out);
            }
            Expr::Neg(a) | Expr::Pow(a, _) => split(a, out),
            Expr::Div(a, _) => split(a, out),
            other => out.push(other.clone()),
        }
    }
    let mut parts = Vec::new();
    match crate::algebra::factor_full(&p.to_expr()) {
        Some(e) => split(&e, &mut parts),
        None => parts.push(p.to_expr()),
    }
    parts.iter().filter_map(MultiPoly::from_expr).filter(|p| p.terms.keys().any(|m| !m.is_empty())).collect()
}

/// `a / b` when the division is exact.
fn divide(a: &MultiPoly, b: &MultiPoly) -> Option<MultiPoly> {
    let mut names: Vec<&String> = a.terms.keys().chain(b.terms.keys()).flat_map(|m| m.keys()).collect();
    names.sort();
    names.dedup();
    // Leading term in lexicographic order
    let lead = |p: &MultiPoly| -> Option<(Monomial, Rational)> {
        let key = |m: &Monomial| names.iter().map(|k| m.get(*k).copied().unwrap_or(0)).collect::<Vec<_>>();
        p.terms.iter().max_by_key(|(m, _)| key(m)).map(|(m, c)| (m.clone(), *c))
    };
    let (bm, bc) = lead(b)?;
    let (mut rest, mut out) = (a.clone(), MultiPoly::zero());
    for _ in 0..4000 {
        let Some((m, c)) = lead(&rest) else { return Some(out) };
        let mut q = Monomial::new();
        for (k, d) in &m {
            let left = d.checked_sub(bm.get(k).copied().unwrap_or(0))?;
            if left > 0 {
                q.insert(k.clone(), left);
            }
        }
        if bm.keys().any(|k| !m.contains_key(k)) {
            return None;
        }
        let term = MultiPoly { terms: [(q, (c / bc)?)].into() };
        rest = rest.sub(&term.mul(b)?)?;
        out = out.add(&term)?;
    }
    None
}

/// Coefficients of the powers of `x`, lowest first.
fn coefficients(p: &MultiPoly, x: &str) -> Vec<MultiPoly> {
    let degree = p.terms.keys().filter_map(|m| m.get(x)).max().copied().unwrap_or(0) as usize;
    let mut out = vec![MultiPoly::zero(); degree + 1];
    for (m, c) in &p.terms {
        let mut m = m.clone();
        let k = m.remove(x).unwrap_or(0) as usize;
        out[k].terms.insert(m, *c);
    }
    out
}

/// Greatest common divisor by the primitive remainder sequence, up to a constant.
fn gcd(a: &MultiPoly, b: &MultiPoly, depth: usize) -> Option<MultiPoly> {
    let one = MultiPoly::constant(Rational::from_int(1));
    if a.terms.is_empty() || b.terms.is_empty() {
        return Some(if a.terms.is_empty() { b.clone() } else { a.clone() });
    }
    let has = |p: &MultiPoly, x: &str| p.terms.keys().any(|m| m.contains_key(x));
    let names: std::collections::BTreeSet<&String> = a.terms.keys().chain(b.terms.keys()).flat_map(|m| m.keys()).collect();
    if names.is_empty() || depth > 12 {
        return Some(one);
    }
    let content = |p: &MultiPoly, x: &str| -> Option<MultiPoly> {
        coefficients(p, x).iter().try_fold(MultiPoly::zero(), |g, c| gcd(&g, c, depth + 1))
    };
    // A variable of only one polynomial cannot occur in the divisor.
    for x in &names {
        match (has(a, x), has(b, x)) {
            (true, false) => return gcd(&content(a, x)?, b, depth + 1),
            (false, true) => return gcd(a, &content(b, x)?, depth + 1),
            _ => {}
        }
    }
    let x = names.iter().next()?.as_str();
    let (ca, cb) = (content(a, x)?, content(b, x)?);
    let (mut p, mut q) = (divide(a, &ca)?, divide(b, &cb)?);
    if coefficients(&p, x).len() < coefficients(&q, x).len() {
        std::mem::swap(&mut p, &mut q);
    }
    while has(&q, x) {
        let bottom = coefficients(&q, x);
        let lead = bottom.last()?;
        let mut r = p;
        loop {
            if r.terms.len() > 2000 {
                return None;
            }
            let top = coefficients(&r, x);
            if r.terms.is_empty() || top.len() < bottom.len() {
                break;
            }
            let shift = MultiPoly::var(x).pow((top.len() - bottom.len()) as u32)?;
            r = r.mul(lead)?.sub(&q.mul(top.last()?)?.mul(&shift)?)?;
        }
        p = q;
        if r.terms.is_empty() {
            return gcd(&ca, &cb, depth + 1)?.mul(&p);
        }
        q = divide(&r, &content(&r, x)?)?;
        // Keep the coefficients small.
        let c = q.terms.values().next_back().copied()?;
        q = q.mul(&MultiPoly::constant((Rational::from_int(1) / c)?))?;
    }
    gcd(&ca, &cb, depth + 1)
}

/// `[(f, k)]` with `p = c ∏ f^k`, separating repeated factors.
fn powers(p: &MultiPoly) -> Option<Vec<(MultiPoly, u32)>> {
    let x = p.terms.keys().flat_map(|m| m.keys()).next()?.clone();
    let slope = coefficients(p, &x).iter().enumerate().skip(1).try_fold(MultiPoly::zero(), |s, (k, c)| {
        s.add(&c.mul(&MultiPoly::constant(Rational::from_int(k as i128)))?.mul(&MultiPoly::var(&x).pow(k as u32 - 1)?)?)
    })?;
    let mut rest = gcd(p, &slope, 0)?;
    let mut base = divide(p, &rest)?;
    let (mut out, mut k) = (Vec::new(), 1);
    while base.terms.keys().any(|m| !m.is_empty()) {
        let next = gcd(&base, &rest, 0)?;
        let f = divide(&base, &next)?;
        if f.terms.keys().any(|m| !m.is_empty()) {
            out.push((f, k));
        }
        rest = divide(&rest, &next)?;
        base = next;
        k += 1;
    }
    Some(out)
}

#[derive(Default)]
struct Kernels {
    /// Angles with the variables `s_i`, `c_i`.
    angles: Vec<Expr>,
    /// Other kernels, by their name.
    other: Vec<Expr>,
}

impl Kernels {
    fn angles_of(&mut self, e: &Expr) {
        crate::build::walk(e, &mut |e| {
            if let Expr::Call(f, u) = e
                && matches!(f.as_str(), "sin" | "cos" | "tan" | "cot")
                && !self.angles.contains(u)
            {
                self.angles.push((**u).clone());
            }
        });
        // 2u is written through u.
        let all = self.angles.clone();
        self.angles.retain(|u| !all.iter().any(|w| w != u && simplify(&mul(n(2.0), w.clone())) == simplify(u)));
    }

    fn sine_cosine(&self, u: &Expr) -> Option<(Ratio, Ratio)> {
        let pair = |i: usize| (MultiPoly::var(&format!("\u{1}s{i}")), MultiPoly::var(&format!("\u{1}c{i}")));
        if let Some(i) = self.angles.iter().position(|w| w == u) {
            let (s, c) = pair(i);
            return Some((Ratio::whole(s), Ratio::whole(c)));
        }
        let i = self.angles.iter().position(|w| simplify(&mul(n(2.0), w.clone())) == simplify(u))?;
        let (s, c) = pair(i);
        let two = MultiPoly::constant(Rational::from_int(2));
        let cosine = MultiPoly::constant(Rational::from_int(1)).sub(&two.mul(&s.mul(&s)?)?)?;
        Some((Ratio::whole(two.mul(&s.mul(&c)?)?), Ratio::whole(cosine)))
    }

    fn opaque(&mut self, e: &Expr) -> Ratio {
        let i = self.other.iter().position(|w| w == e).unwrap_or_else(|| {
            self.other.push(e.clone());
            self.other.len() - 1
        });
        Ratio::whole(MultiPoly::var(&format!("\u{1}k{i}")))
    }

    fn read(&mut self, e: &Expr) -> Option<Ratio> {
        if let Some(r) = eval_exact_rational(e, &HashMap::new()) {
            return Some(Ratio::whole(MultiPoly::constant(r)));
        }
        Some(match e {
            Expr::Var(name) => Ratio::whole(MultiPoly::var(name)),
            Expr::Add(a, b) => self.read(a)?.add(&self.read(b)?)?,
            Expr::Sub(a, b) => self.read(a)?.add(&self.read(b)?.negative())?,
            Expr::Mul(a, b) => self.read(a)?.mul(&self.read(b)?)?,
            Expr::Div(a, b) => self.read(a)?.mul(&self.read(b)?.inverse()?)?,
            Expr::Neg(a) => self.read(a)?.negative(),
            Expr::Pow(a, k) => match eval(k, &HashMap::new()) {
                Ok(k) if k.fract() == 0.0 && k.abs() <= 12.0 => {
                    let base = self.read(a)?;
                    let base = if k < 0.0 { base.inverse()? } else { base };
                    (0..k.abs() as u32).try_fold(Ratio::whole(MultiPoly::constant(Rational::from_int(1))), |p, _| p.mul(&base))?
                }
                _ => self.opaque(e),
            },
            Expr::Call(f, u) if matches!(f.as_str(), "sin" | "cos" | "tan" | "cot") => {
                let (s, c) = self.sine_cosine(u)?;
                match f.as_str() {
                    "sin" => s,
                    "cos" => c,
                    "tan" => s.mul(&c.inverse()?)?,
                    _ => c.mul(&s.inverse()?)?,
                }
            }
            Expr::Call(..) | Expr::CallMulti(..) | Expr::Abs(_) => self.opaque(e),
            _ => return None,
        })
    }

    /// Replace `x²` by `1 − y²` where `x` is the cosine (or the sine) of an angle.
    fn pythagoras(&self, p: &MultiPoly, from: char, to: char) -> Option<MultiPoly> {
        let mut p = p.clone();
        for i in 0..self.angles.len() {
            let (x, y) = (format!("\u{1}{from}{i}"), MultiPoly::var(&format!("\u{1}{to}{i}")));
            let square = MultiPoly::constant(Rational::from_int(1)).sub(&y.mul(&y)?)?;
            let mut out = MultiPoly::zero();
            for (m, c) in &p.terms {
                let k = m.get(&x).copied().unwrap_or(0);
                let mut m = m.clone();
                m.remove(&x);
                if k % 2 == 1 {
                    m.insert(x.clone(), 1);
                }
                let term = MultiPoly { terms: [(m, *c)].into() };
                out = out.add(&term.mul(&square.pow(k / 2)?)?)?;
            }
            p = out;
        }
        Some(p)
    }

    fn restore(&self, e: &Expr) -> Expr {
        let mut e = e.clone();
        for (i, u) in self.angles.iter().enumerate() {
            e = crate::calculus::substitute(&e, &format!("\u{1}s{i}"), &call("sin", u.clone()));
            e = crate::calculus::substitute(&e, &format!("\u{1}c{i}"), &call("cos", u.clone()));
        }
        for (i, u) in self.other.iter().enumerate() {
            e = crate::calculus::substitute(&e, &format!("\u{1}k{i}"), u);
        }
        e
    }
}

#[derive(Clone)]
struct Ratio {
    top: MultiPoly,
    bottom: MultiPoly,
}

impl Ratio {
    fn whole(p: MultiPoly) -> Self {
        Self { top: p, bottom: MultiPoly::constant(Rational::from_int(1)) }
    }
    fn reduced(mut top: MultiPoly, mut bottom: MultiPoly) -> Option<Self> {
        if bottom.terms.is_empty() || top.terms.len() + bottom.terms.len() > 400 {
            return None;
        }
        if top.terms.is_empty() {
            return Some(Self::whole(top));
        }
        let g = gcd(&top, &bottom, 0)?;
        if g.terms.keys().any(|m| !m.is_empty()) {
            (top, bottom) = (divide(&top, &g)?, divide(&bottom, &g)?);
        }
        // Leading coefficient of the denominator becomes positive and integral parts move up.
        if bottom.terms.len() == 1
            && let Some((m, c)) = bottom.terms.iter().next()
        {
            let k = (Rational::from_int(1) / *c)?;
            let m = m.clone();
            top = top.mul(&MultiPoly::constant(k))?;
            bottom = MultiPoly { terms: [(m, Rational::from_int(1))].into() };
        }
        Some(Self { top, bottom })
    }
    fn add(&self, o: &Self) -> Option<Self> {
        if self.bottom == o.bottom {
            return Self::reduced(self.top.add(&o.top)?, self.bottom.clone());
        }
        Self::reduced(self.top.mul(&o.bottom)?.add(&o.top.mul(&self.bottom)?)?, self.bottom.mul(&o.bottom)?)
    }
    fn mul(&self, o: &Self) -> Option<Self> {
        Self::reduced(self.top.mul(&o.top)?, self.bottom.mul(&o.bottom)?)
    }
    fn negative(&self) -> Self {
        Self { top: self.top.neg(), bottom: self.bottom.clone() }
    }
    fn inverse(&self) -> Option<Self> {
        (!self.top.terms.is_empty()).then(|| Self { top: self.bottom.clone(), bottom: self.top.clone() })
    }
    /// Fractions of the coefficients collected in one integer denominator.
    fn to_expr(&self) -> Option<Expr> {
        let common = |a: i128, b: i128| crate::number_theory::gcd(a.unsigned_abs(), b.unsigned_abs()) as i128;
        let mut l = 1i128;
        for c in self.top.terms.values().chain(self.bottom.terms.values()) {
            l = (l / common(l, c.den)).checked_mul(c.den)?;
        }
        let scale = MultiPoly::constant(Rational::from_int(l));
        let (mut top, mut bottom) = (self.top.mul(&scale)?, self.bottom.mul(&scale)?);
        let g = top.terms.values().chain(bottom.terms.values()).fold(0, |g, c| common(g, c.num));
        let sign = if bottom.terms.values().next_back().is_some_and(|c| c.num < 0) { -1 } else { 1 };
        let k = MultiPoly::constant(Rational::new(sign, g)?);
        (top, bottom) = (top.mul(&k)?, bottom.mul(&k)?);
        let short = |p: &MultiPoly| -> Expr {
            let open = p.to_expr();
            let mut closed = crate::algebra::factor_full(&open).unwrap_or(open.clone());
            // Repeated factors in several variables, when their product is exactly `p`.
            if let Some(parts) = powers(p)
                && parts.iter().any(|(_, k)| *k > 1)
                && let Some(product) = parts.iter().try_fold(MultiPoly::constant(Rational::from_int(1)), |q, (f, k)| q.mul(&f.pow(*k)?))
                && let Some(c) = divide(p, &product)
                && c == MultiPoly::constant(Rational::from_int(1))
            {
                let e = parts.iter().map(|(f, k)| if *k == 1 { f.to_expr() } else { pow(f.to_expr(), n(f64::from(*k))) }).reduce(mul);
                if let Some(e) = e.filter(|e| expr_to_latex(e).len() < expr_to_latex(&closed).len()) {
                    closed = e;
                }
            }
            if expr_to_latex(&closed).len() <= expr_to_latex(&open).len() { closed } else { open }
        };
        let one = MultiPoly::constant(Rational::from_int(1));
        if bottom == one {
            return Some(short(&top));
        }
        let negative = top.terms.values().all(|c| c.num < 0);
        let fraction = div(short(&if negative { top.neg() } else { top }), short(&bottom));
        Some(if negative { neg(fraction) } else { fraction })
    }
}

/// Reduced quotient, or `None` when the expression is not rational in its kernels.
pub fn normal_form(e: &Expr) -> Option<Expr> {
    let e = simplify(e);
    let mut kernels = Kernels::default();
    kernels.angles_of(&e);
    let r = kernels.read(&e)?;
    let mut best: Option<Expr> = None;
    for (from, to) in [('c', 's'), ('s', 'c')] {
        let form = kernels
            .pythagoras(&r.top, from, to)
            .zip(kernels.pythagoras(&r.bottom, from, to))
            .and_then(|(a, b)| Ratio::reduced(a, b))
            .and_then(|r| r.to_expr())
            .map(|e| kernels.restore(&e));
        if let Some(form) = form
            && best.as_ref().is_none_or(|b| expr_to_latex(&form).len() < expr_to_latex(b).len())
        {
            best = Some(form);
        }
    }
    best
}

/// Shortest of the normal form and the usual simplifications.
pub(crate) fn shortest(e: &Expr) -> Expr {
    let first = simplify(e);
    let mut forms = vec![simplify(&crate::poly::expand(&first)), first.clone()];
    forms.extend(normal_form(&first));
    let size = |e: &Expr| expr_to_latex(e).len();
    forms.into_iter().rev().min_by_key(size).unwrap_or(first)
}
