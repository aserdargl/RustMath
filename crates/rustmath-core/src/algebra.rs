//! Polynomial algebra over ℚ: complete factorization (square-free part, rational roots and a
//! verified numeric search for higher-degree factors), `together`, `apart`, `collect`, and
//! closed-form roots of cubics (Cardano / trigonometric form) and quartics (Ferrari).
//!
//! Every factor is confirmed by exact division and every closed-form root by substitution, so
//! numeric search never leaks into a result.

#![allow(clippy::needless_range_loop)]

use std::collections::{BTreeMap, BTreeSet};

use crate::cas::{Expr, collect_vars};
use crate::complex::polynomial_roots_complex;
use crate::poly::{Monomial, MultiPoly, UniPoly, partial_fractions, rational_to_expr};
use crate::rational::Rational;

fn ri(n: i128) -> Rational {
    Rational::from_int(n)
}

fn gcd_i(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn rmul(a: Rational, b: Rational) -> Option<Rational> {
    a * b
}
fn radd(a: Rational, b: Rational) -> Option<Rational> {
    a + b
}
fn rsub(a: Rational, b: Rational) -> Option<Rational> {
    a - b
}
fn rdiv(a: Rational, b: Rational) -> Option<Rational> {
    a / b
}

/// `p = c · g` with `g` a primitive integer polynomial with positive leading coefficient.
pub fn primitive(p: &UniPoly) -> Option<(Rational, UniPoly)> {
    if p.is_zero() {
        return None;
    }
    let mut l: i128 = 1;
    for c in &p.coeffs {
        l = l.checked_mul(c.den / gcd_i(l, c.den))?;
    }
    let ints: Vec<i128> = p.coeffs.iter().map(|c| c.num.checked_mul(l / c.den)).collect::<Option<_>>()?;
    let mut g = ints.iter().fold(0, |a, &b| gcd_i(a, b));
    if *ints.last()? < 0 {
        g = -g;
    }
    let prim = UniPoly::from_coeffs(ints.iter().map(|&v| ri(v / g)).collect());
    Some((Rational::new(g, l)?, prim))
}

type C = (f64, f64);

fn cmul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn ceval(p: &UniPoly, z: C) -> C {
    let mut acc = (0.0, 0.0);
    for c in p.coeffs.iter().rev() {
        acc = cmul(acc, z);
        acc.0 += c.to_f64();
    }
    acc
}

fn divides(g: &UniPoly, f: &UniPoly) -> Option<UniPoly> {
    let (q, r) = g.div_rem(f)?;
    r.is_zero().then_some(q)
}

/// Irreducible factors (primitive integer polynomials) of a square-free polynomial.
fn irreducible_factors(q: &UniPoly) -> Option<Vec<UniPoly>> {
    let (_, mut g) = primitive(q)?;
    let mut out = Vec::new();
    for root in g.rational_roots() {
        let (_, lin) = primitive(&UniPoly::from_coeffs(vec![-root, ri(1)]))?;
        if let Some(rest) = divides(&g, &lin) {
            out.push(lin);
            g = primitive(&rest)?.1;
        }
    }
    loop {
        let n = g.degree();
        if n == 0 {
            break;
        }
        if !(4..=16).contains(&n) {
            out.push(g);
            break;
        }
        let a = g.leading_coeff().to_f64();
        let coeffs: Vec<f64> = g.coeffs.iter().map(|c| c.to_f64()).collect();
        let roots: Vec<C> = polynomial_roots_complex(&coeffs).into_iter().map(|z| (z.re, z.im)).collect();
        if roots.len() != n {
            out.push(g);
            break;
        }
        let mut found = None;
        'search: for d in 2..=n / 2 {
            for mask in 0u32..(1u32 << n) {
                if mask.count_ones() as usize != d {
                    continue;
                }
                let mut prod: Vec<C> = vec![(1.0, 0.0)];
                for i in 0..n {
                    if mask >> i & 1 == 1 {
                        let r = roots[i];
                        let mut next = vec![(0.0, 0.0); prod.len() + 1];
                        for (k, c) in prod.iter().enumerate() {
                            next[k + 1].0 += c.0;
                            next[k + 1].1 += c.1;
                            let t = cmul(*c, r);
                            next[k].0 -= t.0;
                            next[k].1 -= t.1;
                        }
                        prod = next;
                    }
                }
                let mut ints = Vec::with_capacity(prod.len());
                let mut ok = true;
                for c in &prod {
                    let (re, im) = (c.0 * a, c.1 * a);
                    let rounded = re.round();
                    if im.abs() > 1e-6 * (1.0 + re.abs()) || (re - rounded).abs() > 1e-6 * (1.0 + re.abs()) || rounded.abs() > 1e15 {
                        ok = false;
                        break;
                    }
                    ints.push(ri(rounded as i128));
                }
                if !ok {
                    continue;
                }
                let Some((_, cand)) = primitive(&UniPoly::from_coeffs(ints)) else { continue };
                if cand.degree() == d
                    && let Some(rest) = divides(&g, &cand)
                {
                    found = Some((cand, rest));
                    break 'search;
                }
            }
        }
        match found {
            Some((f, rest)) => {
                out.push(f);
                g = primitive(&rest)?.1;
            }
            None => {
                out.push(g);
                break;
            }
        }
    }
    Some(out)
}

/// `p = content · Π fᵢ^{mᵢ}` with primitive integer `fᵢ`.
#[derive(Debug, Clone)]
pub struct Factorization {
    pub content: Rational,
    pub factors: Vec<(UniPoly, u32)>,
}

pub fn factor_poly(p: &UniPoly) -> Option<Factorization> {
    if p.is_zero() {
        return None;
    }
    if p.degree() == 0 {
        return Some(Factorization { content: p.coeffs[0], factors: Vec::new() });
    }
    let d = p.derivative()?;
    let g = p.gcd(&d)?;
    let sqf = p.div_rem(&g)?.0;
    let mut rest = p.clone();
    let mut factors = Vec::new();
    for f in irreducible_factors(&sqf)? {
        let mut m = 0;
        while let Some(q) = divides(&rest, &f) {
            rest = q;
            m += 1;
        }
        if m > 0 {
            factors.push((f, m));
        }
    }
    if rest.degree() != 0 {
        return None;
    }
    factors.sort_by(|(a, _), (b, _)| {
        a.degree().cmp(&b.degree()).then((b.coeffs[0].num == 0).cmp(&(a.coeffs[0].num == 0))).then_with(|| {
            let key = |p: &UniPoly| p.coeffs.iter().rev().map(|c| c.to_f64()).collect::<Vec<_>>();
            key(a).partial_cmp(&key(b)).unwrap_or(std::cmp::Ordering::Equal)
        })
    });
    Some(Factorization { content: rest.coeffs[0], factors })
}

fn product_expr(content: Rational, parts: Vec<(Expr, u32)>) -> Expr {
    let mut items: Vec<Expr> = parts
        .into_iter()
        .map(|(e, m)| if m == 1 { e } else { Expr::Pow(Box::new(e), Box::new(Expr::Num(m as f64))) })
        .collect();
    let negative = content.num < 0;
    let abs = Rational { num: content.num.abs(), den: content.den };
    if abs != ri(1) || items.is_empty() {
        items.insert(0, rational_to_expr(abs));
    }
    let body = items.into_iter().reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b))).unwrap_or(Expr::Num(1.0));
    if negative { Expr::Neg(Box::new(body)) } else { body }
}

fn poly_vars(e: &Expr) -> BTreeSet<String> {
    let mut v = BTreeSet::new();
    collect_vars(e, &mut v);
    for c in ["e", "pi", "π"] {
        v.remove(c);
    }
    v
}

/// Factor a univariate polynomial expression completely over ℚ.
fn factor_univariate(p: &UniPoly, x: &str) -> Option<Expr> {
    let f = factor_poly(p)?;
    Some(product_expr(f.content, f.factors.into_iter().map(|(g, m)| (g.to_expr(x), m)).collect()))
}

fn mono_gcd(p: &MultiPoly) -> Monomial {
    let mut it = p.terms.keys();
    let Some(first) = it.next() else { return Monomial::new() };
    let mut g = first.clone();
    for m in it {
        g.retain(|v, e| {
            if let Some(k) = m.get(v) {
                *e = (*e).min(*k);
                true
            } else {
                false
            }
        });
    }
    g
}

fn rational_content(p: &MultiPoly) -> Option<Rational> {
    let (mut g, mut l) = (0i128, 1i128);
    for c in p.terms.values() {
        g = gcd_i(g, c.num);
        l = l.checked_mul(c.den / gcd_i(l, c.den))?;
    }
    let vars: BTreeSet<_> = p.terms.keys().flat_map(|m| m.keys()).collect();
    let lead = p
        .terms
        .iter()
        .max_by_key(|(m, _)| {
            (
                m.values().sum::<u32>(),
                vars.iter()
                    .map(|v| m.get(*v).copied().unwrap_or(0))
                    .collect::<Vec<_>>(),
            )
        })?
        .1;
    Rational::new(if lead.num < 0 { -g } else { g }, l)
}

fn divide_out(p: &MultiPoly, mono: &Monomial, c: Rational) -> Option<MultiPoly> {
    let mut terms = BTreeMap::new();
    for (m, k) in &p.terms {
        let mut nm = m.clone();
        for (v, e) in mono {
            let slot = nm.get_mut(v)?;
            *slot -= e;
            if *slot == 0 {
                nm.remove(v);
            }
        }
        terms.insert(nm, rdiv(*k, c)?);
    }
    Some(MultiPoly { terms })
}

fn mono_expr(mono: &Monomial) -> Vec<(Expr, u32)> {
    mono.iter().map(|(v, e)| (Expr::Var(v.clone()), *e)).collect()
}

/// `Σ cₖ xᵏ y^{d−k}`, highest power of `x` first.
fn homogeneous_expr(g: &UniPoly, x: &str, y: &str) -> Expr {
    let d = g.degree();
    let power = |v: &str, k: usize| match k {
        0 => None,
        1 => Some(Expr::Var(v.into())),
        _ => Some(Expr::Pow(Box::new(Expr::Var(v.into())), Box::new(Expr::Num(k as f64)))),
    };
    let mut acc: Option<Expr> = None;
    for k in (0..=d).rev() {
        let c = g.coeffs[k];
        if c.num == 0 {
            continue;
        }
        let mono = match (power(x, k), power(y, d - k)) {
            (Some(a), Some(b)) => Some(Expr::Mul(Box::new(a), Box::new(b))),
            (a, b) => a.or(b),
        };
        let abs = Rational { num: c.num.abs(), den: c.den };
        let term = match mono {
            None => rational_to_expr(abs),
            Some(m) if abs == ri(1) => m,
            Some(m) => Expr::Mul(Box::new(rational_to_expr(abs)), Box::new(m)),
        };
        acc = Some(match (acc, c.num < 0) {
            (None, false) => term,
            (None, true) => Expr::Neg(Box::new(term)),
            (Some(a), false) => Expr::Add(Box::new(a), Box::new(term)),
            (Some(a), true) => Expr::Sub(Box::new(a), Box::new(term)),
        });
    }
    acc.unwrap_or(Expr::Num(0.0))
}

mod kronecker;

/// Sparse identities checked by multiplying the proposed factors over Q.
fn sparse_factors(p: &MultiPoly) -> Option<(Expr, Expr)> {
    let accept = |a: MultiPoly, b: MultiPoly| {
        (a.mul(&b).as_ref() == Some(p)).then(|| (a.to_expr(), b.to_expr()))
    };
    if p.terms.len() == 2 {
        // A²-B², including monomials in several variables.
        let root = |positive: bool| {
            let (m, c) = p.terms.iter().find(|(_, c)| (c.num > 0) == positive)?;
            if m.values().any(|n| n % 2 != 0) {
                return None;
            }
            let q = Rational::new(c.num.checked_abs()?.isqrt(), c.den.isqrt())?;
            let mono = m.iter().map(|(v, n)| (v.clone(), n / 2)).collect();
            Some(MultiPoly {
                terms: BTreeMap::from([(mono, q)]),
            })
        };
        let (a, b) = (root(true)?, root(false)?);
        return accept(a.add(&b)?, a.sub(&b)?);
    }
    if p.terms.len() != 4 {
        return None;
    }
    let vars: BTreeSet<_> = p.terms.keys().flat_map(|m| m.keys()).collect();
    if vars.len() == 3 {
        // a³+b³+c³-3abc = (a+b+c)(a²+b²+c²-ab-ac-bc).
        let mut sum = MultiPoly::zero();
        let mut squares = MultiPoly::zero();
        let mut pairs = MultiPoly::zero();
        for name in &vars {
            let v = MultiPoly::var(name);
            pairs = pairs.add(&sum.mul(&v)?)?;
            sum = sum.add(&v)?;
            squares = squares.add(&v.mul(&v)?)?;
        }
        if let Some(result) = accept(sum, squares.sub(&pairs)?) {
            return Some(result);
        }
    }
    // Group terms containing a chosen variable and compare primitive parts.
    for name in vars {
        let (left, right) = p
            .terms
            .clone()
            .into_iter()
            .partition(|(m, _)| m.contains_key(name));
        let (a, b) = (MultiPoly { terms: left }, MultiPoly { terms: right });
        if a.terms.len() != 2 {
            continue;
        }
        let (ma, mb) = (mono_gcd(&a), mono_gcd(&b));
        let (ca, cb) = (*a.terms.values().next()?, *b.terms.values().next()?);
        let common = divide_out(&a, &ma, ca)?;
        if common == divide_out(&b, &mb, cb)? {
            let outside = MultiPoly {
                terms: BTreeMap::from([(ma, ca), (mb, cb)]),
            };
            return accept(outside, common);
        }
    }
    None
}

/// Complete factorization of a polynomial or rational expression over ℚ.
/// Rational expressions are first brought to lowest terms.
pub fn factor_full(e: &Expr) -> Option<Expr> {
    if MultiPoly::from_expr(e).is_none() {
        let (n, d) = rat_parts(e)?;
        if d.terms.keys().all(|m| m.is_empty()) {
            let c = *d.terms.values().next()?;
            return factor_full(&divide_out(&n, &Monomial::new(), c)?.to_expr());
        }
        let (n, d) = reduce(n, d)?;
        let top = factor_full(&n).unwrap_or(n);
        return Some(if d == Expr::Num(1.0) { top } else { Expr::Div(Box::new(top), Box::new(d)) });
    }
    let vars = poly_vars(e);
    if vars.len() == 1 {
        let x = vars.iter().next()?;
        return factor_univariate(&UniPoly::from_expr(e, x)?, x);
    }
    let p = MultiPoly::from_expr(e)?;
    if p.terms.is_empty() {
        return Some(Expr::Num(0.0));
    }
    let mono = mono_gcd(&p);
    let c = rational_content(&p)?;
    let rest = divide_out(&p, &mono, c)?;
    let mut parts = mono_expr(&mono);
    let rest_vars: BTreeSet<String> = rest.terms.keys().flat_map(|m| m.keys().cloned()).collect();
    let rest_expr = rest.to_expr();
    let mut content = c;
    // Homogeneous binary forms are cheaper and more complete via f(x,1).
    let homogeneous_pair = rest_vars.len() == 2
        && rest
            .terms
            .keys()
            .map(|m| m.values().sum::<u32>())
            .collect::<BTreeSet<_>>()
            .len()
            == 1;
    if rest_vars.len() >= 2
        && !homogeneous_pair
        && let Some((a, b)) = sparse_factors(&rest).or_else(|| kronecker::split(&rest, &rest_vars))
    {
        // The split may hand one factor 3 and the other 1/3. Collect both in the content.
        let mut primitive = |e: &Expr| -> Option<Expr> {
            let q = MultiPoly::from_expr(e)?;
            let k = rational_content(&q)?;
            content = rmul(content, k)?;
            Some(divide_out(&q, &Monomial::new(), k)?.to_expr())
        };
        let (a, b) = (primitive(&a)?, primitive(&b)?);
        let (a, b) = (factor_full(&a)?, factor_full(&b)?);
        let (a, b) = match (a, b) {
            (Expr::Neg(a), Expr::Neg(b)) => (*a, *b),
            pair => pair,
        };
        parts.extend([(a, 1), (b, 1)]);
        let result = product_expr(content, parts);
        return (MultiPoly::from_expr(&result)? == p).then_some(result);
    }
    match rest_vars.len() {
        0 => {}
        1 => {
            let x = rest_vars.iter().next()?;
            let f = factor_poly(&UniPoly::from_expr(&rest_expr, x)?)?;
            content = rmul(content, f.content)?;
            parts.extend(f.factors.into_iter().map(|(g, m)| (g.to_expr(x), m)));
        }
        2 => {
            // Homogeneous in (x, y): factor f(x, 1) and re-homogenize.
            let mut it = rest_vars.iter();
            let (x, y) = (it.next()?.clone(), it.next()?.clone());
            let degs: BTreeSet<u32> = rest.terms.keys().map(|m| m.values().sum()).collect();
            if degs.len() == 1 {
                let total = *degs.iter().next()?;
                let mut coeffs = vec![ri(0); total as usize + 1];
                for (m, k) in &rest.terms {
                    coeffs[*m.get(&x).unwrap_or(&0) as usize] = *k;
                }
                let f = factor_poly(&UniPoly::from_coeffs(coeffs))?;
                content = rmul(content, f.content)?;
                for (g, mult) in f.factors {
                    parts.push((homogeneous_expr(&g, &x, &y), mult));
                }
            } else {
                parts.push((rest_expr, 1));
            }
        }
        _ => parts.push((rest_expr, 1)),
    }
    let result = product_expr(content, parts);
    (MultiPoly::from_expr(&result)? == p).then_some(result)
}

/// Numerator/denominator of a rational expression.
fn rat_parts(e: &Expr) -> Option<(MultiPoly, MultiPoly)> {
    let one = || MultiPoly::constant(ri(1));
    if let Some(p) = MultiPoly::from_expr(e) {
        return Some((p, one()));
    }
    Some(match e {
        Expr::Neg(a) => {
            let (n, d) = rat_parts(a)?;
            (n.neg(), d)
        }
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let (an, ad) = rat_parts(a)?;
            let (bn, bd) = rat_parts(b)?;
            if ad == bd {
                let n = if matches!(e, Expr::Add(..)) { an.add(&bn)? } else { an.sub(&bn)? };
                (n, ad)
            } else {
                let l = an.mul(&bd)?;
                let r = bn.mul(&ad)?;
                let n = if matches!(e, Expr::Add(..)) { l.add(&r)? } else { l.sub(&r)? };
                (n, ad.mul(&bd)?)
            }
        }
        Expr::Mul(a, b) => {
            let (an, ad) = rat_parts(a)?;
            let (bn, bd) = rat_parts(b)?;
            (an.mul(&bn)?, ad.mul(&bd)?)
        }
        Expr::Div(a, b) => {
            let (an, ad) = rat_parts(a)?;
            let (bn, bd) = rat_parts(b)?;
            if bn.terms.is_empty() {
                return None;
            }
            (an.mul(&bd)?, ad.mul(&bn)?)
        }
        Expr::Pow(base, k) => {
            let k = match k.as_ref() {
                Expr::Num(v) if v.fract() == 0.0 && v.abs() <= 16.0 => *v as i64,
                Expr::Neg(inner) => match inner.as_ref() {
                    Expr::Num(v) if v.fract() == 0.0 && v.abs() <= 16.0 => -(*v as i64),
                    _ => return None,
                },
                _ => return None,
            };
            let (n, d) = rat_parts(base)?;
            let (n, d) = if k < 0 { (d, n) } else { (n, d) };
            (n.pow(k.unsigned_abs() as u32)?, d.pow(k.unsigned_abs() as u32)?)
        }
        _ => return None,
    })
}

/// Reduce `N/D`: univariate by gcd; multivariate by common monomial and content.
fn reduce(n: MultiPoly, d: MultiPoly) -> Option<(Expr, Expr)> {
    let vars: BTreeSet<String> = n.terms.keys().chain(d.terms.keys()).flat_map(|m| m.keys().cloned()).collect();
    if vars.len() <= 1 {
        let x = vars.iter().next().cloned().unwrap_or_else(|| "x".into());
        let np = UniPoly::from_expr(&n.to_expr(), &x)?;
        let dp = UniPoly::from_expr(&d.to_expr(), &x)?;
        let g = np.gcd(&dp)?;
        let (mut np, mut dp) = if np.is_zero() { (np, UniPoly::constant(ri(1))) } else { (np.div_rem(&g)?.0, dp.div_rem(&g)?.0) };
        let (c, prim) = primitive(&dp)?;
        dp = prim;
        np = np.scale(rdiv(ri(1), c)?)?;
        let den = if dp.degree() == 0 { None } else { Some(factor_univariate(&dp, &x).unwrap_or_else(|| dp.to_expr(&x))) };
        return Some((np.to_expr(&x), den.unwrap_or(Expr::Num(1.0))));
    }
    let gm = {
        let a = mono_gcd(&n);
        let b = mono_gcd(&d);
        a.into_iter().filter_map(|(v, e)| b.get(&v).map(|k| (v, e.min(*k)))).collect::<Monomial>()
    };
    let c = rational_content(&d)?;
    let n = divide_out(&n, &gm, c)?;
    let d = divide_out(&d, &gm, ri(1))?;
    let d = divide_out(&d, &Monomial::new(), c)?;
    let den = factor_full(&d.to_expr()).unwrap_or_else(|| d.to_expr());
    Some((n.to_expr(), den))
}

/// `a/b + c/d → (ad + cb)/(bd)`, reduced, with the denominator factored.
pub fn together(e: &Expr) -> Option<Expr> {
    let (n, d) = rat_parts(e)?;
    let (n, d) = reduce(n, d)?;
    Some(if d == Expr::Num(1.0) { n } else { Expr::Div(Box::new(n), Box::new(d)) })
}

/// Partial fractions over ℚ (denominator fully factored).
pub fn apart(e: &Expr, x: &str) -> Option<Expr> {
    let (n, d) = rat_parts(e)?;
    let np = UniPoly::from_expr(&n.to_expr(), x)?;
    let dp = UniPoly::from_expr(&d.to_expr(), x)?;
    if dp.degree() == 0 {
        return Some(n.to_expr());
    }
    let raw = partial_fractions(&Expr::Div(Box::new(np.to_expr(x)), Box::new(dp.to_expr(x))), x)?;
    let mut terms = Vec::new();
    flatten_sum(&raw, &mut terms);
    let mut acc: Option<Expr> = None;
    for t in terms {
        let (neg, t) = pretty_fraction(&t, x);
        acc = Some(match (acc, neg) {
            (None, false) => t,
            (None, true) => Expr::Neg(Box::new(t)),
            (Some(a), false) => Expr::Add(Box::new(a), Box::new(t)),
            (Some(a), true) => Expr::Sub(Box::new(a), Box::new(t)),
        });
    }
    Some(acc.unwrap_or(Expr::Num(0.0)))
}

fn flatten_sum(e: &Expr, out: &mut Vec<Expr>) {
    match e {
        Expr::Add(a, b) => {
            flatten_sum(a, out);
            flatten_sum(b, out);
        }
        other => out.push(other.clone()),
    }
}

/// `(p/q)·N(x) / D(x)` → `±(integer N) / (L·D)`, keeping `D` in factored form.
fn pretty_fraction(t: &Expr, x: &str) -> (bool, Expr) {
    let Expr::Div(n, d) = t else {
        return match UniPoly::from_expr(t, x) {
            Some(p) if p.leading_coeff().num < 0 => (true, p.scale(ri(-1)).map(|q| q.to_expr(x)).unwrap_or_else(|| t.clone())),
            _ => (false, t.clone()),
        };
    };
    let Some(np) = UniPoly::from_expr(n, x) else { return (false, t.clone()) };
    let Some((c, prim)) = primitive(&np) else { return (false, t.clone()) };
    let neg = c.num < 0;
    let (top_scale, bottom_scale) = (c.num.abs(), c.den);
    let top = if prim.degree() == 0 {
        Expr::Num(top_scale as f64)
    } else if top_scale == 1 {
        prim.to_expr(x)
    } else {
        Expr::Mul(Box::new(Expr::Num(top_scale as f64)), Box::new(prim.to_expr(x)))
    };
    let bottom = if bottom_scale == 1 { (**d).clone() } else { Expr::Mul(Box::new(Expr::Num(bottom_scale as f64)), d.clone()) };
    (neg, Expr::Div(Box::new(top), Box::new(bottom)))
}

/// Collect a polynomial by powers of `x`: `Σ cₖ(…) xᵏ`, highest power first.
pub fn collect(e: &Expr, x: &str) -> Option<Expr> {
    let p = MultiPoly::from_expr(e)?;
    let mut groups: BTreeMap<u32, MultiPoly> = BTreeMap::new();
    for (m, c) in &p.terms {
        let k = *m.get(x).unwrap_or(&0);
        let mut rest = m.clone();
        rest.remove(x);
        let mut single = BTreeMap::new();
        single.insert(rest, *c);
        let entry = groups.entry(k).or_insert_with(MultiPoly::zero);
        *entry = entry.add(&MultiPoly { terms: single })?;
    }
    let mut acc: Option<Expr> = None;
    for (k, coef) in groups.into_iter().rev() {
        if coef.terms.is_empty() {
            continue;
        }
        let power = match k {
            0 => None,
            1 => Some(Expr::Var(x.into())),
            _ => Some(Expr::Pow(Box::new(Expr::Var(x.into())), Box::new(Expr::Num(k as f64)))),
        };
        let c = coef.to_expr();
        let term = match power {
            None => c,
            Some(pw) if c == Expr::Num(1.0) => pw,
            Some(pw) if c == Expr::Num(-1.0) => Expr::Neg(Box::new(pw)),
            Some(pw) => Expr::Mul(Box::new(c), Box::new(pw)),
        };
        acc = Some(match acc {
            None => term,
            Some(a) => Expr::Add(Box::new(a), Box::new(term)),
        });
    }
    Some(acc.unwrap_or(Expr::Num(0.0)))
}

// ============================================================================
// Closed-form roots
// ============================================================================

/// `√q = k·√m` for rational `q > 0` (`m` square-free).
fn sqrt_rat(q: Rational) -> Option<(Rational, i128)> {
    let n = q.num.checked_mul(q.den)?;
    if n <= 0 {
        return None;
    }
    let (mut k, mut m, mut f) = (1i128, n, 2i128);
    while f * f <= m {
        while m % (f * f) == 0 {
            m /= f * f;
            k *= f;
        }
        f += 1;
    }
    Some((Rational::new(k, q.den)?, m))
}

/// LaTeX of `b·√m` (`m = 1` gives a rational).
fn surd_term(b: Rational, m: i128) -> String {
    if m == 1 {
        return b.to_latex();
    }
    let sign = if b.num < 0 { "-" } else { "" };
    let n = b.num.abs();
    let top = if n == 1 { format!("\\sqrt{{{m}}}") } else { format!("{n}\\sqrt{{{m}}}") };
    if b.den == 1 { format!("{sign}{top}") } else { format!("{sign}\\frac{{{top}}}{{{}}}", b.den) }
}

fn plus(a: &str, b: &str) -> String {
    if a == "0" || a.is_empty() {
        return b.to_string();
    }
    if b == "0" {
        return a.to_string();
    }
    match b.strip_prefix('-') {
        Some(rest) => format!("{a} - {rest}"),
        None => format!("{a} + {b}"),
    }
}

/// LaTeX of `a + b√m`.
fn surd(a: Rational, b: Rational, m: i128) -> String {
    if b.num == 0 {
        return a.to_latex();
    }
    if a.num == 0 {
        return surd_term(b, m);
    }
    plus(&a.to_latex(), &surd_term(b, m))
}

/// `-t` for a single term (`x` → `-x`, `-x` → `x`, `0` → `0`).
fn negate_simple(t: &str) -> String {
    if t == "0" {
        "0".into()
    } else if let Some(r) = t.strip_prefix('-') {
        r.to_string()
    } else {
        format!("-{t}")
    }
}

/// Exact integer cube root, if any.
fn icbrt(n: i128) -> Option<i128> {
    if n < 0 {
        return icbrt(-n).map(|r| -r);
    }
    let r = (n as f64).cbrt().round() as i128;
    (r - 1..=r + 1).find(|&c| c >= 0 && c.checked_mul(c).and_then(|c2| c2.checked_mul(c)) == Some(n))
}

/// `∛r` for rational `r`, with perfect-cube numerator / denominator taken out.
fn cbrt_rat_latex(r: Rational) -> Option<String> {
    if r.num == 0 {
        return Some("0".into());
    }
    let neg = r.num < 0;
    let (n, d) = (r.num.abs(), r.den);
    // ∛(n/d) = ∛(n d²)/d
    let (inner, den) = match icbrt(d) {
        Some(cd) => (n, cd),
        None => (n.checked_mul(d)?.checked_mul(d)?, d),
    };
    // pull out the largest cube factor of `inner`
    let (mut out, mut rest, mut f) = (1i128, inner, 2i128);
    while f * f * f <= rest {
        while rest % (f * f * f) == 0 {
            rest /= f * f * f;
            out *= f;
        }
        f += 1;
    }
    let coef = Rational::new(out, den)?;
    let body = if rest == 1 {
        coef.to_latex()
    } else if coef.num == 1 && coef.den == 1 {
        format!("\\sqrt[3]{{{rest}}}")
    } else if coef.den == 1 {
        format!("{}\\sqrt[3]{{{rest}}}", coef.num)
    } else {
        format!("\\frac{{{}\\sqrt[3]{{{rest}}}}}{{{}}}", if coef.num == 1 { String::new() } else { coef.num.to_string() }, coef.den)
    };
    Some(if neg { format!("-{body}") } else { body })
}

fn surd_value(a: Rational, b: Rational, m: i128) -> f64 {
    a.to_f64() + b.to_f64() * (m as f64).sqrt()
}

/// `√(a + b√m) = √p ± √q` when `a² − b²m` is a rational square (`p, q ≥ 0`).
pub fn denest(a: Rational, b: Rational, m: i128) -> Option<String> {
    if m <= 1 || b.num == 0 {
        return None;
    }
    let disc = rsub(rmul(a, a)?, rmul(rmul(b, b)?, ri(m))?)?;
    if disc.num < 0 {
        return None;
    }
    let (k, rest) = if disc.num == 0 { (ri(0), 1) } else { sqrt_rat(disc)? };
    if rest != 1 {
        return None;
    }
    let p = rdiv(radd(a, k)?, ri(2))?;
    let q = rdiv(rsub(a, k)?, ri(2))?;
    if p.num < 0 || q.num < 0 {
        return None;
    }
    let root = |v: Rational| -> Option<String> { if v.num == 0 { Some("0".into()) } else { let (c, mm) = sqrt_rat(v)?; Some(surd_term(c, mm)) } };
    let (sp, sq) = (root(p)?, root(q)?);
    Some(if b.num > 0 { plus(&sp, &sq) } else { plus(&sp, &format!("-{sq}")) })
}

/// LaTeX of `√(a + b√m)`, denested when possible.
fn sqrt_surd(a: Rational, b: Rational, m: i128) -> String {
    denest(a, b, m).unwrap_or_else(|| format!("\\sqrt{{{}}}", surd(a, b, m)))
}

/// Parse `a + b√m` from an expression (rationals and rational multiples of one `√integer`).
pub fn as_surd(e: &Expr) -> Option<(Rational, Rational, i128)> {
    fn rat(e: &Expr) -> Option<Rational> {
        match e {
            Expr::Num(v) if v.fract() == 0.0 && v.abs() < 1e15 => Some(ri(*v as i128)),
            Expr::Neg(a) => rat(a).map(|r| -r),
            Expr::Div(a, b) => rdiv(rat(a)?, rat(b)?),
            Expr::Mul(a, b) => rmul(rat(a)?, rat(b)?),
            _ => None,
        }
    }
    fn term(e: &Expr) -> Option<(Rational, Rational, i128)> {
        if let Some(r) = rat(e) {
            return Some((r, ri(0), 1));
        }
        match e {
            Expr::Call(f, u) if f == "sqrt" => {
                let n = rat(u)?;
                let (k, m) = sqrt_rat(n)?;
                Some((ri(0), k, m))
            }
            Expr::Pow(base, k) if matches!(k.as_ref(), Expr::Num(v) if *v == 0.5) => term(&Expr::Call("sqrt".into(), base.clone())),
            Expr::Neg(a) => term(a).map(|(x, y, m)| (-x, -y, m)),
            Expr::Mul(a, b) => {
                if let Some(c) = rat(a) {
                    let (x, y, m) = term(b)?;
                    Some((rmul(c, x)?, rmul(c, y)?, m))
                } else {
                    let c = rat(b)?;
                    let (x, y, m) = term(a)?;
                    Some((rmul(c, x)?, rmul(c, y)?, m))
                }
            }
            Expr::Div(a, b) => {
                let c = rat(b)?;
                let (x, y, m) = term(a)?;
                Some((rdiv(x, c)?, rdiv(y, c)?, m))
            }
            Expr::Add(a, b) | Expr::Sub(a, b) => {
                let (x1, y1, m1) = term(a)?;
                let (x2, y2, m2) = term(b)?;
                let sign = if matches!(e, Expr::Sub(..)) { ri(-1) } else { ri(1) };
                let m = if y1.num == 0 { m2 } else if y2.num == 0 || m1 == m2 { m1 } else { return None };
                Some((radd(x1, rmul(sign, x2)?)?, radd(y1, rmul(sign, y2)?)?, m))
            }
            _ => None,
        }
    }
    term(e)
}

/// `√(a + b√m) → √p ± √q` as an expression, for the simplifier.
pub fn denest_expr(radicand: &Expr) -> Option<Expr> {
    let (a, b, m) = as_surd(radicand)?;
    let latex = denest(a, b, m)?;
    let ast = crate::parse_auto(&latex);
    crate::mathlist_to_expr(&ast).ok()
}

struct Root {
    z: C,
    latex: String,
    /// `a + b√m` for real quadratic-surd roots.
    parts: Option<(Rational, Rational, i128)>,
}

fn approx(z: C) -> String {
    let f = |v: f64| {
        let r = (v * 1e10).round() / 1e10;
        let t = format!("{r:.10}");
        let t = t.trim_end_matches('0').trim_end_matches('.');
        if t == "-0" { "0".to_string() } else { t.to_string() }
    };
    if z.1.abs() < 1e-12 {
        f(z.0)
    } else {
        let sign = if z.1 < 0.0 { "-" } else { "+" };
        format!("{} {sign} {}\\,i", f(z.0), f(z.1.abs()))
    }
}

fn quadratic_roots(p: &UniPoly) -> Option<Vec<Root>> {
    let (c, b, a) = (p.coeffs[0], p.coeffs[1], p.coeffs[2]);
    let two_a = rmul(ri(2), a)?;
    let re = rdiv(-b, two_a)?;
    let disc = rsub(rmul(b, b)?, rmul(rmul(ri(4), a)?, c)?)?;
    let mut out = Vec::new();
    if disc.num > 0 {
        let (k, m) = sqrt_rat(disc)?;
        let s = rdiv(k, two_a)?;
        for sign in [-1, 1] {
            let coef = rmul(s, ri(sign))?;
            out.push(Root { z: (surd_value(re, coef, m), 0.0), latex: surd(re, coef, m), parts: Some((re, coef, m)) });
        }
    } else if disc.num < 0 {
        let (k, m) = sqrt_rat(-disc)?;
        let s = rdiv(k, two_a)?.abs_rational();
        let im = s.to_f64() * (m as f64).sqrt();
        for sign in [1.0, -1.0] {
            let imag = format!("{}\\,i", surd_term(s, m));
            let imag = if imag.starts_with("1\\,") { "i".to_string() } else { imag };
            let latex = if sign > 0.0 { plus(&re.to_latex(), &imag) } else { plus(&re.to_latex(), &format!("-{imag}")) };
            out.push(Root { z: (re.to_f64(), sign * im), latex, parts: None });
        }
    } else {
        out.push(Root { z: (re.to_f64(), 0.0), latex: re.to_latex(), parts: None });
    }
    Some(out)
}

trait AbsRational {
    fn abs_rational(self) -> Rational;
}
impl AbsRational for Rational {
    fn abs_rational(self) -> Rational {
        Rational { num: self.num.abs(), den: self.den }
    }
}

fn normalized(p: &UniPoly) -> Option<Vec<Rational>> {
    let lc = p.leading_coeff();
    p.coeffs.iter().map(|c| rdiv(*c, lc)).collect()
}

/// Cardano: one real + two complex roots (`Δ > 0`) or the trigonometric form (`Δ < 0`).
fn cubic_roots(p: &UniPoly) -> Option<Vec<Root>> {
    let c = normalized(p)?;
    let (b, cc, d) = (c[2], c[1], c[0]);
    let shift = rdiv(-b, ri(3))?;
    let pp = rsub(cc, rdiv(rmul(b, b)?, ri(3))?)?;
    let qq = radd(rsub(rdiv(rmul(ri(2), rmul(b, rmul(b, b)?)?)?, ri(27))?, rdiv(rmul(b, cc)?, ri(3))?)?, d)?;
    let disc = radd(rdiv(rmul(qq, qq)?, ri(4))?, rdiv(rmul(pp, rmul(pp, pp)?)?, ri(27))?)?;
    let half_q = rdiv(-qq, ri(2))?;
    let sh = shift.to_f64();
    let shift_l = shift.to_latex();
    if disc.num > 0 {
        let (k, m) = sqrt_rat(disc)?;
        let a_l = surd(half_q, k, m);
        let b_l = surd(half_q, -k, m);
        let u = surd_value(half_q, k, m).cbrt();
        let v = surd_value(half_q, -k, m).cbrt();
        let (ul, vl) = if m == 1 {
            // √Δ rational: both radicands are rational, so write ∛r reduced (∛0 = 0, ∛8 = 2).
            let (ra, rb) = (radd(half_q, k)?, rsub(half_q, k)?);
            (cbrt_rat_latex(ra)?, cbrt_rat_latex(rb)?)
        } else {
            (format!("\\sqrt[3]{{{a_l}}}"), format!("\\sqrt[3]{{{b_l}}}"))
        };
        let sum = plus(&ul, &vl);
        let diff = plus(&ul, &negate_simple(&vl));
        if m == 1 {
            let real = plus(&shift_l, &sum);
            let re = sh - (u + v) / 2.0;
            let im = 3f64.sqrt() / 2.0 * (u - v);
            let half = |t: &str| if t.contains(" + ") || t.contains(" - ") { format!("\\frac{{1}}{{2}}\\left({t}\\right)") } else { format!("\\frac{{{t}}}{{2}}") };
            let base = plus(&shift_l, &negate_simple(&half(&sum)));
            let imag = if diff.contains(" + ") || diff.contains(" - ") {
                format!("\\frac{{\\sqrt{{3}}}}{{2}}\\left({diff}\\right) i")
            } else {
                format!("\\frac{{\\sqrt{{3}}\\,{}}}{{2}} i", diff.trim_start_matches('-'))
            };
            let (pos, neg) = if diff.starts_with('-') { (format!("-{imag}"), imag.clone()) } else { (imag.clone(), format!("-{imag}")) };
            return Some(vec![
                Root { z: (sh + u + v, 0.0), latex: real, parts: None },
                Root { z: (re, im), latex: plus(&base, &pos), parts: None },
                Root { z: (re, -im), latex: plus(&base, &neg), parts: None },
            ]);
        }
        let real = plus(&shift_l, &plus(&ul, &vl));
        let re = sh - (u + v) / 2.0;
        let im = 3f64.sqrt() / 2.0 * (u - v);
        let base = plus(&shift_l, &format!("-\\frac{{1}}{{2}}\\left({}\\right)", plus(&ul, &vl)));
        let imag = format!("\\frac{{\\sqrt{{3}}}}{{2}}\\left({ul} - {vl}\\right) i");
        Some(vec![
            Root { z: (sh + u + v, 0.0), latex: real, parts: None },
            Root { z: (re, im), latex: plus(&base, &imag), parts: None },
            Root { z: (re, -im), latex: plus(&base, &format!("-{imag}")), parts: None },
        ])
    } else if disc.num < 0 {
        // t = 2√(−p/3) cos(⅓ arccos((3q/2p)√(−3/p)) − 2πk/3)
        let (k1, m1) = sqrt_rat(rdiv(-pp, ri(3))?)?;
        let amp = surd_term(rmul(ri(2), k1)?, m1);
        let (k2, m2) = sqrt_rat(rdiv(ri(-3), pp)?)?;
        let arg_c = rmul(rdiv(rmul(ri(3), qq)?, rmul(ri(2), pp)?)?, k2)?;
        let arg = surd_term(arg_c, m2);
        let theta = (arg_c.to_f64() * (m2 as f64).sqrt()).clamp(-1.0, 1.0).acos();
        let rho = 2.0 * k1.to_f64() * (m1 as f64).sqrt();
        let mut out = Vec::new();
        // arccos of a table value: θ = rπ, roots 2ρ cos((r − 2k)π/3).
        let table = [(1.0, (0, 1)), (3f64.sqrt() / 2.0, (1, 6)), (2f64.sqrt() / 2.0, (1, 4)), (0.5, (1, 3)), (0.0, (1, 2)), (-0.5, (2, 3)), (-(2f64.sqrt()) / 2.0, (3, 4)), (-(3f64.sqrt()) / 2.0, (5, 6)), (-1.0, (1, 1))];
        let argv = arg_c.to_f64() * (m2 as f64).sqrt();
        if let Some((_, (n, d))) = table.iter().find(|(v, _)| (v - argv).abs() < 1e-12) {
            for j in 0..3i128 {
                // angle = (n/d − 2j)/3 · π, reduced into [0, 2π)
                let mut ang = rdiv(rsub(Rational::new(*n, *d)?, ri(2 * j))?, ri(3))?;
                while ang.num < 0 {
                    ang = radd(ang, ri(2))?;
                }
                if ang.num > ang.den {
                    ang = rsub(ri(2), ang)?; // cos(2π − φ) = cos φ
                }
                let v = sh + rho * (ang.to_f64() * std::f64::consts::PI).cos();
                let pi = if ang.num == 0 { "0".to_string() } else {
                    let top = if ang.num == 1 { "\\pi".to_string() } else { format!("{}\\pi", ang.num) };
                    if ang.den == 1 { top } else { format!("\\frac{{{top}}}{{{}}}", ang.den) }
                };
                let body = format!("{amp}\\cos\\left({pi}\\right)");
                out.push(Root { z: (v, 0.0), latex: plus(&shift_l, &body), parts: None });
            }
            return Some(out);
        }
        for (j, off) in ["", " - \\frac{2\\pi}{3}", " - \\frac{4\\pi}{3}"].iter().enumerate() {
            let v = sh + rho * (theta / 3.0 - 2.0 * std::f64::consts::PI * j as f64 / 3.0).cos();
            let body = format!("{amp}\\cos\\left(\\frac{{1}}{{3}}\\arccos\\left({arg}\\right){off}\\right)");
            out.push(Root { z: (v, 0.0), latex: plus(&shift_l, &body), parts: None });
        }
        Some(out)
    } else {
        None
    }
}

/// Ferrari via a rational root of the resolvent cubic; biquadratics directly.
fn quartic_roots(p: &UniPoly) -> Option<Vec<Root>> {
    let c = normalized(p)?;
    let (a3, a2, a1, a0) = (c[3], c[2], c[1], c[0]);
    let shift = rdiv(-a3, ri(4))?;
    let a3_2 = rmul(a3, a3)?;
    let pp = rsub(a2, rdiv(rmul(ri(3), a3_2)?, ri(8))?)?;
    let qq = radd(rsub(rdiv(rmul(a3_2, a3)?, ri(8))?, rdiv(rmul(a3, a2)?, ri(2))?)?, a1)?;
    let rr = radd(
        radd(rsub(rdiv(rmul(ri(-3), rmul(a3_2, a3_2)?)?, ri(256))?, ri(0))?, rdiv(rmul(a2, a3_2)?, ri(16))?)?,
        rsub(a0, rdiv(rmul(a3, a1)?, ri(4))?)?,
    )?;
    let sh = shift.to_f64();
    let shift_l = shift.to_latex();
    let mut out = Vec::new();
    if qq.num == 0 {
        // y⁴ + p y² + r: y² = z, z from a quadratic.
        let zs = quadratic_roots(&UniPoly::from_coeffs(vec![rr, pp, ri(1)]))?;
        if zs.iter().any(|z| z.z.1 != 0.0) {
            // z = −p/2 ± iw with |z| = √r: y = ±u ± iv, u = √(2√r − p)/2, v = √(2√r + p)/2.
            let (k, m) = sqrt_rat(rr)?;
            let two_k = rmul(ri(2), k)?;
            let part = |c: Rational| -> Option<(String, f64)> {
                let v = surd_value(c, two_k, m).sqrt() / 2.0;
                if m == 1 {
                    let (ks, ms) = sqrt_rat(radd(c, two_k)?)?;
                    return Some((surd_term(rdiv(ks, ri(2))?, ms), v));
                }
                Some((format!("\\frac{{{}}}{{2}}", sqrt_surd(c, two_k, m)), v))
            };
            let ((ul, u), (vl, v)) = (part(-pp)?, part(pp)?);
            for (su, sv) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let re = plus(&shift_l, &if su > 0.0 { ul.clone() } else { format!("-{ul}") });
                let im = if sv > 0.0 { format!("{vl}\\,i") } else { format!("-{vl}\\,i") };
                out.push(Root { z: (sh + su * u, sv * v), latex: plus(&re, &im), parts: None });
            }
            return Some(out);
        }
        for z in zs {
            let (inner, val, imaginary) =
                if z.z.0 >= 0.0 { (z.latex.clone(), z.z.0.sqrt(), false) } else { (negate_latex(&z.latex), (-z.z.0).sqrt(), true) };
            let rad = match z.parts {
                Some((a, b, m)) if !imaginary => denest(a, b, m).map(|d| if d.contains(' ') { format!("\\left({d}\\right)") } else { d }),
                Some((a, b, m)) => denest(-a, -b, m).map(|d| if d.contains(' ') { format!("\\left({d}\\right)") } else { d }),
                None => None,
            }
            .unwrap_or_else(|| format!("\\sqrt{{{inner}}}"));
            for sign in [1.0, -1.0] {
                let s = if sign > 0.0 { "" } else { "-" };
                let rad = if sign > 0.0 { rad.strip_prefix("\\left(").and_then(|r| r.strip_suffix("\\right)")).unwrap_or(&rad).to_string() } else { rad.clone() };
                let (zv, l) = if imaginary { ((sh, sign * val), format!("{s}{rad}\\,i")) } else { ((sh + sign * val, 0.0), format!("{s}{rad}")) };
                out.push(Root { z: zv, latex: plus(&shift_l, &l), parts: None });
            }
        }
        return Some(out);
    }
    // 8m³ + 8p m² + (2p² − 8r) m − q² = 0, need a rational m > 0.
    let resolvent = UniPoly::from_coeffs(vec![
        -rmul(qq, qq)?,
        rsub(rmul(ri(2), rmul(pp, pp)?)?, rmul(ri(8), rr)?)?,
        rmul(ri(8), pp)?,
        ri(8),
    ]);
    let m = resolvent.rational_roots().into_iter().find(|m| m.num > 0)?;
    let (ks, ms) = sqrt_rat(rmul(ri(2), m)?)?;
    if ms == 1 {
        return None; // factors over ℚ: handled by factorization
    }
    let alpha = rsub(rmul(ri(-2), pp)?, rmul(ri(2), m)?)?;
    let qm = rmul(rdiv(qq, m)?, ks)?;
    for outer in [1i128, -1] {
        // y² ∓ s y + …: y = (±s ± √(α ∓ (q/m)s))/2
        let s_coef = rmul(ks, ri(outer))?;
        let beta = rmul(qm, ri(-outer))?;
        let inner_v = surd_value(alpha, beta, ms);
        let s_l = surd_term(s_coef, ms);
        let s_v = s_coef.to_f64() * (ms as f64).sqrt();
        let (rad_l, rad_v, imaginary) = if inner_v >= 0.0 {
            (sqrt_surd(alpha, beta, ms), inner_v.sqrt(), false)
        } else {
            (sqrt_surd(-alpha, -beta, ms), (-inner_v).sqrt(), true)
        };
        let rad_l = if rad_l.starts_with("\\sqrt") { rad_l } else { format!("\\left({rad_l}\\right)") };
        for sign in [1.0, -1.0] {
            let op = if sign > 0.0 { "+" } else { "-" };
            let (z, rad) = if imaginary {
                ((sh + s_v / 2.0, sign * rad_v / 2.0), format!("{op} {rad_l}\\,i"))
            } else {
                ((sh + (s_v + sign * rad_v) / 2.0, 0.0), format!("{op} {rad_l}"))
            };
            let latex = plus(&shift_l, &format!("\\frac{{{s_l} {rad}}}{{2}}"));
            out.push(Root { z, latex, parts: None });
        }
    }
    Some(out)
}

fn negate_latex(s: &str) -> String {
    // Only used on `a + b√m` / `a - b√m` / single-term strings produced above.
    let t = s.trim();
    let flipped: String = {
        let mut out = String::new();
        let body = t.strip_prefix('-').map(|r| r.to_string()).unwrap_or_else(|| format!("-{t}"));
        for (i, part) in body.split(" + ").enumerate() {
            if i > 0 {
                out.push_str(" - ");
            }
            out.push_str(&part.replace(" - ", " + "));
        }
        out
    };
    flipped
}

/// All roots of a rational polynomial in closed form (factor, then degree ≤ 4 formulas).
/// Returns `None` when some irreducible factor has degree > 4 or has no formula here.
pub fn solve_polynomial_exact(p: &UniPoly, var: &str) -> Option<String> {
    let mut roots = verified_roots(p)?;
    let key = |r: &Root| ((r.z.1 != 0.0) as u8, (r.z.0 * 1e9).round() as i64, (r.z.1.abs() * 1e9).round() as i64, (r.z.1 < 0.0) as u8);
    roots.sort_by_key(key);
    roots.dedup_by(|a, b| (a.z.0 - b.z.0).abs() < 1e-12 && (a.z.1 - b.z.1).abs() < 1e-12);
    let exact_rational = |l: &str| !l.contains('\\') || l.starts_with("\\frac{") && !l.contains("sqrt");
    let items: Vec<String> = roots
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let name = if roots.len() == 1 { var.to_string() } else { format!("{var}_{{{}}}", i + 1) };
            if exact_rational(&r.latex) || r.latex.len() < 40 && !r.latex.contains("sqrt[3]") && !r.latex.contains("arccos") {
                format!("{name} = {}", r.latex)
            } else {
                format!("{name} = {} \\approx {}", r.latex, approx(r.z))
            }
        })
        .collect();
    Some(items.join(",\\quad "))
}

/// Every root of `p` with multiplicity, in closed form (LaTeX) with its numeric value
/// `(re, im)`, sorted by real then imaginary part. `None` if a factor has degree > 4.
pub fn polynomial_roots_exact(p: &UniPoly) -> Option<Vec<(String, (f64, f64))>> {
    let fac = factor_poly(p)?;
    let mut out = Vec::new();
    for (f, mult) in &fac.factors {
        for r in verified_roots(f)? {
            for _ in 0..*mult {
                out.push((r.latex.clone(), r.z));
            }
        }
    }
    out.sort_by(|a, b| a.1.0.total_cmp(&b.1.0).then(a.1.1.total_cmp(&b.1.1)));
    Some(out)
}

/// Distinct roots of the irreducible factors of `p`, each checked by substitution.
fn verified_roots(p: &UniPoly) -> Option<Vec<Root>> {
    let fac = factor_poly(p)?;
    let mut roots: Vec<Root> = Vec::new();
    for (f, _) in &fac.factors {
        let rs = match f.degree() {
            1 => vec![{
                let r = rdiv(-f.coeffs[0], f.coeffs[1])?;
                Root { z: (r.to_f64(), 0.0), latex: r.to_latex(), parts: None }
            }],
            2 => quadratic_roots(f)?,
            3 => cubic_roots(f)?,
            4 => quartic_roots(f)?,
            _ => return None,
        };
        // Verify every root by substitution.
        let scale: f64 = f.coeffs.iter().map(|c| c.to_f64().abs()).sum::<f64>().max(1.0);
        for r in &rs {
            let v = ceval(f, r.z);
            if (v.0 * v.0 + v.1 * v.1).sqrt() > 1e-7 * scale * (1.0 + r.z.0.abs() + r.z.1.abs()).powi(f.degree() as i32) {
                return None;
            }
        }
        roots.extend(rs);
    }
    Some(roots)
}

/// Whether the closed-form path improves on simple rational-root + quadratic handling.
pub fn needs_closed_form(p: &UniPoly) -> bool {
    factor_poly(p).is_some_and(|f| f.factors.iter().any(|(g, _)| g.degree() >= 3) || f.factors.iter().filter(|(g, _)| g.degree() == 2).count() >= 2)
}
