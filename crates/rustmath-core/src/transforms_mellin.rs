//! Mellin and Hankel transforms.
//!
//! * `M{f}(s) = ∫₀^∞ x^{s−1} f(x) dx`, returned with its fundamental strip `a < Re s < b`.
//! * `H_ν{f}(k) = ∫₀^∞ f(r) J_ν(kr) r dr`, `k > 0`.
//!
//! Both work term by term from a table with the scaling, power and shift rules. A sum is only
//! transformed when the strips of its terms overlap.

use std::collections::HashMap;

use crate::cas::{Expr, collect_vars, eval, simplify};
use crate::poly::UniPoly;

fn n(v: f64) -> Expr {
    crate::calculus::nice_number(v)
}
fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}
fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}
fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}
fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
fn pow(a: Expr, b: Expr) -> Expr {
    Expr::Pow(Box::new(a), Box::new(b))
}
fn call(f: &str, a: Expr) -> Expr {
    Expr::Call(f.into(), Box::new(a))
}
fn gamma(a: Expr) -> Expr {
    call("gamma", a)
}
fn pi() -> Expr {
    Expr::Var("π".into())
}
fn has(e: &Expr, v: &str) -> bool {
    let mut s = std::collections::BTreeSet::new();
    collect_vars(e, &mut s);
    s.contains(v)
}
fn constant(e: &Expr) -> Option<f64> {
    eval(e, &HashMap::new()).ok().filter(|v| v.is_finite())
}

/// Constant, power of `x`, and remaining factors with exponents.
type Factors = (f64, f64, Vec<(Expr, f64)>);

/// `c · x^p · Π rest`: the factors of `e`, powers of `x` collected.
fn split(e: &Expr, x: &str) -> Option<Factors> {
    fn walk(e: &Expr, x: &str, k: f64, c: &mut f64, p: &mut f64, rest: &mut Vec<(Expr, f64)>) -> Option<()> {
        match e {
            _ if !has(e, x) => *c *= constant(e)?.powf(k),
            Expr::Var(_) => *p += k,
            Expr::Neg(a) if k.fract() == 0.0 => {
                *c *= (-1f64).powf(k);
                walk(a, x, k, c, p, rest)?;
            }
            Expr::Mul(a, b) => {
                walk(a, x, k, c, p, rest)?;
                walk(b, x, k, c, p, rest)?;
            }
            Expr::Div(a, b) => {
                walk(a, x, k, c, p, rest)?;
                walk(b, x, -k, c, p, rest)?;
            }
            Expr::Pow(a, b) if !has(b, x) => walk(a, x, k * constant(b)?, c, p, rest)?,
            Expr::Call(f, a) if f == "sqrt" => walk(a, x, k / 2.0, c, p, rest)?,
            Expr::Pow(b, a) if matches!(b.as_ref(), Expr::Var(v) if v == "e") => rest.push((call("exp", (**a).clone()), k)),
            other => rest.push((other.clone(), k)),
        }
        Some(())
    }
    let (mut c, mut p, mut rest) = (1.0, 0.0, Vec::new());
    walk(e, x, 1.0, &mut c, &mut p, &mut rest)?;
    c.is_finite().then_some((c, p, rest))
}

fn terms(e: &Expr, sign: f64, out: &mut Vec<(Expr, f64)>) {
    match e {
        Expr::Add(a, b) => {
            terms(a, sign, out);
            terms(b, sign, out);
        }
        Expr::Sub(a, b) => {
            terms(a, sign, out);
            terms(b, -sign, out);
        }
        Expr::Neg(a) => terms(a, -sign, out),
        _ => out.push((e.clone(), sign)),
    }
}

/// `e = b·x^k` (`k` a non-zero integer or half-integer).
fn monomial(e: &Expr, x: &str) -> Option<(f64, f64)> {
    let (c, p, rest) = split(e, x)?;
    (rest.is_empty() && p != 0.0).then_some((c, p))
}

/// Mellin transform and the strip `(a, b)` in which the integral converges.
#[derive(Debug, Clone)]
pub struct Mellin {
    pub transform: Expr,
    pub strip: (f64, f64),
}

type Kernel = (Box<dyn Fn(Expr) -> Expr>, (f64, f64));

pub fn mellin(f: &Expr, x: &str, s: &str) -> Result<Mellin, String> {
    crate::calculus::big_stack(move || {
        let mut parts = Vec::new();
        terms(f, 1.0, &mut parts);
        let mut whole: Option<Expr> = None;
        let mut strip = (f64::NEG_INFINITY, f64::INFINITY);
        for (term, sign) in parts {
            let (e, (a, b)) = mellin_term(&term, x, &Expr::Var(s.into()))
                .or_else(|| mellin_term(&simplify(&term), x, &Expr::Var(s.into())))
                .ok_or_else(|| format!("`{}` için Mellin dönüşümü tabloda yok", crate::cas::expr_to_latex(&term)))?;
            strip = (strip.0.max(a), strip.1.min(b));
            let e = if sign < 0.0 { Expr::Neg(Box::new(e)) } else { e };
            whole = Some(match whole {
                Some(w) => add(w, e),
                None => e,
            });
        }
        if strip.0 >= strip.1 {
            return Err("Mellin dönüşümü yok: terimlerin yakınsama şeritleri kesişmiyor".into());
        }
        let transform = simplify(&whole.ok_or("Boş ifade")?);
        Ok(Mellin { transform, strip })
    })
}

fn mellin_term(term: &Expr, x: &str, s: &Expr) -> Option<(Expr, (f64, f64))> {
    let (c, p, rest) = split(term, x)?;
    let [(g, k)] = rest.as_slice() else { return None };
    // g(b x^q)^k with transform G(σ): M{c x^p g(b x^q)}(s) = c/|q| · b^{−σ} G(σ), σ = (s + p)/q
    let (scale, b, q, (kernel, (lo, hi))) = mellin_kernel(g, *k, x)?;
    if b <= 0.0 {
        return None;
    }
    let sigma = simplify(&div(add(s.clone(), n(p)), n(q)));
    let mut out = kernel(sigma.clone());
    if b != 1.0 {
        out = div(out, pow(n(b), sigma));
    }
    let c = c * scale / q.abs();
    if c != 1.0 {
        out = mul(n(c), out);
    }
    let ends = (lo * q - p, hi * q - p);
    Some((out, (ends.0.min(ends.1), ends.0.max(ends.1))))
}

/// `g(x)^k = scale · G(b x^q)`; returns the transform of `G` and its strip.
fn mellin_kernel(g: &Expr, k: f64, x: &str) -> Option<(f64, f64, f64, Kernel)> {
    const INF: f64 = f64::INFINITY;
    let half = |a: Expr| div(a, n(2.0));
    let sin_pi = |a: Expr| call("sin", mul(pi(), a));
    // binomial (a + b x^q)^{k}, k < 0
    if let Expr::Add(u, v) | Expr::Sub(u, v) = g {
        let minus = matches!(g, Expr::Sub(..));
        let (a, m) = match (constant(u).filter(|_| !has(u, x)), constant(v).filter(|_| !has(v, x))) {
            (Some(a), _) => (a, monomial(v, x).map(|(b, q)| (if minus { -b } else { b }, q))),
            (_, Some(a)) => (if minus { -a } else { a }, monomial(u, x)),
            _ => return None,
        };
        if let Some((b, q)) = m {
            if a <= 0.0 || b <= 0.0 || k >= 0.0 {
                return None;
            }
            let p = -k;
            let kernel: Box<dyn Fn(Expr) -> Expr> = if p == 1.0 {
                Box::new(move |s| div(pi(), sin_pi(s)))
            } else {
                Box::new(move |s| div(mul(gamma(s.clone()), gamma(sub(n(p), s))), gamma(n(p))))
            };
            return Some((a.powf(k), b / a, q, (kernel, (0.0, p))));
        }
        // 1/(e^{bx} ∓ 1)
        let (e, one) = if has(u, x) { (u, constant(v)? * if minus { -1.0 } else { 1.0 }) } else { return None };
        let arg = match e.as_ref() {
            Expr::Call(f, a) if f == "exp" => a,
            Expr::Pow(b, a) if matches!(b.as_ref(), Expr::Var(v) if v == "e") => a,
            _ => return None,
        };
        let (b, q) = monomial(arg, x)?;
        if k != -1.0 || one.abs() != 1.0 {
            return None;
        }
        let kernel: Kernel = if one < 0.0 {
            (Box::new(|s| mul(gamma(s.clone()), call("zeta", s))), (1.0, INF))
        } else {
            (Box::new(|s| mul(sub(n(1.0), pow(n(2.0), sub(n(1.0), s.clone()))), mul(gamma(s.clone()), call("zeta", s)))), (0.0, INF))
        };
        return Some((1.0, b, q, kernel));
    }
    if let Expr::CallMulti(name, args) = g
        && let [order, arg] = args.as_slice()
        && k == 1.0
    {
        let nu = constant(order)?;
        let (b, q) = monomial(arg, x)?;
        let kernel: Kernel = match name.as_str() {
            "bessel_j" => (
                Box::new(move |s| {
                    div(mul(pow(n(2.0), sub(s.clone(), n(1.0))), gamma(half(add(s.clone(), n(nu))))), gamma(add(n(1.0 + nu / 2.0), Expr::Neg(Box::new(half(s))))))
                }),
                (-nu, 1.5),
            ),
            "bessel_k" => (
                Box::new(move |s| {
                    mul(pow(n(2.0), sub(s.clone(), n(2.0))), mul(gamma(half(sub(s.clone(), n(nu)))), gamma(half(add(s, n(nu))))))
                }),
                (nu.abs(), INF),
            ),
            _ => return None,
        };
        return Some((1.0, b, q, kernel));
    }
    let Expr::Call(name, arg) = g else { return None };
    if name == "exp" {
        let (b, q) = monomial(arg, x)?;
        return Some((1.0, -b * k, q, (Box::new(gamma), (0.0, INF))));
    }
    if k != 1.0 {
        return None;
    }
    if name == "ln" {
        // ln(1 + b x^q)
        let p = UniPoly::from_expr(arg, x)?;
        let c: Vec<f64> = p.coeffs.iter().map(|c| c.to_f64()).collect();
        let q = c.len() - 1;
        if q == 0 || c[0] != 1.0 || c[1..q].iter().any(|v| *v != 0.0) {
            return None;
        }
        return Some((1.0, c[q], q as f64, (Box::new(move |s| div(pi(), mul(s.clone(), sin_pi(s)))), (-1.0, 0.0))));
    }
    if name == "heaviside" {
        // H(a − x)
        let p = UniPoly::from_expr(arg, x)?;
        let c: Vec<f64> = p.coeffs.iter().map(|c| c.to_f64()).collect();
        return match c.as_slice() {
            [a, b] if *a > 0.0 && *b < 0.0 => Some((1.0, -b / a, 1.0, (Box::new(|s| div(n(1.0), s)), (0.0, INF)))),
            _ => None,
        };
    }
    let (b, q) = monomial(arg, x)?;
    let kernel: Kernel = match name.as_str() {
        "sin" => (Box::new(move |s| mul(gamma(s.clone()), call("sin", half(mul(pi(), s))))), (-1.0, 1.0)),
        "cos" => (Box::new(move |s| mul(gamma(s.clone()), call("cos", half(mul(pi(), s))))), (0.0, 1.0)),
        "arctan" | "atan" => (Box::new(move |s| div(Expr::Neg(Box::new(pi())), mul(mul(n(2.0), s.clone()), call("cos", half(mul(pi(), s)))))), (-1.0, 0.0)),
        "erfc" => (Box::new(move |s| div(gamma(half(add(s.clone(), n(1.0)))), mul(call("sqrt", pi()), s))), (0.0, INF)),
        _ => return None,
    };
    let odd = matches!(name.as_str(), "sin" | "arctan" | "atan");
    let sign = if b < 0.0 && odd { -1.0 } else { 1.0 };
    let b = if b < 0.0 && name != "erfc" { -b } else { b };
    Some((sign, b, q, kernel))
}

/// Hankel transform of order `nu ≥ 0`.
pub fn hankel(f: &Expr, r: &str, k: &str, nu: f64) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if nu < 0.0 || !nu.is_finite() {
            return Err("Hankel dönüşümünün mertebesi negatif olmayan sayı olmalı".into());
        }
        let mut parts = Vec::new();
        terms(f, 1.0, &mut parts);
        let mut whole: Option<Expr> = None;
        for (term, sign) in parts {
            let e = hankel_term(&term, r, &Expr::Var(k.into()), nu)
                .or_else(|| hankel_term(&simplify(&term), r, &Expr::Var(k.into()), nu))
                .ok_or_else(|| format!("`{}` için {} mertebeli Hankel dönüşümü tabloda yok", crate::cas::expr_to_latex(&term), nu))?;
            let e = if sign < 0.0 { Expr::Neg(Box::new(e)) } else { e };
            whole = Some(match whole {
                Some(w) => add(w, e),
                None => e,
            });
        }
        Ok(simplify(&whole.ok_or("Boş ifade")?))
    })
}

fn hankel_term(term: &Expr, r: &str, k: &Expr, nu: f64) -> Option<Expr> {
    let (c, p, rest) = split(term, r)?;
    let sq = |e: Expr| pow(e, n(2.0));
    let bessel = |name: &str, order: f64, a: Expr| Expr::CallMulti(name.into(), vec![n(order), a]);
    let out = match rest.as_slice() {
        // r^p, −ν−2 < p < −1/2
        [] if p > -nu - 2.0 && p < -0.5 => {
            let front = 2f64.powf(p + 1.0) * crate::special::gamma((nu + p) / 2.0 + 1.0).ok()?;
            let below = (nu - p) / 2.0;
            div(n(front / crate::special::gamma(below).ok()?), pow(k.clone(), n(p + 2.0)))
        }
        [(Expr::Call(f, arg), e)] if f == "exp" => {
            let (b, q) = monomial(arg, r)?;
            let a = -b * e;
            if a <= 0.0 {
                return None;
            }
            let root = || add(sq(k.clone()), n(a * a));
            if q == 2.0 && p == nu {
                // r^ν e^{−a r²}
                div(mul(pow(k.clone(), n(nu)), call("exp", div(Expr::Neg(Box::new(sq(k.clone()))), n(4.0 * a)))), n((2.0 * a).powf(nu + 1.0)))
            } else if q == 2.0 && p == nu + 2.0 {
                // −d/da of the previous line
                let g = div(mul(pow(k.clone(), n(nu)), call("exp", div(Expr::Neg(Box::new(sq(k.clone()))), n(4.0 * a)))), n((2.0 * a).powf(nu + 1.0)));
                mul(g, sub(n((nu + 1.0) / a), div(sq(k.clone()), n(4.0 * a * a))))
            } else if q == 1.0 && p == -1.0 {
                // e^{−ar}/r
                let s = call("sqrt", root());
                div(pow(div(sub(s.clone(), n(a)), k.clone()), n(nu)), s)
            } else if q == 1.0 && p == nu {
                // r^ν e^{−ar} = 2a(2k)^ν Γ(ν+3/2) / (√π (k²+a²)^{ν+3/2})
                let c = 2.0 * a * 2f64.powf(nu) * crate::special::gamma(nu + 1.5).ok()? / std::f64::consts::PI.sqrt();
                div(mul(n(c), pow(k.clone(), n(nu))), pow(root(), n(nu + 1.5)))
            } else {
                return None;
            }
        }
        [(Expr::Call(f, arg), e)] if f == "heaviside" && *e == 1.0 && p == nu => {
            // r^ν H(a − r)
            let poly = UniPoly::from_expr(arg, r)?;
            let c: Vec<f64> = poly.coeffs.iter().map(|c| c.to_f64()).collect();
            let [a, b] = c.as_slice() else { return None };
            if !(*a > 0.0 && *b < 0.0) {
                return None;
            }
            let a = -a / b;
            div(mul(n(a.powf(nu + 1.0)), bessel("bessel_j", nu + 1.0, mul(n(a), k.clone()))), k.clone())
        }
        [(sum @ Expr::Add(..), e)] => {
            // (r² + a²)^{−1}, (r² + a²)^{−1/2}, (r² + a²)^{−3/2}
            let poly = UniPoly::from_expr(sum, r)?;
            let c: Vec<f64> = poly.coeffs.iter().map(|c| c.to_f64()).collect();
            let [a2, 0.0, lead] = c.as_slice() else { return None };
            if *a2 <= 0.0 || *lead <= 0.0 || p != nu {
                return None;
            }
            let a = (a2 / lead).sqrt();
            let front = lead.powf(*e);
            let ak = mul(n(a), k.clone());
            // r^ν (r²+a²)^{−μ−1} → a^{ν−μ} k^μ K_{ν−μ}(ak) / (2^μ Γ(μ+1)), −1 < ν < 2μ + 3/2
            let mu = -e - 1.0;
            if nu >= 2.0 * mu + 1.5 || mu <= -1.0 {
                return None;
            }
            if mu == -0.5 && nu == 0.0 {
                mul(n(front), div(call("exp", Expr::Neg(Box::new(ak))), k.clone()))
            } else {
                let c = front * a.powf(nu - mu) / (2f64.powf(mu) * crate::special::gamma(mu + 1.0).ok()?);
                mul(mul(n(c), pow(k.clone(), n(mu))), bessel("bessel_k", (nu - mu).abs(), ak))
            }
        }
        _ => return None,
    };
    Some(if c == 1.0 { out } else { mul(n(c), out) })
}
