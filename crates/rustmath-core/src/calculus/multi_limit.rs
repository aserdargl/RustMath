//! Limits of functions of several variables, `lim_{(x,y)→(a,b)} f(x,y)`.
//!
//! * Limit laws and a reduction to one variable (`f = g(xy)`, `f = g(x²+y²)`) come first.
//! * Two paths with different limits prove that the limit does not exist; both paths are named.
//! * Otherwise the common path limit `L` is accepted only when the largest `|f − L|` found on
//!   shrinking spheres (including points extremely close to the axes and refined maxima) goes
//!   to zero. When that cannot be established the result is an error, never a guess.

use std::collections::{BTreeSet, HashMap};

use super::{LimitPoint, LimitResult, substitute_many, symbolic_limit_exact};
use crate::cas::{Expr, collect_vars, eval, expr_to_latex, simplify};

fn num(v: f64) -> Expr {
    Expr::Num(v)
}

fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}

fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}

fn pow(a: Expr, k: f64) -> Expr {
    Expr::Pow(Box::new(a), Box::new(num(k)))
}

fn mentions(e: &Expr, vars: &[String]) -> bool {
    let mut free = BTreeSet::new();
    collect_vars(e, &mut free);
    vars.iter().any(|v| free.contains(v))
}

fn value(e: &LimitResult) -> Option<f64> {
    match e {
        LimitResult::Finite(v) => Some(*v),
        LimitResult::Symbolic(e) => eval(e, &HashMap::new()).ok().filter(|v| v.is_finite()),
        LimitResult::PosInfinity => Some(f64::INFINITY),
        LimitResult::NegInfinity => Some(f64::NEG_INFINITY),
        LimitResult::Undefined(_) => None,
    }
}

fn same(a: f64, b: f64) -> bool {
    a == b || (a - b).abs() <= 1e-7 * (1.0 + a.abs().max(b.abs()))
}

/// Limit of `expr` as `vars → point` (all coordinates finite).
pub fn multivariable_limit(expr: &Expr, vars: &[String], point: &[f64]) -> LimitResult {
    if vars.len() != point.len() || vars.is_empty() {
        return LimitResult::Undefined("Limit noktasının boyutu değişken sayısına eşit olmalı".into());
    }
    if vars.iter().collect::<BTreeSet<_>>().len() != vars.len() {
        return LimitResult::Undefined("Limit değişkenleri farklı olmalı".into());
    }
    if vars.len() == 1 {
        return symbolic_limit_exact(expr, &vars[0], LimitPoint::Finite(point[0]));
    }
    let mut free = BTreeSet::new();
    collect_vars(expr, &mut free);
    if let Some(other) = free.iter().find(|v| !vars.contains(v) && !matches!(v.as_str(), "e" | "pi" | "π")) {
        return LimitResult::Undefined(format!("Çok değişkenli limitte `{other}` parametresi desteklenmiyor"));
    }
    if point.iter().any(|p| !p.is_finite()) {
        return LimitResult::Undefined("Çok değişkenli limit yalnızca sonlu noktalarda hesaplanır".into());
    }
    // Move the point to the origin.
    let shifted: Vec<Expr> = vars
        .iter()
        .zip(point)
        .map(|(v, &p)| if p == 0.0 { Expr::Var(v.clone()) } else { add(num(p), Expr::Var(v.clone())) })
        .collect();
    let binds: Vec<(&str, &Expr)> = vars.iter().map(String::as_str).zip(&shifted).collect();
    at_origin(&substitute_many(expr, &binds), vars)
}

fn at_origin(f: &Expr, vars: &[String]) -> LimitResult {
    if !mentions(f, vars) {
        return LimitResult::Symbolic(simplify(f));
    }
    if let Some(r) = by_laws(f, vars) {
        return r;
    }
    if let Some(r) = single_combination(f, vars) {
        return r;
    }
    by_paths(f, vars)
}

/// Sum, product, quotient and continuous-function laws when every part has a finite limit.
fn by_laws(f: &Expr, vars: &[String]) -> Option<LimitResult> {
    let part = |e: &Expr| -> Option<Expr> {
        if let Expr::Var(v) = e
            && vars.contains(v)
        {
            return Some(num(0.0));
        }
        if !mentions(e, vars) {
            return Some(e.clone());
        }
        match by_laws(e, vars).or_else(|| single_combination(e, vars))? {
            LimitResult::Finite(v) => Some(num(v)),
            LimitResult::Symbolic(e) => Some(e),
            _ => None,
        }
    };
    let number = |e: &Expr| eval(e, &HashMap::new()).ok().filter(|v| v.is_finite());
    let combined = match f {
        Expr::Var(_) => part(f)?,
        Expr::Neg(a) => Expr::Neg(Box::new(part(a)?)),
        Expr::Add(a, b) => add(part(a)?, part(b)?),
        Expr::Sub(a, b) => Expr::Sub(Box::new(part(a)?), Box::new(part(b)?)),
        Expr::Mul(a, b) => mul(part(a)?, part(b)?),
        Expr::Div(a, b) => {
            let (a, b) = (part(a)?, part(b)?);
            if number(&b)?.abs() < 1e-12 {
                return None;
            }
            Expr::Div(Box::new(a), Box::new(b))
        }
        Expr::Pow(a, b) if !mentions(b, vars) => {
            let (a, k) = (part(a)?, number(b)?);
            let base = number(&a)?;
            if !(base > 1e-12 || k >= 0.0 && k.fract() == 0.0) {
                return None;
            }
            Expr::Pow(Box::new(a), b.clone())
        }
        Expr::Abs(a) => Expr::Abs(Box::new(part(a)?)),
        Expr::Call(name, a) => {
            let inner = part(a)?;
            let v = number(&inner)?;
            let continuous = match name.as_str() {
                "sin" | "cos" | "exp" | "sinh" | "cosh" | "tanh" | "arctan" | "atan" | "erf" => true,
                "ln" | "log" | "sqrt" => v > 1e-12,
                "tan" | "sec" => v.cos().abs() > 1e-9,
                _ => false,
            };
            if !continuous {
                return None;
            }
            Expr::Call(name.clone(), Box::new(inner))
        }
        _ => return None,
    };
    number(&combined)?;
    Some(LimitResult::Symbolic(simplify(&combined)))
}

/// `f = g(u)` for one combination `u` that tends to 0: a limit in one variable.
fn single_combination(f: &Expr, vars: &[String]) -> Option<LimitResult> {
    let t = "τ_lim".to_string();
    let squares = vars.iter().map(|v| pow(Expr::Var(v.clone()), 2.0)).reduce(add)?;
    let product = vars.iter().map(|v| Expr::Var(v.clone())).reduce(mul)?;
    let mut candidates = vec![(squares, true), (product, false)];
    let mut inner = Vec::new();
    arguments(f, vars, &mut inner);
    candidates.extend(inner.into_iter().map(|e| (e, false)));
    for (u, positive) in candidates {
        let at_zero: HashMap<String, f64> = vars.iter().map(|v| (v.clone(), 0.0)).collect();
        // Only polynomials: they are continuous, open near the origin and take no gap values.
        let Some(p) = crate::poly::MultiPoly::from_expr(&u) else { continue };
        if !eval(&u, &at_zero).is_ok_and(|v| v == 0.0) {
            continue;
        }
        let g = replace(f, &p, &Expr::Var(t.clone()));
        if mentions(&g, vars) {
            continue;
        }
        let sign = if positive { 1 } else { sign_near_origin(&u, vars)? };
        let point = match sign {
            1 => LimitPoint::Right(0.0),
            -1 => LimitPoint::Left(0.0),
            _ => LimitPoint::Finite(0.0),
        };
        return Some(symbolic_limit_exact(&g, &t, point));
    }
    None
}

/// 1 / −1 when `u` keeps one sign near the origin, 0 when it takes both.
fn sign_near_origin(u: &Expr, vars: &[String]) -> Option<i32> {
    let (mut pos, mut neg) = (false, false);
    for d in directions(vars.len(), 40) {
        let env = vars.iter().cloned().zip(d.iter().map(|c| c * 1e-2)).collect();
        let v = eval(u, &env).ok()?;
        pos |= v > 0.0;
        neg |= v < 0.0;
    }
    Some(pos as i32 - neg as i32)
}

fn arguments(e: &Expr, vars: &[String], out: &mut Vec<Expr>) {
    if let Expr::Call(_, a) | Expr::Abs(a) = e
        && vars.iter().all(|v| mentions(a, std::slice::from_ref(v)))
        && !out.contains(a)
    {
        out.push((**a).clone());
    }
    e.map_children(&mut |c| {
        arguments(c, vars, out);
        c.clone()
    });
}

fn replace(e: &Expr, target: &crate::poly::MultiPoly, by: &Expr) -> Expr {
    if let Some(p) = crate::poly::MultiPoly::from_expr(e)
        && let Some(k) = multiple(&p, target)
    {
        return if k == 1.0 { by.clone() } else { mul(num(k), by.clone()) };
    }
    // `x²y²` is the square of `xy`.
    if let Some(p) = crate::poly::MultiPoly::from_expr(e)
        && let ([(m, c)], [(n, _)]) = (p.terms.iter().collect::<Vec<_>>().as_slice(), target.terms.iter().collect::<Vec<_>>().as_slice())
        && let Some(k) = m.values().next().copied()
        && n.values().all(|&d| d == 1)
        && m.keys().eq(n.keys())
        && m.values().all(|&d| d == k)
        && *target.terms.values().next().expect("one term") == crate::rational::Rational::from_int(1)
    {
        return mul(num(c.to_f64()), pow(by.clone(), k as f64));
    }
    e.map_children(&mut |c| replace(c, target, by))
}

/// `p = k·q` for a constant `k ≠ 0`.
fn multiple(p: &crate::poly::MultiPoly, q: &crate::poly::MultiPoly) -> Option<f64> {
    if p.terms.len() != q.terms.len() || p.terms.is_empty() {
        return None;
    }
    let mut ratio = None;
    for (m, c) in &p.terms {
        let r = c.to_f64() / q.terms.get(m)?.to_f64();
        if ratio.is_some_and(|x: f64| (x - r).abs() > 1e-15 * x.abs()) {
            return None;
        }
        ratio = Some(r);
    }
    ratio
}

/// Unit directions; for two variables with extra angles exponentially close to both axes.
fn directions(n: usize, count: usize) -> Vec<Vec<f64>> {
    if n == 2 {
        let mut angles: Vec<f64> = (0..count).map(|i| (i as f64 + 0.37) * std::f64::consts::TAU / count as f64).collect();
        for quarter in 0..4 {
            let base = quarter as f64 * std::f64::consts::FRAC_PI_2;
            angles.push(base);
            for k in 1..=count / 2 {
                let eps = 0.5 * 10f64.powf(-12.0 * k as f64 / (count / 2) as f64);
                angles.extend([base + eps, base - eps]);
            }
        }
        // Exact zero components on the axes matter (x = 0 is a path of its own).
        return angles
            .into_iter()
            .map(|a| [a.cos(), a.sin()].iter().map(|c| if c.abs() < 1e-15 { 0.0 } else { *c }).collect())
            .collect();
    }
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut rand = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count * 40)
        .map(|_| {
            // Components of very different size cover the neighbourhoods of the axes and planes.
            let v: Vec<f64> = (0..n)
                .map(|_| {
                    let size = if rand() < 0.5 { 1.0 } else { 10f64.powf(-8.0 * rand()) };
                    size * (2.0 * rand() - 1.0)
                })
                .collect();
            let norm = v.iter().map(|c| c * c).sum::<f64>().sqrt().max(1e-300);
            v.into_iter().map(|c| c / norm).collect()
        })
        .collect()
}

/// Paths through the origin, each as expressions in `t → 0⁺`.
fn paths(n: usize) -> Vec<Vec<Expr>> {
    let t = || Expr::Var("t".into());
    let mono = |c: f64, k: f64| match (c, k) {
        (0.0, _) => num(0.0),
        (1.0, 1.0) => t(),
        (_, 1.0) => mul(num(c), t()),
        (1.0, _) => pow(t(), k),
        _ => mul(num(c), pow(t(), k)),
    };
    let mut out = Vec::new();
    if n == 2 {
        for (a, b) in [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, 0.0), (0.0, -1.0), (-1.0, -1.0), (-1.0, 1.0), (1.0, 2.0), (2.0, 1.0)] {
            out.push(vec![mono(a, 1.0), mono(b, 1.0)]);
        }
        for k in [2.0, 3.0, 4.0] {
            for c in [1.0, -1.0, 2.0] {
                out.push(vec![mono(1.0, 1.0), mono(c, k)]);
                out.push(vec![mono(c, k), mono(1.0, 1.0)]);
            }
        }
        out.push(vec![mono(1.0, 2.0), mono(1.0, 3.0)]);
        out.push(vec![mono(1.0, 3.0), mono(1.0, 2.0)]);
        return out;
    }
    for i in 0..n {
        out.push((0..n).map(|j| mono((i == j) as u8 as f64, 1.0)).collect());
        out.push((0..n).map(|j| mono((i != j) as u8 as f64, 1.0)).collect());
        out.push((0..n).map(|j| mono(1.0, if i == j { 2.0 } else { 1.0 })).collect());
        out.push((0..n).map(|j| mono(1.0, if i == j { 1.0 } else { 2.0 })).collect());
        out.push((0..n).map(|j| mono(if i == j { -1.0 } else { 1.0 }, 1.0)).collect());
    }
    out.push(vec![mono(1.0, 1.0); n]);
    out
}

fn path_text(vars: &[String], path: &[Expr]) -> String {
    let xs: Vec<String> = path.iter().map(expr_to_latex).collect();
    format!("({}) = ({})", vars.join(", "), xs.join(", "))
}

fn by_paths(f: &Expr, vars: &[String]) -> LimitResult {
    let mut seen: Option<(LimitResult, f64, String)> = None;
    for path in paths(vars.len()) {
        let binds: Vec<(&str, &Expr)> = vars.iter().map(String::as_str).zip(&path).collect();
        let g = simplify(&substitute_many(f, &binds));
        // A path on which f is undefined (it lies outside the domain) says nothing.
        let defined = [1e-2, 3e-3, 1e-3].iter().all(|&t| eval(&g, &HashMap::from([("t".to_string(), t)])).is_ok_and(|v| v.is_finite()));
        if !defined {
            continue;
        }
        let r = symbolic_limit_exact(&g, "t", LimitPoint::Right(0.0));
        let Some(v) = value(&r) else { continue };
        match &seen {
            Some((_, w, first)) if !same(v, *w) => {
                return LimitResult::Undefined(format!(
                    "Limit mevcut değil: {first} yolunda {}, {} yolunda {}",
                    show(*w),
                    path_text(vars, &path),
                    show(v)
                ));
            }
            Some(_) => {}
            None => seen = Some((r, v, path_text(vars, &path))),
        }
    }
    let Some((result, limit, _)) = seen else {
        return LimitResult::Undefined("Çok değişkenli limit hesaplanamadı".into());
    };
    if decays(f, vars, limit) {
        result
    } else {
        LimitResult::Undefined(format!(
            "Çok değişkenli limit doğrulanamadı: denenen yollar {} veriyor, ama bütün yönlerde yakınsama gösterilemedi",
            show(limit)
        ))
    }
}

fn show(v: f64) -> String {
    if v == f64::INFINITY {
        "+∞".into()
    } else if v == f64::NEG_INFINITY {
        "−∞".into()
    } else {
        crate::complex::format_real_precise(v)
    }
}

/// Does the largest deviation from `limit` on spheres of radius r go to zero with r?
fn decays(f: &Expr, vars: &[String], limit: f64) -> bool {
    let deviation = |p: &[f64]| -> Option<f64> {
        let at = |scale: f64| {
            let env = vars.iter().cloned().zip(p.iter().enumerate().map(|(i, c)| if i == 0 { c * scale } else { *c })).collect();
            eval(f, &env).ok().filter(|v| v.is_finite())
        };
        let v = at(1.0)?;
        let d = if limit.is_infinite() { if v * limit.signum() > 0.0 { 1.0 / v.abs() } else { f64::INFINITY } } else { (v - limit).abs() };
        // Rounding noise: the value must not react to a 1e-13 relative change of the input.
        let w = at(1.0 + 1e-13)?;
        let noise = if limit.is_infinite() { 0.0 } else { (v - w).abs() };
        (noise <= 0.05 * d.max(1e-12)).then_some(d)
    };
    let base = directions(vars.len(), 160);
    let radii = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4];
    let mut sizes = Vec::new();
    for r in radii {
        let mut points: Vec<(f64, Vec<f64>)> =
            base.iter().filter_map(|d| deviation(&d.iter().map(|c| c * r).collect::<Vec<_>>()).map(|v| (v, d.clone()))).collect();
        if points.len() < base.len() / 8 {
            return false;
        }
        points.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut worst = points[0].0;
        // Climb from the largest samples: shrinking multiplicative and additive steps.
        for (mut v, mut d) in points.into_iter().take(12) {
            let mut step = 0.3;
            for _ in 0..60 {
                let mut better = false;
                for i in 0..d.len() {
                    for trial in [d[i] * (1.0 + step), d[i] * (1.0 - step), d[i] + step * 0.1, d[i] - step * 0.1] {
                        let mut e = d.clone();
                        e[i] = trial;
                        let norm = e.iter().map(|c| c * c).sum::<f64>().sqrt();
                        if norm == 0.0 {
                            continue;
                        }
                        e.iter_mut().for_each(|c| *c /= norm);
                        if let Some(w) = deviation(&e.iter().map(|c| c * r).collect::<Vec<_>>())
                            && w > v
                        {
                            (v, d, better) = (w, e, true);
                        }
                    }
                }
                if !better {
                    step *= 0.5;
                }
            }
            worst = worst.max(v);
        }
        sizes.push(worst);
    }
    let last = sizes[sizes.len() - 1];
    last < 1e-9 || last < 0.1 && sizes.windows(3).all(|w| w[2] < 0.75 * w[0] || w[2] < 1e-9)
}
