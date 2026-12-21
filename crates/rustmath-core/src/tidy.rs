//! Presentation clean-up for results (`--to diff`, `--to integrate`, `--to simplify`):
//! products are flattened into `coefficient · Π base^exponent`, numeric factors folded, powers
//! of the same base combined (`e^{a} e^{b} = e^{a+b}`, `(e^{x})^{2} = e^{2x}`), nested
//! fractions collapsed, `sin/cos = tan`, `2 sin u cos u = sin 2u`, `ln(e^{u}) = u`. Rewrites
//! never enlarge the domain: a variable factor that was divided by is not cancelled away.
//!
//! [`tidy`] only returns the rewritten form when it agrees numerically with the input at
//! several sample points; otherwise the input is returned unchanged.

use std::collections::{BTreeSet, HashMap};

use crate::cas::{Expr, eval, simplify};
use crate::rational::Rational;

fn num(v: f64) -> Expr {
    Expr::Num(v)
}

fn is_e(e: &Expr) -> bool {
    matches!(e, Expr::Var(v) if v == "e")
}

fn as_num(e: &Expr) -> Option<f64> {
    match e {
        Expr::Num(v) => Some(*v),
        Expr::Neg(a) => as_num(a).map(|v| -v),
        _ => None,
    }
}

fn snap(v: f64) -> Option<Rational> {
    for den in 1..=1000_i128 {
        let n = (v * den as f64).round();
        if (v * den as f64 - n).abs() < 1e-12 * (1.0 + v.abs()) && n.abs() < 1e15 {
            return Rational::new(n as i128, den);
        }
    }
    None
}

/// (base, exponent) of a factor; `exp(u)` and `e^{u}` share base `e`.
fn base_exp(e: Expr) -> (Expr, Expr) {
    match e {
        Expr::Call(f, u) if f == "exp" => (Expr::Var("e".into()), *u),
        Expr::Call(f, u) if f == "sqrt" => (*u, num(0.5)),
        Expr::Pow(b, k) => {
            // (b^m)^n = b^{mn} for e-bases, and for integer exponents.
            let (inner_b, inner_k) = base_exp(*b);
            let combine = is_e(&inner_b)
                || (as_num(&inner_k).is_some_and(|m| m.fract() == 0.0 && m > 0.0) && as_num(&k).is_some_and(|n| n.fract() == 0.0 && n > 0.0));
            if combine && !matches!(inner_k, Expr::Num(v) if v == 1.0) {
                (inner_b, mul_exponents(&inner_k, &k))
            } else if matches!(inner_k, Expr::Num(v) if v == 1.0) {
                (inner_b, *k)
            } else {
                (Expr::Pow(Box::new(rebuild_power(inner_b, inner_k)), k.clone()), num(1.0))
            }
        }
        other => (other, num(1.0)),
    }
}

fn mul_exponents(a: &Expr, b: &Expr) -> Expr {
    match (as_num(a), as_num(b)) {
        (Some(x), Some(y)) => num(x * y),
        _ => simplify(&Expr::Mul(Box::new(b.clone()), Box::new(a.clone()))),
    }
}

fn add_exponents(a: &Expr, b: &Expr) -> Expr {
    match (as_num(a), as_num(b)) {
        (Some(x), Some(y)) => num(x + y),
        _ => simplify(&Expr::Add(Box::new(a.clone()), Box::new(b.clone()))),
    }
}

fn rebuild_power(base: Expr, k: Expr) -> Expr {
    match as_num(&k) {
        Some(1.0) => base,
        Some(0.5) if !is_e(&base) => Expr::Call("sqrt".into(), Box::new(base)),
        _ => Expr::Pow(Box::new(base), Box::new(k)),
    }
}

/// Flatten a product/quotient into (coefficient, factors with exponents).
fn factors(e: &Expr, sign: f64, coef: &mut f64, out: &mut Vec<(Expr, Expr)>) {
    match e {
        Expr::Mul(a, b) => {
            factors(a, sign, coef, out);
            factors(b, sign, coef, out);
        }
        Expr::Div(a, b) => {
            factors(a, sign, coef, out);
            factors(b, -sign, coef, out);
        }
        Expr::Neg(a) => {
            *coef = -*coef;
            factors(a, sign, coef, out);
        }
        Expr::Num(v) => {
            *coef = if sign > 0.0 { *coef * v } else { *coef / v };
        }
        other => {
            let (b, k) = base_exp(other.clone());
            let k = if sign > 0.0 { k } else { mul_exponents(&k, &num(-1.0)) };
            out.push((b, k));
        }
    }
}

fn product(e: &Expr) -> Expr {
    let mut coef = 1.0;
    let mut fs: Vec<(Expr, Expr)> = Vec::new();
    factors(e, 1.0, &mut coef, &mut fs);
    // Combine equal bases.
    let mut merged: Vec<(Expr, Expr)> = Vec::new();
    let mut divided: Vec<Expr> = Vec::new();
    for (b, k) in fs {
        if as_num(&k).is_some_and(|v| v < 0.0) || as_num(&k).is_some_and(|v| v.fract() != 0.0) {
            divided.push(b.clone());
        }
        if let Some(slot) = merged.iter_mut().find(|(mb, _)| *mb == b) {
            slot.1 = add_exponents(&slot.1, &k);
        } else {
            merged.push((b, k));
        }
    }
    // Keep the domain: a variable base that was divided by (or under a root) must not cancel
    // away completely (`x/x` stays, `x·x²/x⁴ = 1/x` is fine).
    if merged.iter().any(|(b, k)| as_num(k) == Some(0.0) && divided.contains(b) && !vars_of(b).is_empty()) {
        return e.clone();
    }
    // tan: sin u / cos u
    let mut i = 0;
    while i < merged.len() {
        if let (Expr::Call(f, u), Some(ks)) = (&merged[i].0, as_num(&merged[i].1))
            && f == "sin"
            && let Some(j) = merged.iter().position(|(b, k)| matches!(b, Expr::Call(g, w) if g == "cos" && w == u) && as_num(k) == Some(-ks))
        {
            merged[i] = (Expr::Call("tan".into(), u.clone()), num(ks));
            merged.remove(j);
            continue;
        }
        i += 1;
    }
    // 2 sin u cos u = sin 2u
    if coef.abs() >= 2.0
        && let Some(i) = merged.iter().position(|(b, k)| matches!(b, Expr::Call(f, _) if f == "sin") && as_num(k) == Some(1.0))
        && let Expr::Call(_, u) = merged[i].0.clone()
        && let Some(j) = merged.iter().position(|(b, k)| matches!(b, Expr::Call(g, w) if g == "cos" && *w == u) && as_num(k) == Some(1.0))
    {
        let doubled = simplify(&Expr::Mul(Box::new(num(2.0)), u.clone()));
        merged[i] = (Expr::Call("sin".into(), Box::new(doubled)), num(1.0));
        merged.remove(j);
        coef /= 2.0;
    }
    merged.retain(|(_, k)| as_num(k) != Some(0.0));
    if coef == 0.0 {
        return num(0.0);
    }
    let (top, bottom): (Vec<_>, Vec<_>) = merged.into_iter().partition(|(_, k)| as_num(k).is_none_or(|v| v > 0.0));
    let join = |items: Vec<Expr>| -> Option<Expr> { items.into_iter().reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b))) };
    let top: Vec<Expr> = top.into_iter().map(|(b, k)| rebuild_power(b, k)).collect();
    let bottom: Vec<Expr> = bottom.into_iter().map(|(b, k)| rebuild_power(b, mul_exponents(&k, &num(-1.0)))).collect();
    let (sign, mag) = if coef < 0.0 { (-1.0, -coef) } else { (1.0, coef) };
    let (cn, cd) = match snap(mag) {
        Some(r) => (r.num as f64, r.den as f64),
        None => (mag, 1.0),
    };
    let mut numer = join(top);
    if cn != 1.0 || numer.is_none() {
        numer = Some(match numer {
            None => num(cn),
            Some(n) => Expr::Mul(Box::new(num(cn)), Box::new(n)),
        });
    }
    let mut denom = join(bottom);
    if cd != 1.0 {
        denom = Some(match denom {
            None => num(cd),
            Some(d) => Expr::Mul(Box::new(num(cd)), Box::new(d)),
        });
    }
    let body = match denom {
        None => numer.unwrap_or(num(1.0)),
        Some(d) => Expr::Div(Box::new(numer.unwrap_or(num(1.0))), Box::new(d)),
    };
    if sign < 0.0 { Expr::Neg(Box::new(body)) } else { body }
}

fn vars_of(e: &Expr) -> BTreeSet<String> {
    let mut v = BTreeSet::new();
    crate::cas::collect_vars(e, &mut v);
    v.remove("e");
    v.remove("π");
    v.remove("pi");
    v
}

fn rewrite(e: &Expr) -> Expr {
    let r = |x: &Expr| Box::new(rewrite(x));
    let e = match e {
        Expr::Add(a, b) => Expr::Add(r(a), r(b)),
        Expr::Sub(a, b) => Expr::Sub(r(a), r(b)),
        Expr::Neg(a) => Expr::Neg(r(a)),
        Expr::Mul(a, b) => Expr::Mul(r(a), r(b)),
        Expr::Div(a, b) => Expr::Div(r(a), r(b)),
        Expr::Pow(a, b) => Expr::Pow(r(a), r(b)),
        Expr::Call(f, a) => Expr::Call(f.clone(), r(a)),
        Expr::Abs(a) => Expr::Abs(r(a)),
        other => other.clone(),
    };
    match &e {
        Expr::Call(f, u) if f == "ln" => {
            let (b, k) = base_exp((**u).clone());
            if is_e(&b) { k } else { e }
        }
        Expr::Mul(..) | Expr::Div(..) | Expr::Pow(..) | Expr::Neg(..) => {
            product(&e)
        }
        Expr::Add(a, b) => match (as_num(b), b.as_ref()) {
            (_, Expr::Neg(inner)) => Expr::Sub(a.clone(), inner.clone()),
            _ => e,
        },
        Expr::Sub(a, b) => match b.as_ref() {
            Expr::Neg(inner) => Expr::Add(a.clone(), inner.clone()),
            _ => e,
        },
        _ => e,
    }
}

fn agrees(a: &Expr, b: &Expr) -> bool {
    let vars: Vec<String> = vars_of(a).union(&vars_of(b)).cloned().collect();
    let samples = [0.37, 1.13, 2.71, 0.61, 1.9, 3.3];
    let mut compared = 0;
    for (i, _) in samples.iter().enumerate() {
        let env: HashMap<String, f64> =
            vars.iter().enumerate().map(|(j, v)| (v.clone(), samples[(i + j) % samples.len()] + 0.11 * j as f64)).collect();
        match (eval(a, &env), eval(b, &env)) {
            (Ok(x), Ok(y)) if x.is_finite() && y.is_finite() => {
                if (x - y).abs() > 1e-9 * (1.0 + x.abs()) {
                    return false;
                }
                compared += 1;
            }
            (Ok(x), Err(_)) if x.is_finite() => return false,
            _ => {}
        }
    }
    compared >= 3
}

/// Textbook presentation of `e`; returns `e` unchanged if the rewrite cannot be verified.
pub fn tidy(e: &Expr) -> Expr {
    let mut cur = simplify(e);
    for _ in 0..3 {
        let next = rewrite(&cur);
        if next == cur {
            break;
        }
        cur = next;
    }
    if agrees(e, &cur) { cur } else { simplify(e) }
}
