//! `Aⁿ` with a symbolic exponent and `e^{tA}` for rational matrices.
//!
//! The entries of `(sI − A)⁻¹` are rational functions with the characteristic polynomial as
//! denominator. Their inverse Laplace transform is `e^{tA}`, and the inverse z-transform of
//! `z (zI − A)⁻¹` is `Aⁿ`. Both are compared with a direct numerical evaluation.
use std::collections::HashMap;

use crate::ast::{MathList, Node};
use crate::build::{add, call, div, mul, n, neg, pow, sub, v};
use crate::cas::{Expr, eval, expr_to_latex, simplify};
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::{Rational, eval_exact_rational};

type Rows = Vec<Vec<Rational>>;
const OVERFLOW: &str = "Kesin hesap çok büyüdü";

fn product(a: &Rows, b: &Rows) -> Option<Rows> {
    let cell = |row: &Vec<Rational>, j: usize| {
        row.iter().zip(b).try_fold(Rational::from_int(0), |sum, (x, other)| sum + (*x * other[j])?)
    };
    a.iter().map(|row| (0..b[0].len()).map(|j| cell(row, j)).collect()).collect()
}

/// Entries of `adj(sI − A)` as polynomials in `s`, and `det(sI − A)` (Faddeev–LeVerrier).
fn resolvent(a: &Rows) -> Option<(Vec<Vec<UniPoly>>, UniPoly)> {
    let size = a.len();
    let mut coefficients = vec![Rational::from_int(1)];
    let mut m: Rows = (0..size).map(|i| (0..size).map(|j| Rational::from_int(i128::from(i == j))).collect()).collect();
    let mut layers = vec![m.clone()];
    for k in 1..=size {
        let am = product(a, &m)?;
        let trace = (0..size).try_fold(Rational::from_int(0), |s, i| s + am[i][i])?;
        let c = -((trace / Rational::from_int(k as i128))?);
        coefficients.push(c);
        m = am;
        for (i, row) in m.iter_mut().enumerate() {
            row[i] = (row[i] + c)?;
        }
        if k < size {
            layers.push(m.clone());
        }
    }
    coefficients.reverse();
    layers.reverse();
    let entries = (0..size)
        .map(|i| (0..size).map(|j| UniPoly::from_coeffs(layers.iter().map(|layer| layer[i][j]).collect())).collect())
        .collect();
    Some((entries, UniPoly::from_coeffs(coefficients)))
}

#[derive(Clone, Copy, PartialEq)]
enum Kind<'a> {
    Power(&'a str),
    Exponential(&'a str),
}

/// `r^n` or `e^{rt}`.
fn mode(root: Expr, kind: Kind) -> Expr {
    match kind {
        Kind::Power(k) => pow(root, v(k)),
        Kind::Exponential(t) => pow(v("e"), simplify(&mul(root, v(t)))),
    }
}

/// Contribution of a factor with two irrational real roots `a ± b√d`: `Σ p(r)/g'(r) · mode(r)`.
fn conjugate_pair(p: &UniPoly, g: &UniPoly, kind: Kind) -> Option<Expr> {
    let [c, h, a] = [0, 1, 2].map(|i| g.coeffs[i]);
    let q = |num: i128| Rational::from_int(num);
    let disc = ((h * h)? - (q(4) * (a * c)?)?)?;
    if disc.num <= 0 {
        return None;
    }
    let (outside, d) = crate::number_theory::square_part(disc.num.checked_mul(disc.den)?);
    let two_a = (q(2) * a)?;
    let (ra, rb) = (((-h) / two_a)?, (Rational::new(outside, disc.den)? / two_a)?);
    // p(r) = p0 + p1 r modulo g, g'(r) = 2a b√d
    let at = |i: usize| p.coeffs.get(i).copied().unwrap_or(q(0));
    let (u, w) = ((at(0) + (at(1) * ra)?)?, (at(1) * rb)?);
    let slope = (two_a * rb)?;
    let (alpha, beta) = ((w / slope)?, (u / (slope * q(d))?)?);
    let surd = |x: Rational, y: Rational| {
        let root = call("sqrt", n(d as f64));
        let term = simplify(&mul(rational_to_expr(y.abs().unwrap_or(y)), root));
        match (x.is_zero(), y.is_zero(), y.num < 0) {
            (_, true, _) => rational_to_expr(x),
            (true, _, false) => term,
            (true, _, true) => neg(term),
            (_, _, false) => add(rational_to_expr(x), term),
            (_, _, true) => sub(rational_to_expr(x), term),
        }
    };
    Some(add(
        mul(surd(alpha, beta), mode(surd(ra, rb), kind)),
        mul(surd(alpha, -beta), mode(surd(ra, -rb), kind)),
    ))
}

struct Closed {
    rows: Vec<Vec<Expr>>,
    /// Smallest exponent for which the power formula holds.
    from: i32,
    rounded: bool,
}

/// Entries of the resolvent split into partial fractions, each sent back through its transform.
fn transform(a: &Rows, kind: Kind) -> Result<Closed, String> {
    let (entries, det) = resolvent(a).ok_or(OVERFLOW)?;
    let factors = crate::algebra::factor_poly(&det).ok_or(OVERFLOW)?.factors;
    let mut closed = Closed { rows: Vec::new(), from: 0, rounded: false };
    for row in &entries {
        let mut out = Vec::new();
        for p in row {
            let mut total = n(0.0);
            for (g, m) in &factors {
                let own = g.pow(*m).ok_or(OVERFLOW)?;
                let (others, _) = det.div_rem(&own).ok_or(OVERFLOW)?;
                // p/(own·others) = part/own + …, part = p·others⁻¹ mod own
                let (unit, inverse, _) = others.extended_gcd(&own).ok_or(OVERFLOW)?;
                let scale = (Rational::from_int(1) / unit.leading_coeff()).ok_or(OVERFLOW)?;
                let part = p.mul(&inverse).and_then(|x| x.scale(scale)).and_then(|x| x.div_rem(&own)).ok_or(OVERFLOW)?.1;
                if part.is_zero() {
                    continue;
                }
                if let Kind::Power(_) = kind
                    && g.degree() == 1
                    && g.coeffs[0].is_zero()
                {
                    // Powers of a nilpotent block vanish from its size on.
                    closed.from = closed.from.max(*m as i32);
                    continue;
                }
                let pair = if g.degree() == 2 && *m == 1 { conjugate_pair(&part, g, kind) } else { None };
                let term = match pair {
                    Some(e) => e,
                    None => {
                        let common = part.gcd(&own).ok_or(OVERFLOW)?;
                        let (top, _) = part.div_rem(&common).ok_or(OVERFLOW)?;
                        let (bottom, _) = own.div_rem(&common).ok_or(OVERFLOW)?;
                        closed.rounded |= g.degree() > 2 || (g.degree() == 2 && !crate::solve_exact::real_roots(g).is_empty());
                        match kind {
                            Kind::Exponential(t) => crate::transforms::inverse_laplace(&div(top.to_expr("s"), bottom.to_expr("s")), "s", t)?,
                            Kind::Power(k) => {
                                let top = top.mul(&UniPoly::var()).ok_or(OVERFLOW)?;
                                crate::transforms::inverse_z_transform(&div(top.to_expr("z"), bottom.to_expr("z")), "z", k)?
                            }
                        }
                    }
                };
                total = if total == n(0.0) { term } else { add(total, term) };
            }
            out.push(crate::tidy::tidy(&simplify(&total)));
        }
        closed.rows.push(out);
    }
    Ok(closed)
}

fn check(result: &[Vec<Expr>], var: &str, at: f64, expected: &[Vec<f64>]) -> Result<(), String> {
    let env = HashMap::from([(var.to_string(), at)]);
    let size = expected.iter().flatten().fold(1.0, |m: f64, x| m.max(x.abs()));
    for (row, want) in result.iter().zip(expected) {
        for (e, w) in row.iter().zip(want) {
            let got = eval(e, &env).map_err(|e| format!("Sembolik matris fonksiyonu denetlenemedi: {e}"))?;
            if (got - w).abs() > 1e-8 * size {
                return Err(format!("Sembolik matris fonksiyonu sağlamadan geçmedi ({var}={at}): {got} ≠ {w}"));
            }
        }
    }
    Ok(())
}

fn floats(a: &Rows) -> Vec<Vec<f64>> {
    a.iter().map(|r| r.iter().map(|x| x.to_f64()).collect()).collect()
}

fn times(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    a.iter().map(|row| (0..b.len()).map(|j| row.iter().zip(b).map(|(x, r)| x * r[j]).sum()).collect()).collect()
}

fn square(a: &Rows) -> Result<(), String> {
    if a.is_empty() || a.iter().any(|r| r.len() != a.len()) {
        return Err("Matris fonksiyonu kare matris gerektirir".into());
    }
    Ok(())
}

/// `e^{tA}`.
fn exponential(a: &[Vec<Rational>], t: &str) -> Result<Closed, String> {
    let a = a.to_vec();
    square(&a)?;
    let result = transform(&a, Kind::Exponential(t))?;
    // Scaled Taylor series at t = 0.6
    let f = floats(&a);
    let norm = f.iter().map(|r| r.iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max) * 0.6;
    let halvings = norm.log2().ceil().max(0.0) as i32 + 2;
    let small: Vec<Vec<f64>> = f.iter().map(|r| r.iter().map(|x| x * 0.6 / 2f64.powi(halvings)).collect()).collect();
    let identity: Vec<Vec<f64>> = (0..f.len()).map(|i| (0..f.len()).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    let (mut sum, mut term) = (identity.clone(), identity);
    for k in 1..24 {
        term = times(&term, &small);
        term.iter_mut().flatten().for_each(|x| *x /= f64::from(k));
        sum.iter_mut().flatten().zip(term.iter().flatten()).for_each(|(s, x)| *s += x);
    }
    for _ in 0..halvings {
        sum = times(&sum, &sum);
    }
    check(&result.rows, t, 0.6, &sum)?;
    Ok(result)
}

/// `Aⁿ` for integers `n ≥ from`.
fn power(a: &[Vec<Rational>], exponent: &str) -> Result<Closed, String> {
    let a = a.to_vec();
    square(&a)?;
    let result = transform(&a, Kind::Power(exponent))?;
    let f = floats(&a);
    let mut current: Vec<Vec<f64>> = (0..f.len()).map(|i| (0..f.len()).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    for k in 0..=result.from + 7 {
        if k >= result.from {
            check(&result.rows, exponent, f64::from(k), &current)?;
        }
        current = times(&current, &f);
    }
    Ok(result)
}

fn matrix_of(list: &MathList) -> Option<Result<Rows, String>> {
    match &list.nodes[..] {
        [Node::Matrix { rows, .. }] => Some(
            rows.iter()
                .map(|r| {
                    r.iter()
                        .map(|cell| {
                            let e = crate::cas::mathlist_to_expr(cell)?;
                            eval_exact_rational(&e, &HashMap::new())
                                .ok_or_else(|| "Sembolik matris fonksiyonu yalnızca kesirli sayılardan oluşan matrisler için desteklenir".to_string())
                        })
                        .collect()
                })
                .collect(),
        ),
        [Node::Delimiter { body, .. }] => matrix_of(body),
        _ => None,
    }
}

/// `A^{n}` and `e^{tA}` written in LaTeX. `None` when the input is neither.
pub fn evaluate_latex(source: &str) -> Option<Result<String, String>> {
    let list = crate::parser::parse_auto(source);
    let [Node::Script { base, sup: Some(sup), sub: None }] = &list.nodes[..] else { return None };
    let result = if let Some(rows) = matrix_of(base) {
        let Expr::Var(name) = crate::cas::mathlist_to_expr(sup).ok()? else { return None };
        // `A^T` is the transpose.
        if name == "T" || name == "e" {
            return None;
        }
        rows.and_then(|a| power(&a, &name)).map(|r| {
            let note = format!(",\\quad {name} \\in \\mathbb{{Z}},\\; {name} \\ge {}", r.from);
            (r.rows, note, r.rounded)
        })
    } else {
        if !matches!(crate::cas::mathlist_to_expr(base), Ok(Expr::Var(e)) if e == "e") {
            return None;
        }
        let k = sup.nodes.iter().position(|node| matches!(node, Node::Matrix { .. }))?;
        let rows = matrix_of(&MathList { nodes: vec![sup.nodes[k].clone()] })?;
        let mut rest = sup.nodes.clone();
        rest.remove(k);
        let minus = matches!(rest.first(), Some(Node::Symbol { latex, .. }) if latex == "-");
        if minus {
            rest.remove(0);
        }
        rest.retain(|node| !matches!(node, Node::Symbol { latex, .. } if matches!(latex.trim(), "\\cdot" | "*" | "\\times" | "\\," | "")));
        let factor = if rest.is_empty() { None } else { Some(crate::cas::mathlist_to_expr(&MathList { nodes: rest }).ok()?) };
        rows.and_then(|a| {
            let at = |t: &str| exponential(&a, t);
            let replace = |rows: &Closed, by: &Expr| {
                rows.rows.iter().map(|r| r.iter().map(|e| crate::tidy::tidy(&simplify(&crate::calculus::substitute(e, "t", by)))).collect()).collect()
            };
            let closed = at("t")?;
            let rounded = closed.rounded;
            let rows: Vec<Vec<Expr>> = match factor {
                None => replace(&closed, &n(if minus { -1.0 } else { 1.0 })),
                Some(Expr::Var(t)) if !minus => at(&t)?.rows,
                Some(e) => replace(&closed, &if minus { neg(e) } else { e }),
            };
            Ok((rows, String::new(), rounded))
        })
    };
    Some(result.map(|(rows, mut note, rounded)| {
        if rounded {
            note.push_str("\\quad\\text{(katsayılar yuvarlanmış)}");
        }
        let rows: Vec<String> = rows.iter().map(|r| r.iter().map(expr_to_latex).collect::<Vec<_>>().join(" & ")).collect();
        format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}{note}", rows.join(" \\\\ "))
    }))
}
