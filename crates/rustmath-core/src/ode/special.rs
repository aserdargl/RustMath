//! Second-order ODEs solved by special functions or reduction of order:
//!
//! * Airy `y'' = (a x + b) y` → `C₁ Ai(t) + C₂ Bi(t)`, `t = ∛a (x + b/a)`;
//! * Bessel `x² y'' + x y' + (±α² x² − ν²) y = 0` → `J_ν, Y_ν` (or `I_ν, K_ν`) of `α x`;
//! * Legendre `(1 − x²) y'' − 2x y' + n(n+1) y = 0` → `P_n`, `Q_n` (integer `n ≤ 30`);
//! * `F(x, y', y'') = 0` (no `y`): first-order ODE for `p = y'`, then integrate;
//! * `F(y, y', y'') = 0` (no `x`): `y'' = p dp/dy`, then the separable `y' = p(y)`;
//! * Riccati `y' = q₀ + q₁ y + q₂ y²` (constant `q₂`) → `u'' − q₁ u' + q₂ q₀ u = 0`, `y = −u'/(q₂ u)`.
//!
//! Every candidate is checked by substitution in [`super::finalize_explicit_candidate`].

use std::collections::HashMap;

use super::{OdeSolution, dsolve, finalize_explicit_candidate, has_any_func_or_deriv};
use crate::calculus::{substitute, symbolic_integrate};
use crate::cas::{Expr, canonical_deriv_var, differentiate, eval, simplify};
use crate::poly::UniPoly;
use crate::rational::Rational;

fn at(e: &Expr, var: &str, x: f64) -> Option<f64> {
    eval(e, &HashMap::from([(var.to_string(), x)])).ok().filter(|v| v.is_finite())
}

fn num(v: f64) -> Expr {
    super::nice_f64_to_expr(v)
}

fn var(name: &str) -> Expr {
    Expr::Var(name.into())
}

fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}

fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}

fn call2(f: &str, a: Expr, b: Expr) -> Expr {
    Expr::CallMulti(f.into(), vec![a, b])
}

/// `[a₀(x), a₁(x), a₂(x)]` of a homogeneous linear second-order residual.
pub(super) fn linear_coeffs(residual: &Expr, func: &str, x: &str) -> Option<Vec<Expr>> {
    let mut coeffs = Vec::new();
    for k in 0..=2 {
        let yk = canonical_deriv_var(func, k);
        let a = simplify(&differentiate(residual, &yk).ok()?);
        if has_any_func_or_deriv(&a, func) {
            return None;
        }
        coeffs.push(a);
    }
    // Linear and homogeneous: R = Σ a_k y^{(k)} at random values.
    for (xv, vals) in [(0.37, [0.3, -1.1, 0.7]), (1.71, [-0.4, 0.9, 2.3]), (2.9, [1.3, 0.2, -0.6])] {
        let mut env = HashMap::from([(x.to_string(), xv)]);
        for (k, v) in vals.iter().enumerate() {
            env.insert(canonical_deriv_var(func, k), *v);
        }
        env.insert(func.to_string(), vals[0]);
        let r = eval(residual, &env).ok()?;
        let mut expect = 0.0;
        for (k, a) in coeffs.iter().enumerate() {
            expect += at(a, x, xv)? * vals[k];
        }
        if (r - expect).abs() > 1e-8 * (1.0 + r.abs()) {
            return None;
        }
    }
    Some(coeffs)
}

fn ratio(a: &Expr, b: &Expr, x: &str, xv: f64) -> Option<f64> {
    Some(at(a, x, xv)? / at(b, x, xv)?)
}

const SAMPLES: [f64; 4] = [0.31, 0.77, 1.43, 2.6];

fn constant_on_samples(f: impl Fn(f64) -> Option<f64>) -> Option<f64> {
    let first = f(SAMPLES[0])?;
    for &s in &SAMPLES[1..] {
        if (f(s)? - first).abs() > 1e-8 * (1.0 + first.abs()) {
            return None;
        }
    }
    Some(first)
}

/// Basis of the homogeneous equation `a₂ y'' + a₁ y' + a₀ y = 0` by special functions.
fn special_basis(c: &[Expr], x: &str) -> Option<(Expr, Expr, &'static str)> {
    let (a0, a1, a2) = (&c[0], &c[1], &c[2]);
    let p = |xv: f64| ratio(a1, a2, x, xv);
    let q = |xv: f64| ratio(a0, a2, x, xv);
    // Airy: p = 0, q = −(a x + b).
    if SAMPLES.iter().all(|&s| p(s).is_some_and(|v| v.abs() < 1e-12)) {
        let q0 = q(0.0)?;
        let slope = q(1.0)? - q0;
        if slope.abs() > 1e-12 && SAMPLES.iter().all(|&s| q(s).is_some_and(|v| (v - (q0 + slope * s)).abs() < 1e-8 * (1.0 + v.abs()))) {
            let (a, b) = (-slope, -q0);
            let k = a.cbrt();
            let shifted = if b == 0.0 { var(x) } else { add(var(x), num(b / a)) };
            let t = if (k - 1.0).abs() < 1e-15 {
                shifted
            } else if (k + 1.0).abs() < 1e-15 {
                Expr::Neg(Box::new(shifted))
            } else if (k - k.round()).abs() < 1e-12 {
                mul(num(k.round()), shifted)
            } else {
                mul(Expr::Call("cbrt".into(), Box::new(num(a))), shifted)
            };
            let t = simplify(&t);
            return Some((Expr::Call("airy_ai".into(), Box::new(t.clone())), Expr::Call("airy_bi".into(), Box::new(t)), "Airy denklemi"));
        }
    }
    // u'' + a x^m u = 0 (m ≠ 1): √x · Z_ν(2√|a|/(m+2) · x^{(m+2)/2}), ν = 1/(m+2).
    if SAMPLES.iter().all(|&s| p(s).is_some_and(|v| v.abs() < 1e-12))
        && let (Some(q1), Some(q2)) = (q(1.0), q(2.0))
        && q1.abs() > 1e-12
        && q2 / q1 > 0.0
    {
        let m = (q2 / q1).log2();
        let m_r = (m * 2.0).round() / 2.0;
        if (m - m_r).abs() < 1e-9
            && m_r > 0.0
            && SAMPLES.iter().all(|&s| q(s).is_some_and(|v| (v - q1 * s.powf(m_r)).abs() < 1e-8 * (1.0 + v.abs())))
        {
            let a = q1;
            let nu = num(1.0 / (m_r + 2.0));
            let k = 2.0 * a.abs().sqrt() / (m_r + 2.0);
            let power = Expr::Pow(Box::new(var(x)), Box::new(num((m_r + 2.0) / 2.0)));
            let arg = simplify(&if (k - 1.0).abs() < 1e-15 { power } else { mul(num(k), power) });
            let root = Expr::Call("sqrt".into(), Box::new(var(x)));
            let (f1, f2) = if a > 0.0 { ("bessel_j", "bessel_y") } else { ("bessel_i", "bessel_k") };
            return Some((
                mul(root.clone(), call2(f1, nu.clone(), arg.clone())),
                mul(root, call2(f2, nu, arg)),
                "Bessel denklemine indirgenen u'' + a xᵐ u = 0",
            ));
        }
    }
    // Bessel: p = 1/x, x² q = A x² − B.
    if constant_on_samples(|s| Some(p(s)? * s)).is_some_and(|v| (v - 1.0).abs() < 1e-10) {
        let r = |s: f64| Some(q(s)? * s * s);
        let (r1, r2) = (r(1.0)?, r(2.0)?);
        let big_a = (r2 - r1) / 3.0;
        let big_b = big_a - r1;
        if big_a.abs() > 1e-12
            && big_b >= -1e-12
            && SAMPLES.iter().all(|&s| r(s).is_some_and(|v| (v - (big_a * s * s - big_b)).abs() < 1e-8 * (1.0 + v.abs())))
        {
            let nu = num(big_b.max(0.0).sqrt());
            let alpha = big_a.abs().sqrt();
            let arg = if (alpha - 1.0).abs() < 1e-15 { var(x) } else { simplify(&mul(num(alpha), var(x))) };
            let (f1, f2, name) = if big_a > 0.0 { ("bessel_j", "bessel_y", "Bessel denklemi") } else { ("bessel_i", "bessel_k", "Değiştirilmiş Bessel denklemi") };
            return Some((call2(f1, nu.clone(), arg.clone()), call2(f2, nu, arg), name));
        }
    }
    // Legendre: (1 − x²) p = −2x, (1 − x²) q = n(n+1).
    let w = |s: f64| 1.0 - s * s;
    if SAMPLES.iter().all(|&s| p(s).is_some_and(|v| (v * w(s) + 2.0 * s).abs() < 1e-8))
        && let Some(lambda) = constant_on_samples(|s| Some(q(s)? * w(s)))
    {
        let n = ((-1.0 + (1.0 + 4.0 * lambda).sqrt()) / 2.0).round();
        if (0.0..=30.0).contains(&n) && (n * (n + 1.0) - lambda).abs() < 1e-9 {
            let (pn, rn) = legendre(n as usize)?;
            let q0 = mul(
                num(0.5),
                Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Abs(Box::new(Expr::Div(
                        Box::new(add(num(1.0), var(x))),
                        Box::new(Expr::Sub(Box::new(num(1.0)), Box::new(var(x)))),
                    )))),
                ),
            );
            let p_expr = pn.to_expr(x);
            let q_expr = if rn.is_zero() {
                mul(p_expr.clone(), q0)
            } else {
                Expr::Sub(Box::new(mul(p_expr.clone(), q0)), Box::new(rn.to_expr(x)))
            };
            return Some((p_expr, q_expr, "Legendre denklemi"));
        }
    }
    None
}

/// `(P_n, R_n)` with `Q_n = P_n · ½ln|(1+x)/(1−x)| − R_n`.
fn legendre(n: usize) -> Option<(UniPoly, UniPoly)> {
    let r = |v: i128| Rational::from_int(v);
    let xpoly = UniPoly::from_coeffs(vec![r(0), r(1)]);
    let (mut p_prev, mut p) = (UniPoly::constant(r(1)), xpoly.clone());
    let (mut r_prev, mut rr) = (UniPoly::zero(), UniPoly::constant(r(1)));
    if n == 0 {
        return Some((p_prev, r_prev));
    }
    for k in 2..=n as i128 {
        let step = |cur: &UniPoly, prev: &UniPoly| -> Option<UniPoly> {
            let a = xpoly.mul(cur)?.scale(r(2 * k - 1))?;
            let b = prev.scale(r(k - 1))?;
            a.sub(&b)?.scale(Rational::new(1, k)?)
        };
        let next_p = step(&p, &p_prev)?;
        let next_r = step(&rr, &r_prev)?;
        p_prev = std::mem::replace(&mut p, next_p);
        r_prev = std::mem::replace(&mut rr, next_r);
    }
    Some((p, rr))
}

pub(super) fn try_special_second_order(
    residual: &Expr,
    func: &str,
    x: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let consts = vec!["C1".to_string(), "C2".to_string()];
    if let Some(c) = linear_coeffs(residual, func, x)
        && let Some((u1, u2, method)) = special_basis(&c, x)
    {
        let y = add(mul(var("C1"), u1), mul(var("C2"), u2));
        if let Some(sol) = finalize_explicit_candidate(residual, &y, func, x, 2, &consts, ics, method, ic_error) {
            return Some(sol);
        }
    }
    reduce_missing_y(residual, func, x, ics, ic_error).or_else(|| reduce_autonomous(residual, func, x, ics, ic_error))
}

fn rename(e: &Expr, from: &str, to: &str) -> Expr {
    substitute(e, from, &var(to))
}

fn explicit_rhs(sol: &OdeSolution) -> Option<Expr> {
    if sol.is_implicit {
        return None;
    }
    match &sol.solution {
        Expr::Equation(_, rhs) => Some((**rhs).clone()),
        _ => None,
    }
}

/// `F(x, y', y'') = 0`: solve for `p = y'`, then `y = ∫ p dx + C₂`.
fn reduce_missing_y(residual: &Expr, func: &str, x: &str, ics: &[(f64, usize, f64)], ic_error: &mut Option<String>) -> Option<OdeSolution> {
    let y0 = canonical_deriv_var(func, 0);
    let mut vars = std::collections::BTreeSet::new();
    crate::cas::collect_vars(residual, &mut vars);
    if vars.contains(&y0) || vars.contains(func) {
        return None;
    }
    let p = "p";
    let reduced = rename(&rename(residual, &canonical_deriv_var(func, 2), &canonical_deriv_var(p, 1)), &canonical_deriv_var(func, 1), p);
    let sol = dsolve(&Expr::Equation(Box::new(reduced), Box::new(Expr::Num(0.0))), p, x, &[]).ok()?;
    let p_rhs = explicit_rhs(&sol)?;
    let y = add(symbolic_integrate(&p_rhs, x).ok()?, var("C2"));
    finalize_explicit_candidate(residual, &y, func, x, 2, &["C1".into(), "C2".into()], ics, "Mertebe düşürme (y içermeyen denklem, p = y')", ic_error)
}

/// `F(y, y', y'') = 0`: `y'' = p dp/dy`, solve for `p(y)`, then `y' = p(y)`.
fn reduce_autonomous(residual: &Expr, func: &str, x: &str, ics: &[(f64, usize, f64)], ic_error: &mut Option<String>) -> Option<OdeSolution> {
    let mut vars = std::collections::BTreeSet::new();
    crate::cas::collect_vars(residual, &mut vars);
    if vars.contains(x) {
        return None;
    }
    let (p, u) = ("p", "u");
    let y0 = canonical_deriv_var(func, 0);
    let pp = mul(var(p), var(&canonical_deriv_var(p, 1)));
    let mut reduced = substitute(residual, &canonical_deriv_var(func, 2), &pp);
    reduced = rename(&reduced, &canonical_deriv_var(func, 1), p);
    reduced = rename(&rename(&reduced, &y0, u), func, u);
    // p = 0 only gives constants; dividing by p exposes the separable / linear form.
    let divided = simplify(&Expr::Div(Box::new(reduced.clone()), Box::new(var(p))));
    let solve = |r: Expr| dsolve(&Expr::Equation(Box::new(r), Box::new(Expr::Num(0.0))), p, u, &[]).ok();
    let sol = solve(reduced).or_else(|| solve(divided))?;
    // y' = g(y): ∫ dy / g(y) = x + C₂, inverted for y.
    let g = explicit_rhs(&sol)?;
    let h = symbolic_integrate(&simplify(&Expr::Div(Box::new(num(1.0)), Box::new(g))), u).ok()?;
    let rhs = add(var(x), var("C2"));
    let y = drop_zero_terms(&super::invert_for_var(&rename(&h, u, func), func, &rhs, Some("C2"), None)?);
    finalize_explicit_candidate(residual, &y, func, x, 2, &["C1".into(), "C2".into()], ics, "Mertebe düşürme (x içermeyen denklem, y'' = p·dp/dy)", ic_error)
}

fn is_zero(e: &Expr) -> bool {
    match e {
        Expr::Num(v) => *v == 0.0,
        Expr::Div(a, _) | Expr::Neg(a) => is_zero(a),
        Expr::Mul(a, b) => is_zero(a) || is_zero(b),
        _ => false,
    }
}

/// Removes `0/k`, `a ± 0` and `0·k` left behind by symbolic inversion.
fn drop_zero_terms(e: &Expr) -> Expr {
    let r = |x: &Expr| Box::new(drop_zero_terms(x));
    match e {
        Expr::Add(a, b) | Expr::Sub(a, b) if is_zero(b) => drop_zero_terms(a),
        Expr::Add(a, b) if is_zero(a) => drop_zero_terms(b),
        Expr::Sub(a, b) if is_zero(a) => Expr::Neg(r(b)),
        Expr::Add(a, b) => Expr::Add(r(a), r(b)),
        Expr::Sub(a, b) => Expr::Sub(r(a), r(b)),
        Expr::Mul(a, b) => Expr::Mul(r(a), r(b)),
        Expr::Div(a, b) => Expr::Div(r(a), r(b)),
        Expr::Pow(a, b) => Expr::Pow(r(a), r(b)),
        Expr::Neg(a) => Expr::Neg(r(a)),
        Expr::Call(f, a) => Expr::Call(f.clone(), r(a)),
        other => other.clone(),
    }
}

/// Riccati `y' = q₀(x) + q₁(x) y + q₂ y²` with constant `q₂ ≠ 0`, through the linear
/// second-order equation for `u` (`y = −u'/(q₂ u)`).
pub(super) fn try_riccati_linearize(
    residual: &Expr,
    f_xy: &Expr,
    func: &str,
    x: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let y = func;
    let fy = simplify(&differentiate(f_xy, y).ok()?);
    let fyy = simplify(&differentiate(&fy, y).ok()?);
    let q2 = simplify(&mul(num(0.5), fyy));
    let at_zero = |e: &Expr| simplify(&substitute(e, y, &num(0.0)));
    let (q0, q1) = (at_zero(f_xy), at_zero(&fy));
    let mut probe = std::collections::BTreeSet::new();
    crate::cas::collect_vars(&q2, &mut probe);
    if probe.contains(x) || probe.contains(y) {
        return None;
    }
    let q2v = eval(&q2, &HashMap::new()).ok()?;
    if q2v.abs() < 1e-12 {
        return None;
    }
    // f must be exactly quadratic in y.
    for (xv, yv) in [(0.4, 0.7), (1.3, -1.2), (2.2, 2.5)] {
        let env = HashMap::from([(x.to_string(), xv), (y.to_string(), yv)]);
        let f = eval(f_xy, &env).ok()?;
        let model = at(&q0, x, xv)? + at(&q1, x, xv)? * yv + q2v * yv * yv;
        if (f - model).abs() > 1e-8 * (1.0 + f.abs()) {
            return None;
        }
    }
    // u'' − q₁ u' + q₂ q₀ u = 0
    let (a0, a1, a2) = (simplify(&mul(q2.clone(), q0)), simplify(&Expr::Neg(Box::new(q1))), num(1.0));
    let (u1, u2, method) = special_basis(&[a0, a1, a2], x)?;
    let u = add(u1, mul(var("C1"), u2));
    let du = differentiate(&u, x).ok()?;
    let y_gen = Expr::Neg(Box::new(Expr::Div(Box::new(du), Box::new(mul(q2, u)))));
    let label = match method {
        "Airy denklemi" => "Riccati → Airy (y = −u'/(q₂u))",
        "Bessel denklemi" | "Değiştirilmiş Bessel denklemi" | "Bessel denklemine indirgenen u'' + a xᵐ u = 0" => "Riccati → Bessel (y = −u'/(q₂u))",
        _ => "Riccati → lineer 2. mertebe (y = −u'/(q₂u))",
    };
    finalize_explicit_candidate(residual, &y_gen, func, x, 1, &["C1".into()], ics, label, ic_error)
}

#[cfg(test)]
mod tests {
    use super::legendre;

    #[test]
    fn legendre_polynomials() {
        let (p2, r2) = legendre(2).unwrap();
        assert_eq!(p2.coeffs.iter().map(|c| c.to_f64()).collect::<Vec<_>>(), vec![-0.5, 0.0, 1.5]);
        assert_eq!(r2.coeffs.iter().map(|c| c.to_f64()).collect::<Vec<_>>(), vec![0.0, 1.5]);
    }
}

