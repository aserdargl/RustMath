//! Integrals over curves `y² = P(t)`, elliptic integrals of all three kinds and integration by
//! parts over inverse functions. Each primitive is compared with quadrature of the integrand,
//! which does not use the derivative check inside the engine.
use std::collections::HashMap;

use rustmath_core::*;

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

fn at(e: &Expr, x: f64) -> f64 {
    eval_accurate(e, &HashMap::from([("x".to_string(), x)])).unwrap()
}

/// Composite 7-point Gauss–Legendre rule.
fn quadrature(e: &Expr, a: f64, b: f64) -> f64 {
    let nodes = [(0.0, 0.417_959_183_673_469_4), (0.405_845_151_377_397_2, 0.381_830_050_505_118_9), (0.741_531_185_599_394_4, 0.279_705_391_489_276_7), (0.949_107_912_342_758_5, 0.129_484_966_168_869_7)];
    let (n, mut sum) = (60, 0.0);
    let h = (b - a) / n as f64 / 2.0;
    for k in 0..n {
        let mid = a + (2 * k + 1) as f64 * h;
        for (i, (x, w)) in nodes.iter().enumerate() {
            sum += w * at(e, mid + h * x);
            if i > 0 {
                sum += w * at(e, mid - h * x);
            }
        }
    }
    sum * h
}

fn check(cases: &[(&str, f64, f64)]) {
    for &(s, a, b) in cases {
        let f = expr(s);
        let anti = symbolic_integrate(&f, "x").unwrap_or_else(|e| panic!("{s}: {e}"));
        let (got, want) = (at(&anti, b) - at(&anti, a), quadrature(&f, a, b));
        assert!((got - want).abs() < 1e-8 * (1.0 + want.abs()), "{s}: {got} yerine {want}\n{}", expr_to_latex(&anti));
    }
}

#[test]
fn square_roots_of_linear_and_quadratic_factors() {
    check(&[
        ("sqrt(1-2x)/((2+3x)^3*(3+5x)^(5/2))", -0.4, 0.4),
        ("(1+3x+4x^2)/((1+2x)*(2+3x^2)^(3/2))", 0.0, 2.0),
        ("x^3/(sqrt(2+5x^2)*(7+11x+13x^2))", -1.0, 2.0),
        ("1/(1+2x/(1+x^2))^(1/2)", -3.0, -1.5),
        ("e^(atanh(2x))*x^2/(5-20x^2)^(3/2)", -0.3, 0.3),
    ]);
}

#[test]
fn elliptic_integrals() {
    check(&[
        ("sqrt(cos(x))*(2+3*sec(x))^2", -1.0, 1.0),
        ("(2+3*cos(x))^(5/2)*sec(x)", 0.1, 1.2),
        ("1/(sqrt(2+3*cos(x))*cos(x)^(3/2))", 0.1, 1.2),
        ("sqrt(3+5x)/((1-2x)^(5/2)*(2+3x)^(3/2))", -0.5, 0.4),
        // one real branch point
        ("(4+9x^2)/((11x)^(7/2)*(2+3x^2)^(3/2))", 0.5, 2.0),
        ("x/sqrt(1+x^3)", 0.0, 2.0),
    ]);
}

#[test]
fn third_kind_against_quadrature() {
    for (n, phi, m) in [(0.3, 1.2, 0.5), (-2.0, 1.5, 0.9), (0.9, 0.7, 0.2), (0.4, 4.0, 0.3)] {
        let f = expr(&format!("1/((1-({n})*sin(x)^2)*sqrt(1-({m})*sin(x)^2))"));
        let got = rustmath_core::elliptic::elliptic_pi(n, phi, m).unwrap();
        assert!((got - quadrature(&f, 0.0, phi)).abs() < 1e-10, "Π({n};{phi}|{m}) = {got}");
    }
    // past the pole: principal value, mpmath 1.4 ellippi(2.5, 1.1, 0.4) real part
    let step = |a: f64| rustmath_core::elliptic::elliptic_pi(2.5, a, 0.4).unwrap();
    let f = expr("1/((1-2.5*sin(x)^2)*sqrt(1-0.4*sin(x)^2))");
    assert!((step(1.4) - step(1.0) - quadrature(&f, 1.0, 1.4)).abs() < 1e-10);
}

#[test]
fn inverse_functions_and_logarithms() {
    check(&[
        ("x^4*(1-4x^2)*asin(2x)^2", -0.4, 0.4),
        ("asinh(2x)/(x^2*sqrt(1+4x^2))", 0.5, 2.0),
        ("x^2*(2+3*asinh(5x))/(7+175x^2)^(3/2)", 0.0, 1.0),
        // dilogarithms, on both sides of the branch point
        ("(2+3*ln(5x^3))/(7+11x)", 0.2, 3.0),
        ("atanh(x)/(2+3x)", -0.5, 0.9),
    ]);
}

#[test]
fn nonsense_domains_are_refused() {
    // the two square roots are never real together
    assert!(symbolic_integrate(&expr("sqrt(2+3x)/sqrt(-2-3x)"), "x").is_err());
}
