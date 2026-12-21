//! `ψ⁽ⁿ⁾` notation and inverse Laplace transforms with `√`. References: tables (DLMF 5.15, 20.10; Abramowitz 29.3).

use std::collections::HashMap;

use rustmath_core::{eval, expr_to_latex, inverse_laplace, mathlist_to_expr, parse_auto, Expr};

fn expr(source: &str) -> Expr {
    mathlist_to_expr(&parse_auto(source)).unwrap_or_else(|e| panic!("{source}: {e}"))
}

fn at(e: &Expr, name: &str, v: f64) -> f64 {
    eval(e, &HashMap::from([(name.to_string(), v)])).unwrap()
}

#[test]
fn parenthesised_order_is_a_derivative() {
    let pi = std::f64::consts::PI;
    let zeta3 = 1.202_056_903_159_594_3;
    let v = |s: &str| eval(&expr(s), &HashMap::new()).unwrap();
    assert!((v(r"\psi^{(1)}(1)") - pi * pi / 6.0).abs() < 1e-12);
    assert!((v(r"\psi^{(2)}(1)") + 2.0 * zeta3).abs() < 1e-11);
    assert!((v(r"\psi^2(1)") - std::f64::consts::EULER_GAMMA.powi(2)).abs() < 1e-12);
    let d = rustmath_core::differentiate(&expr(r"\psi(x)"), "x").unwrap();
    let back = expr(&expr_to_latex(&d));
    assert!((at(&back, "x", 1.0) - pi * pi / 6.0).abs() < 1e-12, "{}", expr_to_latex(&d));
}

#[test]
fn inverse_laplace_with_roots() {
    let f = |s: &str| inverse_laplace(&expr(s), "s", "t").unwrap_or_else(|e| panic!("{s}: {e}"));
    // J0(2), I0(2), erfc(1/2), 1/(2 sqrt(pi)) e^{-1/4} at t = 1
    for (source, expected) in [
        (r"\frac{1}{\sqrt{s^2+4}}", 0.223_890_779_141_235_67),
        (r"\frac{3}{\sqrt{s^2-4}}", 3.0 * 2.279_585_302_336_067),
        (r"\frac{e^{-\sqrt{s}}}{s}", 0.479_500_122_186_953_5),
        (r"e^{-\sqrt{s}}", 0.219_695_644_733_861_2),
    ] {
        let e = f(source);
        assert!((at(&e, "t", 1.0) - expected).abs() < 1e-10, "{source}: {}", expr_to_latex(&e));
    }
    assert!(inverse_laplace(&expr(r"e^{\sqrt{s}}"), "s", "t").is_err());
}
