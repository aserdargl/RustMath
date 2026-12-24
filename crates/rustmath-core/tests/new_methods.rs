//! Solving, integration, matrices, differential equations and special functions added together.
//! Results are checked by substitution or against values known independently.
use std::collections::HashMap;

use rustmath_core::{Expr, eval, matrix_functions, mathlist_to_expr, parse_auto, steps};

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn at(s: &str, env: &[(&str, f64)]) -> f64 {
    eval(&expr(s), &env.iter().map(|(k, x)| (k.to_string(), *x)).collect::<HashMap<_, _>>()).unwrap_or_else(|e| panic!("{s}: {e}"))
}

#[test]
fn special_functions_against_mpmath() {
    // mpmath 1.3, 15 digits
    for (s, y) in [
        ("hyp2f1(1,1,2,1/2)", 2.0 * 2f64.ln()),            // −ln(1−x)/x
        ("hyp1f1(1,2,1)", std::f64::consts::E - 1.0),       // (eˣ−1)/x
        ("gammainc(1,2)", 1.0 - (-2f64).exp()),             // 1−e^{−x}
        ("betainc(2,3,1/2)", 11.0 / 16.0),                  // regularized: 12 ∫₀^½ t(1−t)² dt
        ("hermite(3,2)", 40.0),                             // 8x³−12x
        ("chebyshev_u(2,1/2)", 0.0),                        // 4x²−1
        ("laguerre(2,0,1)", -0.5),                          // 1−2x+x²/2
    ] {
        assert!((at(s, &[]) - y).abs() < 1e-12, "{s}: {} {y}", at(s, &[]));
    }
}

#[test]
fn powers_and_exponentials_of_matrices() {
    let power = matrix_functions::evaluate_latex(r"\begin{pmatrix}1&1\\1&0\end{pmatrix}^n").unwrap().unwrap();
    // The upper right entry is the Fibonacci number: F(10) = 55.
    assert!(power.contains("sqrt{5}"), "{power}");
    let e = matrix_functions::evaluate_latex(r"e^{t\begin{pmatrix}0&-1\\1&0\end{pmatrix}}").unwrap().unwrap();
    assert!(e.contains("cos") && e.contains("sin"), "{e}");
}

fn solution(s: &str) -> String {
    steps::solve_equation_steps(&expr(s), "x").unwrap_or_else(|e| panic!("{s}: {e}")).result_latex
}

#[test]
fn whole_families_and_parameters() {
    // sin x + cos x = 1: 2πk and π/2 + 2πk
    let s = solution("sin(x)+cos(x)=1");
    assert!(s.contains('k') && s.contains("\\pi"), "{s}");
    // The case a = 0 of ax²+bx+c = 0 must be mentioned.
    let s = solution("a*x^2+b*x+c=0");
    assert!(s.contains("a = 0") || s.contains("a=0"), "{s}");
    // Regression: this one was reported to have no solution (1−cos²x+3cos x = 2 has cos x = (3−√5)/2).
    let s = solution("sin(x)^2+3cos(x)=2");
    assert!(!s.contains("varnothing") && !s.contains("emptyset"), "{s}");
}

#[test]
fn piecewise_integrals() {
    // ∫₋₂² |x²−1| = 4, ∫₀³ ⌊x⌋ = 3, ∫₋₁² max(x, x²) = 1/3 + 1/2 + 7/3
    for (f, a, b, y) in [("abs(x^2-1)", -2.0, 2.0, 4.0), ("floor(x)", 0.0, 3.0, 3.0), ("max(x,x^2)", -1.0, 2.0, 1.0 / 3.0 + 0.5 + 7.0 / 3.0)] {
        let (v, _) = rustmath_core::calculus::definite_integrate(&expr(f), "x", a, b, &HashMap::new()).unwrap_or_else(|e| panic!("{f}: {e}"));
        assert!((v - y).abs() < 1e-9, "{f}: {v} {y}");
    }
}

#[test]
fn second_order_equations_beyond_constant_coefficients() {
    // Airy-free Liouvillian and orthogonal-polynomial equations; dsolve verifies by substitution.
    for e in ["y''-2*x*y'+4*y=0", "(1-x^2)*y''-x*y'+4*y=0", "x*y''+(1-x)*y'+y=0", "y''=(x^2+3)*y"] {
        let s = rustmath_core::dsolve(&expr(e), "y", "x", &[]).unwrap_or_else(|err| panic!("{e}: {err}")).to_latex();
        assert!(s.contains("C_") || s.contains("C1"), "{e}: {s}");
    }
}

#[test]
fn factors_over_the_integers() {
    // Swinnerton-Dyer polynomial splits modulo every prime but is irreducible.
    let f = rustmath_core::algebra::factor_full(&expr("x^4-10x^2+1")).map(|e| rustmath_core::expr_to_latex(&e)).unwrap_or_default();
    assert!(!f.contains("\\left("), "{f}");
    let f = rustmath_core::algebra::factor_full(&expr("(x^2+x+1)*(x^3-2)")).unwrap();
    for x in [0.3, 1.7] {
        let env = HashMap::from([("x".to_string(), x)]);
        assert!((eval(&f, &env).unwrap() - (x * x + x + 1.0) * (x * x * x - 2.0)).abs() < 1e-12);
    }
    assert!(rustmath_core::expr_to_latex(&f).contains("\\left("));
}
