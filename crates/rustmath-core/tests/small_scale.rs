//! Results must not depend on the units of the input: small numbers are not zero.

use std::collections::HashMap;

use rustmath_core::complex::eval_complex;
use rustmath_core::export::{to_asciimath, to_typst, to_unicode_plain};
use rustmath_core::steps::{solve_equation_steps, solve_inequality_steps, solve_math};
use rustmath_core::{mathlist_to_expr, parse_auto, parse_latex, Expr, Matrix};

fn expr(text: &str) -> Expr {
    mathlist_to_expr(&parse_auto(text)).unwrap()
}

fn matrix(rows: &[&[f64]]) -> Matrix {
    Matrix::new(rows.iter().map(|r| r.to_vec()).collect()).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

#[test]
fn matrices_of_any_scale() {
    let base = matrix(&[&[4.0, 1.0, 0.0], &[1.0, 3.0, 1.0], &[0.0, 1.0, 2.0]]);
    let b = [1.0, 2.0, 3.0];
    let reference = base.solve_linear_system(&b).unwrap();
    for k in [1e-14, 1.0, 1e14] {
        let a = base.scale(k);
        assert_eq!(a.rref().1, 3, "{k}");
        let x = a.solve_linear_system(&b).unwrap();
        assert!(x.iter().zip(&reference).all(|(x, r)| close(x * k, *r)), "{k}");
        let least = a.solve_least_squares(&b).unwrap();
        assert!(least.iter().zip(&reference).all(|(x, r)| close(x * k, *r)), "{k}");
        assert!(close(a.condition_number().unwrap(), base.condition_number().unwrap()));
        let (l, u, perm) = a.lu().unwrap();
        let product = l.mul(&u).unwrap();
        for r in 0..3 {
            for c in 0..3 {
                assert!((product.data[r][c] - a.data[perm[r]][c]).abs() < 1e-14 * k);
            }
        }
        let l = a.cholesky().unwrap();
        assert!(close(l.data[0][0] * l.data[0][0], 4.0 * k));
        let vectors = a.real_eigenvectors();
        assert_eq!(vectors.len(), 3, "{k}");
        for (value, v) in vectors {
            for r in 0..3 {
                let left: f64 = (0..3).map(|c| a.data[r][c] * v[c]).sum();
                assert!((left - value * v[r]).abs() < 1e-9 * k, "{k}");
            }
        }
    }
}

#[test]
fn rank_of_singular_matrices() {
    assert_eq!(matrix(&[&[1.0, 2.0, 3.0], &[4.0, 5.0, 6.0], &[7.0, 8.0, 9.0]]).rref().1, 2);
    assert_eq!(matrix(&[&[0.1, 0.2], &[0.3, 0.6]]).rref().1, 1);
    assert_eq!(matrix(&[&[1e-11, 0.0], &[0.0, 1.0]]).rref().1, 2);
    assert_eq!(matrix(&[&[0.0, 0.0], &[0.0, 0.0]]).rref().1, 0);
    assert!(matrix(&[&[1.0, 2.0], &[2.0, 4.0]]).solve_linear_system(&[1.0, 2.0]).is_err());
    assert_eq!(matrix(&[&[1.0, 2.0], &[2.0, 4.0]]).condition_number().unwrap(), f64::INFINITY);
    // A repeated eigenvalue with one direction, and one with two.
    assert_eq!(matrix(&[&[2.0, 1.0], &[0.0, 2.0]]).real_eigenvectors().len(), 1);
    assert_eq!(matrix(&[&[2.0, 0.0], &[0.0, 2.0]]).real_eigenvectors().len(), 2);
    assert_eq!(matrix(&[&[2.0, 1.0, 0.0], &[0.0, 2.0, 1.0], &[0.0, 0.0, 2.0]]).real_eigenvectors().len(), 1);
}

#[test]
fn equations_with_small_coefficients() {
    let answer = |text: &str| solve_equation_steps(&expr(text), "x").unwrap().result_latex;
    let native = |text: &str| to_unicode_plain(&solve_math(&expr(text), "x").unwrap().answer);
    assert_eq!(answer("0.0000000000001*x = 1"), "x = 10000000000000");
    assert_eq!(native("0.0000000000001*x = 1"), "x=10000000000000");
    assert!(answer("x^2 = 0.0000000000001").contains("x_{2}"));
    assert!(!answer("x = 0.0000001").ends_with("= 0"));
    assert_eq!(answer("0.3*x - 0.1*x - 0.2*x = 1"), "\\emptyset");
    assert_eq!(answer("x^2 - 0.2*x + 0.01 = 0"), "x = 0.1");
    let all = answer("cos(x) = 0.3");
    assert!(all.contains("\\pm") && all.contains("2k\\pi"), "{all}");
    assert!(answer("tan(x) = 0.3").contains("k\\pi"));
    let interval = solve_inequality_steps(&expr("x^2 < 0.00000000000001"), "x").unwrap().result_latex;
    assert!(!interval.contains("emptyset"), "{interval}");
}

#[test]
fn complex_powers_and_small_values() {
    let value = |text: &str| eval_complex(&expr(text), &HashMap::new());
    assert!(value("(i-i)^(-1)").is_err());
    assert_eq!(value("(i-i)^2").unwrap().re, 0.0);
    let q = value("1/(0.0000000000001*i)").unwrap();
    assert!(close(q.im, -1e13));
    assert_ne!(value("0.0000001*i").unwrap().format_cartesian(), "0i");
    assert_eq!(value("e^(i*pi)").unwrap().format_cartesian(), "-1");
}

#[test]
fn exports_keep_the_scope_of_a_power() {
    let fraction = parse_latex(r"\frac{a}{b}^2");
    assert_eq!(to_typst(&fraction), "((a) / (b))^(2)");
    assert_eq!(to_asciimath(&fraction), "((a)/(b))^(2)");
    assert_eq!(to_unicode_plain(&fraction), "((a)/(b))^2");
    assert_eq!(to_unicode_plain(&parse_latex("2^{x+1}")), "2^(x+1)");
    assert_eq!(to_unicode_plain(&parse_latex("x^{-1}")).replace('−', "-"), "x^-1");
    assert_eq!(to_asciimath(&parse_latex(r"\binom{n}{k}")), "binom(n)(k)");
    assert_eq!(to_typst(&parse_latex("12+x")), "12 + x");
}
