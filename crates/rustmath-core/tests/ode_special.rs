//! WP16: second-order ODEs solved with special functions and reduction of order.
//! Each solution is checked here independently with finite differences.

use std::collections::HashMap;

use rustmath_core::ode::{dsolve_latex, OdeSolution};
use rustmath_core::{eval, mathlist_to_expr, parse_auto, Expr};

fn solve(src: &str) -> OdeSolution {
    dsolve_latex(src, Some("y"), Some("x"), &[]).unwrap_or_else(|e| panic!("{src}: {e}"))
}

/// Residual of `src` at `x` with the solution's constants fixed, using central differences.
fn residual(src: &str, sol: &OdeSolution, x: f64, consts: &[(&str, f64)]) -> f64 {
    let rhs = sol.rhs().expect("explicit solution");
    let y = |t: f64| {
        let mut env: HashMap<String, f64> = consts.iter().map(|(k, v)| (k.to_string(), *v)).collect();
        env.insert("x".into(), t);
        eval(rhs, &env).unwrap()
    };
    let h = 1e-4;
    let (y0, y1, y2) = (y(x), (y(x + h) - y(x - h)) / (2.0 * h), (y(x + h) - 2.0 * y(x) + y(x - h)) / (h * h));
    let eq = mathlist_to_expr(&parse_auto(src)).unwrap();
    let res = match eq {
        Expr::Equation(l, r) => Expr::Sub(l, r),
        other => other,
    };
    let env = HashMap::from([("x".to_string(), x), ("y".to_string(), y0), ("y'".to_string(), y1), ("y''".to_string(), y2)]);
    eval(&res, &env).unwrap() / (1.0 + y0.abs() + y1.abs() + y2.abs())
}

fn check(src: &str, method_part: &str, xs: &[f64], consts: &[(&str, f64)]) {
    let sol = solve(src);
    assert!(sol.method.contains(method_part), "{src}: method {}", sol.method);
    for &x in xs {
        let r = residual(src, &sol, x, consts);
        assert!(r.abs() < 1e-5, "{src}: residual {r} at x={x} for {}", sol.to_latex());
    }
}

#[test]
fn airy_family() {
    check("y'' - x y = 0", "Airy", &[-2.0, 0.5, 1.5], &[("C1", 0.7), ("C2", -0.3)]);
    check("y'' + x y = 0", "Airy", &[-1.0, 0.8, 2.5], &[("C1", 1.1), ("C2", 0.4)]);
    check("y'' = (2x+1) y", "Airy", &[-1.0, 0.2, 1.0], &[("C1", 0.5), ("C2", 0.5)]);
    assert!(solve("y'' - x y = 0").to_latex().contains(r"\operatorname{Ai}\left(x\right)"));
}

#[test]
fn bessel_family() {
    check("x^2 y'' + x y' + (x^2 - 1) y = 0", "Bessel", &[0.7, 2.0, 5.5], &[("C1", 1.0), ("C2", 0.6)]);
    check(r"x^2 y'' + x y' + (4x^2 - \frac{1}{4}) y = 0", "Bessel", &[0.6, 1.9], &[("C1", 0.3), ("C2", 1.2)]);
    check("x^2 y'' + x y' - (x^2 + 4) y = 0", "Bessel", &[0.8, 2.2], &[("C1", 0.9), ("C2", 1.5)]);
    check("y'' + x^2 y = 0", "Bessel", &[0.5, 1.7, 3.0], &[("C1", 1.0), ("C2", -0.8)]);
}

#[test]
fn legendre() {
    check("(1-x^2)y'' - 2x y' + 2y = 0", "Legendre", &[-0.6, 0.3, 0.8], &[("C1", 0.4), ("C2", 1.3)]);
    check("(1-x^2)y'' - 2x y' + 6y = 0", "Legendre", &[-0.5, 0.25, 0.7], &[("C1", -1.0), ("C2", 0.5)]);
}

#[test]
fn reduction_of_order() {
    check("y'' = (y')^2", "Mertebe", &[0.3, 1.0], &[("C1", -3.0), ("C2", 0.2)]);
    check("x y'' = y'", "Mertebe", &[0.5, 2.0], &[("C1", 1.5), ("C2", -1.0)]);
    check("y y'' = (y')^2", "Mertebe", &[0.1, 0.9], &[("C1", 0.6), ("C2", 0.3)]);
    check("y'' = 2 y y'", "Mertebe", &[0.1, 0.4], &[("C1", 1.2), ("C2", 0.1)]);
}

#[test]
fn riccati_through_special_functions() {
    let sol = dsolve_latex("y' = y^2 + x", Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("Airy"), "{}", sol.method);
    let sol = dsolve_latex("y' = x^2 + y^2", Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("Bessel"), "{}", sol.method);
    // y = −u'/u, u = Ai(−x) + c Bi(−x): check y' − y² − x at a point by differences.
    let sol = dsolve_latex("y' = y^2 + x", Some("y"), Some("x"), &[]).unwrap();
    let rhs = sol.rhs().unwrap();
    let y = |t: f64| eval(rhs, &HashMap::from([("x".to_string(), t), ("C1".to_string(), 0.4)])).unwrap();
    let (x, h) = (0.6, 1e-5);
    let dy = (y(x + h) - y(x - h)) / (2.0 * h);
    assert!((dy - y(x).powi(2) - x).abs() < 1e-6);
}

#[test]
fn airy_prime_round_trips() {
    let v = eval(&mathlist_to_expr(&parse_auto(r"\operatorname{Ai}'(0.8)")).unwrap(), &HashMap::new()).unwrap();
    assert!((v + 0.186_412_863_807_271_68).abs() < 1e-14);
}
