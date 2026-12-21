//! Series solutions, Jacobi-function oscillators, repeated eigenvalues and PDEs.
//! Everything is checked by independent finite differences or a numerical integrator.

use std::collections::HashMap;

use rustmath_core::linalg::Matrix;
use rustmath_core::ode::{dsolve_latex, dsolve_linear_system, series};
use rustmath_core::pde::pdsolve;
use rustmath_core::{Expr, differentiate, eval, mathlist_to_expr, parse_auto};

fn at(e: &Expr, vars: &[(&str, f64)]) -> f64 {
    let env: HashMap<String, f64> = vars.iter().map(|(k, v)| (k.to_string(), *v)).collect();
    eval(e, &env).unwrap_or_else(|err| panic!("{err}: {e:?}"))
}

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap()
}

#[test]
fn repeated_eigenvalues_in_systems() {
    let cases: [(Vec<Vec<f64>>, Vec<f64>); 5] = [
        // ±i, each twice, one eigenvector
        (vec![vec![0., 1., 1., 0.], vec![-1., 0., 0., 1.], vec![0., 0., 0., 1.], vec![0., 0., -1., 0.]], vec![1., 0., 2., -1.]),
        // ±i, each twice, two eigenvectors
        (vec![vec![0., 1., 0., 0.], vec![-1., 0., 0., 0.], vec![0., 0., 0., 1.], vec![0., 0., -1., 0.]], vec![1., 2., 3., 4.]),
        // 2 three times with blocks 2 + 1
        (vec![vec![2., 1., 0.], vec![0., 2., 0.], vec![0., 0., 2.]], vec![1., -1., 3.]),
        // 3 three times with one block, not triangular
        (vec![vec![3., 1., 0.], vec![-1., 3., 1.], vec![0., 1., 3.]], vec![1., 0., 1.]),
        // −1 ± 2i twice
        (vec![vec![-1., 2., 1., 0.], vec![-2., -1., 0., 1.], vec![0., 0., -1., 2.], vec![0., 0., -2., -1.]], vec![0., 1., 1., 1.]),
    ];
    for (rows, x0) in cases {
        let a = Matrix::new(rows.clone()).unwrap();
        let sol = dsolve_linear_system(&a, "t", Some((0.0, &x0))).unwrap_or_else(|e| panic!("{rows:?}: {e}"));
        // RK4 reference at t = 0.9
        let f = |x: &[f64]| -> Vec<f64> { rows.iter().map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum()).collect() };
        let (mut x, h) = (x0.clone(), 0.9 / 2000.0);
        let step = |x: &[f64], k: &[f64], c: f64| -> Vec<f64> { x.iter().zip(k).map(|(a, b)| a + c * b).collect() };
        for _ in 0..2000 {
            let k1 = f(&x);
            let k2 = f(&step(&x, &k1, h / 2.0));
            let k3 = f(&step(&x, &k2, h / 2.0));
            let k4 = f(&step(&x, &k3, h));
            for i in 0..x.len() {
                x[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
        }
        for (s, want) in sol.solutions.iter().zip(&x) {
            let got = at(s, &[("t", 0.9)]);
            assert!((got - want).abs() < 1e-8 * (1.0 + want.abs()), "{rows:?}: {got} != {want}");
        }
    }
}

#[test]
fn jacobi_oscillators() {
    // (equation, y0, y0', force)
    type Force = fn(f64) -> f64;
    let cases: [(&str, f64, f64, Force); 9] = [
        ("y'' = -y^3", 1.0, 0.0, |y| -y * y * y),
        ("y'' = -y^3", 0.5, -0.7, |y| -y * y * y),
        ("y'' = y^3", 0.0, 1.0, |y| y * y * y),
        ("y'' = y^3", 1.0, 0.0, |y| y * y * y),
        ("y'' = y^3", 1.0, -0.2, |y| y * y * y),
        ("y'' = -y - 2 y^3", 0.8, 0.3, |y| -y - 2.0 * y * y * y),
        ("y'' = y - y^3", 1.5, 0.0, |y| y - y * y * y),
        (r"y'' = -\sin(y)", 1.0, 0.0, |y| -y.sin()),
        (r"y'' = -4\sin(y)", 0.5, -1.0, |y| -4.0 * y.sin()),
    ];
    for (src, y0, v0, force) in cases {
        let sol = dsolve_latex(src, Some("y"), Some("x"), &[(0.0, 0, y0), (0.0, 1, v0)]).unwrap_or_else(|e| panic!("{src} {y0} {v0}: {e}"));
        let (mut y, mut v) = (y0, v0);
        let h = 1.0 / 4000.0;
        for k in 1..=4000 {
            // RK4 for (y, v)
            let (a1, b1) = (v, force(y));
            let (a2, b2) = (v + h / 2.0 * b1, force(y + h / 2.0 * a1));
            let (a3, b3) = (v + h / 2.0 * b2, force(y + h / 2.0 * a2));
            let (a4, b4) = (v + h * b3, force(y + h * a3));
            y += h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
            v += h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
            if k % 1000 == 0 {
                let got = at(sol.rhs().unwrap(), &[("x", k as f64 * h)]);
                assert!((got - y).abs() < 1e-8 * (1.0 + y.abs()), "{src} ({y0},{v0}) x={}: {got} != {y}", k as f64 * h);
            }
        }
    }
    // general solution with free constants
    let sol = dsolve_latex("y'' = y^3", Some("y"), Some("x"), &[]).unwrap();
    assert_eq!(sol.constants.len(), 2);
}

/// Largest `|P y'' + Q y' + R y|` over the basis; must shrink like the truncation order.
fn series_residual(src: &str, x0: f64, s: f64, order: usize) -> f64 {
    let sol = series::frobenius(&expr(src), "y", "x", x0, order).unwrap_or_else(|e| panic!("{src}: {e}"));
    assert_eq!(sol.basis.len(), 2);
    let Expr::Equation(l, r) = expr(src) else { panic!() };
    let res = Expr::Sub(l, r);
    sol.basis
        .iter()
        .map(|y| {
            let x = x0 + s;
            let d1 = differentiate(y, "x").unwrap();
            let d2 = differentiate(&d1, "x").unwrap();
            let [y0, y1, y2] = [y, &d1, &d2].map(|e| at(e, &[("x", x)]));
            at(&res, &[("x", x), ("y", y0), ("y'", y1), ("y''", y2)]).abs()
        })
        .fold(0.0, f64::max)
}

#[test]
fn power_and_frobenius_series() {
    for (src, x0) in [
        ("y'' - x y = 0", 0.0),
        ("y'' + x y = 0", 1.0),
        ("(1-x^2) y'' - 2 x y' + 6 y = 0", 0.0),
        ("x^2 y'' + x y' + (x^2 - 1) y = 0", 0.0),
        ("x^2 y'' + x y' + (x^2 - 4) y = 0", 0.0),
        ("x y'' + y' + x y = 0", 0.0),
        (r"x^2 y'' + x y' + (x^2 - \frac{1}{9}) y = 0", 0.0),
        ("2 x y'' + y' + y = 0", 0.0),
        ("x y'' - y = 0", 0.0),
        (r"x \cdot (1-x) y'' + (1 - 3x) y' - y = 0", 0.0),
    ] {
        let r = series_residual(src, x0, 0.2, 14);
        assert!(r < 1e-5, "{src}: {r}");
    }
    let err = series::frobenius(&expr("x^3 y'' + y = 0"), "y", "x", 0.0, 6).unwrap_err();
    assert!(err.contains("düzensiz"), "{err}");
}

#[test]
fn taylor_of_nonlinear_problem() {
    let sol = series::taylor(&expr("y' = x^2 + y^2"), "y", "x", &[(0.0, 0, 1.0)], 6).unwrap();
    // 1 + x + x² + 4/3 x³ + 7/6 x⁴ + 6/5 x⁵ + 37/30 x⁶
    let want = |x: f64| 1.0 + x + x * x + 4.0 / 3.0 * x.powi(3) + 7.0 / 6.0 * x.powi(4) + 1.2 * x.powi(5) + 37.0 / 30.0 * x.powi(6);
    for x in [-0.4, 0.3, 1.0] {
        assert!((at(&sol.basis[0], &[("x", x)]) - want(x)).abs() < 1e-12);
    }
    assert!(series::taylor(&expr("x y' = 1"), "y", "x", &[(0.0, 0, 1.0)], 4).is_err());
}

struct Pde<'a> {
    eq: &'a str,
    ics: &'a [&'a str],
    /// residual from (u, u_x, u_t, u_xx, u_tt, x, t)
    residual: fn([f64; 7]) -> f64,
    points: &'a [(f64, f64)],
    /// (x, t, value)
    values: &'a [(f64, f64, f64)],
}

#[test]
fn partial_differential_equations() {
    let pi = std::f64::consts::PI;
    let cases = [
        Pde { eq: "u_t + 2 u_x + 3 u = 0", ics: &[r"u(x,0)=\sin x"], residual: |[u, x, t, ..]| t + 2.0 * x + 3.0 * u, points: &[(0.4, 0.3), (-1.0, 1.0)], values: &[(0.7, 0.0, 0.7f64.sin())] },
        Pde { eq: "u_t + x u_x = 0", ics: &["u(x,0)=x^2"], residual: |[_, ux, ut, _, _, x, _]| ut + x * ux, points: &[(0.4, 0.3), (-1.0, 1.0)], values: &[(0.7, 0.0, 0.49)] },
        Pde { eq: "u_t = 3 u_{xx}", ics: &["u(x,0)=x^4 + x"], residual: |[_, _, t, xx, ..]| t - 3.0 * xx, points: &[(0.4, 0.3)], values: &[(0.5, 0.0, 0.5625)] },
        Pde { eq: "u_t = 2 u_{xx} - u", ics: &[r"u(x,0)=3e^{-x^2+x}"], residual: |[u, _, t, xx, ..]| t - 2.0 * xx + u, points: &[(0.4, 0.3), (-0.5, 0.8)], values: &[(0.5, 0.0, 3.0 * 0.25f64.exp())] },
        Pde { eq: "u_t = u_{xx}", ics: &["u(x,0)=x(1-x)", "u(0,t)=0", "u(1,t)=0"], residual: |[_, _, t, xx, ..]| t - xx, points: &[(0.4, 0.05)], values: &[(0.3, 1e-4, 0.21 - 2e-4), (0.0, 0.1, 0.0), (1.0, 0.1, 0.0)] },
        Pde { eq: "u_t = u_{xx}", ics: &["u(x,0)=0", "u(0,t)=1", "u(2,t)=3"], residual: |[_, _, t, xx, ..]| t - xx, points: &[(0.4, 0.2)], values: &[(0.0, 0.3, 1.0), (2.0, 0.3, 3.0), (1.0, 50.0, 2.0)] },
        Pde { eq: "u_t = u_{xx}", ics: &["u(x,0)=x", "u_x(0,t)=0", "u_x(1,t)=0"], residual: |[_, _, t, xx, ..]| t - xx, points: &[(0.4, 0.1)], values: &[(0.3, 40.0, 0.5)] },
        Pde { eq: "u_t = u_{xx}", ics: &["u(x,0)=x", "u(0,t)=0", "u_x(1,t)=0"], residual: |[_, _, t, xx, ..]| t - xx, points: &[(0.4, 0.1)], values: &[(0.3, 1e-4, 0.3), (0.0, 0.2, 0.0)] },
        Pde { eq: "u_{tt} = 4 u_{xx}", ics: &[r"u(x,0)=\sin x", r"u_t(x,0)=\cos x"], residual: |[_, _, _, xx, tt, ..]| tt - 4.0 * xx, points: &[(0.4, 0.3)], values: &[(0.6, 0.0, 0.6f64.sin())] },
        Pde { eq: "u_{tt} = u_{xx}", ics: &[r"u(x,0)=\sin(\pi x)", r"u_t(x,0)=\sin(2\pi x)", "u(0,t)=0", "u(1,t)=0"], residual: |[_, _, _, xx, tt, ..]| tt - xx, points: &[(0.4, 0.3)], values: &[(0.5, 0.0, 1.0), (0.25, 0.25, (pi / 4.0).sin() * (pi / 4.0).cos() + 1.0 / (2.0 * pi))] },
        // y plays the role of t
        Pde { eq: "u_{xx} + u_{yy} = 0", ics: &["u(0,y)=0", "u(1,y)=0", "u(x,0)=0", r"u(x,1)=\sin(\pi x)"], residual: |[_, _, _, xx, tt, ..]| tt + xx, points: &[(0.4, 0.3)], values: &[(0.5, 1.0, 1.0), (0.5, 0.5, (pi / 2.0).sinh() / pi.sinh())] },
        Pde { eq: "u_{xx} + u_{yy} = 0", ics: &["u(0,y)=0", "u(1,y)=0", "u(x,0)=1", "u(x,1)=0"], residual: |[_, _, _, xx, tt, ..]| tt + xx, points: &[(0.4, 0.3)], values: &[] },
    ];
    for c in cases {
        let sol = pdsolve(c.eq, c.ics).unwrap_or_else(|e| panic!("{}: {e}", c.eq));
        let second = if c.eq.contains("yy") { "y" } else { "t" };
        let u = |x: f64, t: f64| at(sol.rhs(), &[("x", x), (second, t)]);
        for &(x, t) in c.points {
            let h = 1e-3;
            let o = u(x, t);
            let (a, b, p, q) = (u(x + h, t), u(x - h, t), u(x, t + h), u(x, t - h));
            let r = (c.residual)([o, (a - b) / (2.0 * h), (p - q) / (2.0 * h), (a - 2.0 * o + b) / (h * h), (p - 2.0 * o + q) / (h * h), x, t]);
            assert!(r.abs() < 1e-3 * (1.0 + o.abs()), "{} {:?}: residual {r} at ({x},{t}); {}", c.eq, c.ics, sol.to_latex());
        }
        for &(x, t, want) in c.values {
            let got = u(x, t);
            assert!((got - want).abs() < 1e-6, "{} {:?}: u({x},{t}) = {got} != {want}; {}", c.eq, c.ics, sol.to_latex());
        }
    }
}

#[test]
fn unsupported_pdes_are_refused() {
    for (eq, ics) in [
        ("u_t = -u_{xx}", &["u(x,0)=x"][..]),
        ("u_t = u_{xx} + x", &["u(x,0)=x"][..]),
        ("u_t = u u_{xx}", &[][..]),
        ("y' = y", &[][..]),
        ("u_t = u_{xx}", &["u(x,0)=x", "u(0,t)=0"][..]),
        ("u_t = u_{xx}", &["u(x,0)=x", "u(0,t)=t", "u(1,t)=0"][..]),
    ] {
        assert!(pdsolve(eq, ics).is_err(), "{eq}");
    }
}
