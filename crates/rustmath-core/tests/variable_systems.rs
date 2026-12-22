//! Textbook fundamental matrices, independent finite differences and SciPy IVPs.
use rustmath_core::{eval, ode::systems::LinearSystem};
use std::collections::HashMap;
fn system(s: &str, ic: &[&str]) -> LinearSystem {
    LinearSystem::parse(s, None, ic, &HashMap::new()).unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn near(v: f64, w: f64) {
    assert!((v - w).abs() < 2e-7 * (1. + w.abs()), "{v} != {w}");
}

#[test]
fn verified_closed_systems() {
    let t = 0.6_f64;
    let a = t * t / 2.;
    let l = t.ln();
    let cases = [
        (
            r"\begin{cases}x'=-t y\\ y'=t x\end{cases}",
            ["x(0)=1", "y(0)=0"],
            [a.cos(), a.sin()],
            [-t * a.sin(), t * a.cos()],
        ),
        (
            r"\begin{cases}x'(t)&=t x(t)+y(t)\\y'(t)&=x(t)+t y(t)\end{cases}",
            ["y(0)=0", "x(0)=1"],
            [a.exp() * t.cosh(), a.exp() * t.sinh()],
            [a.exp() * (t * t.cosh() + t.sinh()), a.exp() * (t * t.sinh() + t.cosh())],
        ),
        (
            r"\begin{cases}t x'=x+y\\t y'=y\end{cases}",
            ["x(1)=0", "y(1)=1"],
            [t * l, t],
            [l + 1., 1.],
        ),
        (
            r"\begin{cases}t x'=2x-y\\t y'=x+2y\end{cases}",
            ["x(1)=1", "y(1)=0"],
            [t * t * l.cos(), t * t * l.sin()],
            [t * (2. * l.cos() - l.sin()), t * (2. * l.sin() + l.cos())],
        ),
        (
            r"\begin{cases}x'=y\\y'=-x+1\end{cases}",
            ["x(0)=0", "y(0)=0"],
            [1. - t.cos(), t.sin()],
            [t.sin(), t.cos()],
        ),
        (
            r"\begin{cases}x'=t x\\y'=t x+1\end{cases}",
            ["x(0)=1", "y(0)=1"],
            [a.exp(), a.exp() + t],
            [t * a.exp(), 1. + t * a.exp()],
        ),
        // SciPy DOP853/RK45, rtol 1e-13, atol 1e-15, y''=t y.
        (
            r"\begin{cases}x'=y\\y'=t x\end{cases}",
            ["x(0)=1", "y(0)=0"],
            [1.0362599788737454, 0.18260368948147476],
            [0.18260368948147476, t * 1.0362599788737454],
        ),
    ];
    for (eq, ic, expected, deriv) in cases {
        let sys = system(eq, &ic);
        let sol = sys.solve(None, 8).unwrap_or_else(|e| panic!("{eq}: {e}"));
        assert!(sol.remainder.is_none(), "{eq}: {sys:?} {}", sol.to_latex());
        if ic[0].contains("(1)") {
            assert!(sol.to_latex().contains("t>0"))
        }
        for (i, e) in sol.result.solutions.iter().enumerate() {
            let f = |z| eval(e, &HashMap::from([("t".into(), z)])).unwrap();
            near(f(t), expected[i]);
            near((f(t + 1e-5) - f(t - 1e-5)) / 2e-5, deriv[i]);
        }
    }
}

#[test]
fn matrix_permutation_and_general_solution() {
    let inline = system(r"\begin{cases}x'=y\\y'=-x\\x(0)=0\\y(0)=2\end{cases}", &[]);
    let result = inline.solve(None, 6).unwrap();
    near(
        eval(&result.result.solutions[0], &HashMap::from([("t".into(), 0.3)])).unwrap(),
        2. * 0.3_f64.sin(),
    );
    let sol = system(r"\begin{pmatrix}0&t\\-t&0\end{pmatrix}", &[])
        .solve(None, 6)
        .unwrap();
    assert_eq!(sol.result.constants.len(), 2);
    assert!(sol.remainder.is_none());
    let s = system(
        r"\begin{cases}z'=t x\\x'=y\\y'=0\end{cases}",
        &["y(0)=2", "z(0)=1", "x(0)=0"],
    );
    let sol = s.solve(None, 6).unwrap();
    assert!(sol.remainder.is_none());
    near(
        eval(&sol.result.solutions[0], &HashMap::from([("t".into(), 0.5)])).unwrap(),
        1. + 1. / 12.,
    );
}

#[test]
fn commuting_primitive_and_simultaneous_triangularization() {
    // B=t(1,t,t²)^T(t²,-2t,1), so B²=BB'=B'B=0 and exp(B)=I+B.
    let s = system(
        r"\begin{cases}x'=3t^2 x-4t y+z\\y'=4t^3 x-6t^2 y+2t z\\z'=5t^4 x-8t^3 y+3t^2 z\end{cases}",
        &["x(0)=0", "y(0)=0", "z(0)=1"],
    );
    let sol = s.solve(None, 6).unwrap();
    assert!(sol.result.method.contains("İntegraliyle"));
    let t = 0.81;
    for (e, v) in sol.result.solutions.iter().zip([t, t * t, 1. + t * t * t]) {
        near(eval(e, &HashMap::from([("t".into(), t)])).unwrap(), v);
    }
    let s = system(r"\begin{cases}x'=x+t y\\y'=x+t y\end{cases}", &["x(0)=1", "y(0)=1"]);
    let sol = s.solve(None, 6).unwrap();
    assert!(sol.result.method.contains("benzerlik"));
    for e in &sol.result.solutions {
        near(
            eval(e, &HashMap::from([("t".into(), t)])).unwrap(),
            (t + t * t / 2.).exp(),
        );
    }
}

#[test]
fn nonzero_center_and_removable_poles() {
    let s = system(r"\begin{cases}x'=\sin(t)y\\y'=-\sin(t)x\end{cases}", &[]);
    let sol = s.series(Some(1.), 9).unwrap();
    assert_eq!(sol.remainder, Some((1., 9)));
    let t = 1.12_f64;
    let phase = 1f64.cos() - t.cos();
    let vars = HashMap::from([("t".into(), t), ("C1".into(), 1.), ("C2".into(), 0.)]);
    near(eval(&sol.result.solutions[0], &vars).unwrap(), phase.cos());
    near(eval(&sol.result.solutions[1], &vars).unwrap(), -phase.sin());
    let singular = system(r"\begin{cases}x'=t y/t\\y'=x\end{cases}", &["x(0)=1", "y(0)=1"]);
    assert!(singular.solve(None, 7).is_err());
}

#[test]
fn ordinary_series_and_checked_ivp() {
    let s = system(
        r"\begin{cases}x'=t x+y\\y'=(1+t^2)x-y\end{cases}",
        &["x(0)=1", "y(0)=-1"],
    );
    let sol = s.solve(None, 18).unwrap();
    assert_eq!(sol.remainder, Some((0., 18)));
    assert!(sol.to_latex().contains("O\\left"));
    let curve = s.integrate(0.6).unwrap();
    // scipy.integrate.solve_ivp, rtol 1e-13, atol 1e-15.
    for (i, y) in [0.8349165992377001, -0.11765959237180641].into_iter().enumerate() {
        near(curve.ys.last().unwrap()[i], y);
        near(
            eval(&sol.result.solutions[i], &HashMap::from([("t".into(), 0.6)])).unwrap(),
            y,
        );
    }
}
#[test]
fn refuse_incomplete_nonlinear_and_singular_inputs() {
    let eq = r"\begin{cases}t x'=y\\t y'=-x\end{cases}";
    for ic in [
        &["x(0)=1"][..],
        &["x(0)=1", "y(1)=0"],
        &["x(-1)=1", "y(-1)=0"],
        &["x(0)=1", "y(0)=0"],
    ] {
        assert!(
            LinearSystem::parse(eq, None, ic, &HashMap::new())
                .and_then(|s| s.solve(None, 5))
                .is_err()
        );
    }
    assert!(LinearSystem::parse(r"\begin{cases}x'=x y\\y'=x\end{cases}", None, &[], &HashMap::new()).is_err());
    assert!(system(eq, &["x(1)=1", "y(1)=0"]).integrate(-1.).is_err());
}
