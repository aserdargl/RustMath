//! Inputs that returned a wrong or silently incomplete answer. Expected values come from
//! series expansions, integer identities (Fibonacci numbers) and substitution by hand.
use std::collections::HashMap;

use rustmath_core::{
    LimitPoint, LimitResult, dsolve_latex, eval, eval_accurate, evaluate_latex, find_roots, mathlist_to_expr,
    parse_auto, solve_equation_steps, symbolic_limit, symbolic_limit_exact, taylor_series,
};
use rustmath_core::matrix_expr::evaluate_matrix_program;

fn expr(source: &str) -> rustmath_core::Expr {
    mathlist_to_expr(&parse_auto(source)).unwrap()
}

fn limit(source: &str, point: LimitPoint) -> Option<f64> {
    match symbolic_limit_exact(&expr(source), "x", point) {
        LimitResult::Finite(v) => Some(v),
        LimitResult::Symbolic(e) => eval(&e, &HashMap::new()).ok(),
        _ => None,
    }
}

fn ode(source: &str, ics: &[(f64, usize, f64)]) -> Result<String, String> {
    dsolve_latex(source, Some("y"), Some("x"), ics).map(|s| s.to_latex())
}

#[test]
fn cancellation_does_not_decide_a_limit() {
    for (source, expected) in [
        ("(1-cos(x^10))/x^20", 0.5),
        ("(exp(x^8)-1-x^8)/x^16", 0.5),
        ("(sin(x^9)-x^9)/x^27", -1.0 / 6.0),
        ("(atan(x^9)-x^9)/x^27", -1.0 / 3.0),
        ("(tan(sin(x))-sin(tan(x)))/x^7", 1.0 / 30.0),
    ] {
        for point in [LimitPoint::Finite(0.0), LimitPoint::Right(0.0), LimitPoint::Left(0.0)] {
            let value = limit(source, point).unwrap_or_else(|| panic!("{source}"));
            assert!((value - expected).abs() < 1e-12, "{source}: {value}");
        }
    }
    assert_eq!(limit("(1-cos(1/x^5))*x^10", LimitPoint::PosInfinity), Some(0.5));
    assert!(matches!(symbolic_limit(&expr("(1-cos(x^10))/x^20"), "x", LimitPoint::Finite(0.0)), LimitResult::Finite(v) if v == 0.5));
    // Slow but genuine limits are not affected by the check.
    assert_eq!(limit("x*ln(x)", LimitPoint::Right(0.0)), Some(0.0));
    assert_eq!(limit("sin(x)/x", LimitPoint::PosInfinity), Some(0.0));
}

#[test]
fn taylor_coefficients_are_exact_and_fast() {
    let started = std::time::Instant::now();
    let coefficient = |source: &str, center: f64, order: usize| {
        // The top coefficient is the difference between two orders, taken at distance 1.
        let at = |n| {
            let p = taylor_series(&expr(source), "x", center, n).unwrap();
            eval(&p, &HashMap::from([("x".to_string(), center + 1.0)])).unwrap()
        };
        at(order) - at(order - 1)
    };
    for (source, center, order, expected) in [
        ("tan(x)", 0.0, 15, 929_569.0 / 638_512_875.0),
        ("exp(sin(x))", 0.0, 8, 31.0 / 5760.0),
        ("sqrt(1+x)", 0.0, 6, -21.0 / 1024.0),
        ("asin(x)", 0.0, 7, 5.0 / 112.0),
        ("ln(x)", 1.0, 20, -1.0 / 20.0),
        ("1/(1-x-x^2)", 0.0, 30, 1_346_269.0),
        ("atan(x)", 0.0, 21, 1.0 / 21.0),
        ("tanh(x)", 0.0, 5, 2.0 / 15.0),
        ("cosh(x)^2", 0.0, 4, 1.0 / 3.0),
    ] {
        let got = coefficient(source, center, order);
        assert!((got - expected).abs() < 1e-9 * expected.abs().max(1e-3), "{source}: {got}");
    }
    let latex = rustmath_core::expr_to_latex(&taylor_series(&expr("exp(-x)"), "x", 0.0, 19).unwrap());
    assert!(latex.starts_with(r"-\frac{1}{121645100408832000} \cdot x^{19} + "), "{latex}");
    assert!(latex.ends_with("- x + 1"), "{latex}");
    assert!(started.elapsed().as_secs() < 5);
    assert!(taylor_series(&expr("sqrt(x)"), "x", 0.0, 3).is_err());
    assert!(taylor_series(&expr("1/x"), "x", 0.0, 3).is_err());
}

#[test]
fn matrix_powers_keep_every_digit() {
    let run = |source: &str| evaluate_matrix_program(source, &HashMap::new()).map(|v| v.to_latex());
    let fib = r"A := \begin{pmatrix}1&1\\1&0\end{pmatrix}; ";
    let hundred = run(&format!("{fib} A^{{100}}")).unwrap();
    for digits in ["573147844013817084101", "354224848179261915075", "218922995834555169026"] {
        assert!(hundred.contains(digits), "{hundred}");
    }
    // A power times its inverse is exactly the identity.
    assert_eq!(run(&format!("{fib} A^{{300}} A^{{-300}}")).unwrap(), r"\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}");
    assert!(run(r"\begin{pmatrix}1/3&0\\0&1\end{pmatrix}^{30}").unwrap().contains(r"\frac{1}{205891132094649}"));
    assert!(run(r"\begin{pmatrix}0.5&0.1\\0.2&0.3\end{pmatrix}^{40}").unwrap().contains("1.69550626043216"));
    assert!(run(&format!("{fib} A^{{1000000}}")).is_err());
}

#[test]
fn lost_digits_are_recomputed() {
    for (source, expected) in [
        (r"e^{\pi\sqrt{163}}-262537412640768744", -7.499_274_028_018_143e-13),
        (r"\frac{1-\cos(10^{-9})}{10^{-18}}", 0.5),
        (r"\ln(1+10^{-18})", 1e-18),
        (r"\sqrt{10^{20}+1}-10^{10}", 5e-11),
        (r"\sqrt{2}\cdot\sqrt{2}-2", 0.0),
        (r"\Gamma(0.5)-\sqrt{\pi}", 0.0),
        (r"\sin(1)+\cos(1)", 1f64.sin() + 1f64.cos()),
    ] {
        let value = evaluate_latex(source, &HashMap::new()).unwrap().to_f64();
        assert!((value - expected).abs() <= 1e-12 * expected.abs(), "{source}: {value:e}");
    }
    let x = HashMap::from([("x".to_string(), 1e-9)]);
    assert!((eval_accurate(&expr("cos(x)-1"), &x).unwrap() + 5e-19).abs() < 1e-30);
}

#[test]
fn singular_boundary_values_keep_their_constant() {
    let pi = std::f64::consts::PI;
    for (source, frequency) in [("y''+y=0", 1.0_f64), ("y''+4y=0", 2.0)] {
        let sol = dsolve_latex(source, Some("y"), Some("x"), &[(0.0, 0, 0.0), (pi, 0, 0.0)]).unwrap();
        assert_eq!(sol.constants.len(), 1, "{}", sol.to_latex());
        let env = HashMap::from([("x".to_string(), 0.4), (sol.constants[0].clone(), 3.0)]);
        let y = eval(sol.rhs().unwrap(), &env).unwrap();
        assert!((y - 3.0 * (0.4 * frequency).sin()).abs() < 1e-12);
    }
    assert!(ode("y''+y=0", &[(0.0, 0, 0.0), (pi, 0, 1.0)]).unwrap_err().contains("çözüm yok"));
    assert_eq!(ode("y''+y=0", &[(0.0, 0, 0.0), (pi / 2.0, 0, 1.0)]).unwrap(), r"y = \sin\left(x\right)");
}

#[test]
fn solutions_outside_the_family_are_listed() {
    let values = |source: &str, ics: &[(f64, usize, f64)], x: f64| -> Vec<f64> {
        let sol = dsolve_latex(source, Some("y"), Some("x"), ics).unwrap();
        sol.alternatives
            .iter()
            .map(|a| match &a.solution {
                rustmath_core::Expr::Equation(_, rhs) => eval(rhs, &HashMap::from([("x".to_string(), x)])).unwrap(),
                other => panic!("{other:?}"),
            })
            .collect()
    };
    assert_eq!(values("y'=y^2", &[], 0.3), [0.0]);
    assert_eq!(values("y'+y=y^3", &[], 0.3), [-1.0, 0.0, 1.0]);
    assert_eq!(values("y'=sqrt(y)", &[], 0.3), [0.0]);
    // y = 1 is the member C = 0 of the logistic family.
    assert_eq!(values("y'=y*(1-y)", &[], 0.3), [0.0]);
    assert_eq!(values("y=x*y'+(y')^2", &[], 2.0), [-1.0]);
    // Two lines of the Clairaut family pass through (1, 2).
    assert_eq!(values("y=x*y'+(y')^2", &[(1.0, 0, 2.0)], 5.0), [-6.0]);
    // y = 0 and y = x²/4 (x ≥ 0) both start at the origin.
    assert_eq!(values("y'=sqrt(y)", &[(0.0, 0, 0.0)], 2.0), [1.0]);
    assert!(ode("y'=x*sin(y)", &[]).unwrap().contains(r"\sin\left(y\right) = 0"));
    for (source, ics) in [("y'=y", &[][..]), ("y'=y^2", &[(0.0, 0, 1.0)][..]), ("y'=1+y^2", &[(0.0, 0, 0.0)][..])] {
        assert!(values(source, ics, 0.3).is_empty(), "{source}");
    }
}

#[test]
fn a_delayed_argument_is_not_a_product() {
    assert!(ode("y'(x)=y(x-1)", &[]).unwrap_err().contains("Gecikmeli"));
    assert!(ode("y'(x)=y(x)", &[]).is_ok());
    assert!(ode("y'=y(1-y)", &[]).is_ok());
}

#[test]
fn fast_oscillation_does_not_hide_roots() {
    // sin(50x) = 0.99999x: compare with sign changes on a grid of 1e-5.
    let f = |x: f64| (50.0 * x).sin() - 0.99999 * x;
    let mut expected = 1; // x = 0 lies on the grid
    for k in -110_000..110_000 {
        let (a, b) = (f64::from(k) * 1e-5, f64::from(k + 1) * 1e-5);
        expected += i32::from(f(a) * f(b) < 0.0);
    }
    let found = find_roots(&expr("sin(50x)-0.99999x"), "x", &HashMap::new());
    assert_eq!(found.len() as i32, expected);
    let steps = solve_equation_steps(&expr("sin(50x)=0.99999x"), "x").unwrap();
    assert!(steps.result_latex.contains("aralığı tarandı"));
}

#[test]
fn large_discriminants_finish() {
    let started = std::time::Instant::now();
    let answer = solve_equation_steps(&expr("x^2=10^10*x+1"), "x").unwrap().result_latex;
    assert!(answer.contains(r"\sqrt{25000000000000000001}"), "{answer}");
    assert!(answer.contains(r"10^{-10}"), "{answer}");
    assert!(started.elapsed().as_secs() < 5);
    let answer = solve_equation_steps(&expr("x^2-1000000014000000049=0"), "x").unwrap().result_latex;
    assert_eq!(answer, r"x_{1} = -1000000007,\quad x_{2} = 1000000007");
    let answer = solve_equation_steps(&expr("x^2-2x-100000000000000000039=0"), "x").unwrap().result_latex;
    assert!(answer.contains(r"\sqrt{100000000000000000040}") || answer.contains(r"2\sqrt{25000000000000000010}"), "{answer}");
}
