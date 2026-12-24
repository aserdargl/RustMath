//! Fields added together: random variables, tests, vector analysis, curvature, number theory,
//! delay equations, waves, finite elements, uncertainty, code generation and limits.
//! Expected values come from textbooks, SciPy/mpmath or a derivation by hand in the comment.
use std::collections::HashMap;
use std::time::{Duration, Instant};

use rustmath_core::limits::{self, Cancel, Stopped};
use rustmath_core::{Expr, eval, mathlist_to_expr, parse_auto, tools};

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn run(target: &str, input: &str) -> String {
    tools::run(target, input).expect("target").unwrap_or_else(|e| panic!("{input}: {e}"))
}
fn fails(target: &str, input: &str) -> String {
    tools::run(target, input).expect("target").expect_err(input)
}
/// Right-hand sides, one per line, as values at a point.
fn values(target: &str, input: &str, at: &[(&str, f64)]) -> Vec<f64> {
    let env: HashMap<String, f64> = at.iter().map(|(k, x)| (k.to_string(), *x)).collect();
    run(target, input)
        .lines()
        .map(|l| {
            let text = l.split_once(" = ").or_else(|| l.split_once("\\approx ")).map_or(l, |p| p.1);
            let text = text.split(" \\approx").next().unwrap_or(text);
            eval(&expr(text), &env).unwrap_or_else(|e| panic!("{l}: {e}"))
        })
        .collect()
}
fn close(a: &[f64], b: &[f64], tol: f64) {
    assert_eq!(a.len(), b.len(), "{a:?} {b:?}");
    for (x, y) in a.iter().zip(b) {
        assert!((x - y).abs() <= tol * (1.0 + y.abs()), "{a:?} {b:?}");
    }
}

#[test]
fn moments_of_symbolic_random_variables() {
    let at = [("mu", 1.3), ("μ", 1.3), ("sigma", 0.7), ("σ", 0.7)];
    // μ²+σ², σ², μ⁴+6μ²σ²+3σ⁴
    let (m, s) = (1.3f64, 0.7f64);
    let expected = [m * m + s * s, s * s, m.powi(4) + 6.0 * m * m * s * s + 3.0 * s.powi(4)];
    close(&values("random", "X~Normal(mu,sigma); E(X^2); Var(X); E(X^4)", &at), &expected, 1e-12);
    // ab/((a+b)²(a+b+1))
    close(&values("random", "X~Beta(a,b); Var(X)", &[("a", 2.0), ("b", 3.0)]), &[6.0 / 150.0], 1e-12);
    // Var(2X+Y) = 4/λ² + 3 and independence
    let at = [("lambda", 2.0), ("λ", 2.0)];
    close(&values("random", "X~Exponential(lambda); Y~Poisson(3); Var(2X+Y); E(X*Y); Cov(X,X+Y)", &at), &[4.0, 1.5, 0.25], 1e-12);
}

#[test]
fn probabilities_and_numeric_expectations() {
    // C(10,5)/2¹⁰ and (45+10+1)/2¹⁰
    close(&values("random", "X~Binomial(10,1/2); P(X=5); P(X>=8)", &[]), &[252.0 / 1024.0, 56.0 / 1024.0], 1e-12);
    // E cos X = e^{-1/2}, E|X| = √(2/π)
    let r = values("random", "X~Normal(0,1); E(cos(X)); E(abs(X))", &[]);
    close(&r, &[(-0.5f64).exp(), (2.0 / std::f64::consts::PI).sqrt()], 1e-9);
    for q in ["X~Cauchy(0,1); E(abs(X))", "X~Normal(0,1); E(e^(X^2))", "X~Student(2); Var(X)", "X~Cauchy(0,1); E(X)"] {
        fails("random", q);
    }
}

#[test]
fn hypothesis_tests_match_scipy() {
    let number = |out: &str, key: &str| -> f64 {
        let line = out.lines().find(|l| l.starts_with(key)).unwrap_or_else(|| panic!("{out}"));
        line[key.len()..].split(',').next().unwrap().trim().parse().unwrap()
    };
    // F for groups with means 2, 3, 6: between 26/2, within 6/6
    let out = run("test", "anova; 1,2,3; 2,3,4; 5,6,7");
    assert!((number(&out, "F =") - 13.0).abs() < 1e-9);
    assert!((number(&out, "p =") - 0.0065917969).abs() < 1e-9);
    // scipy.stats.kstest, exact p-values
    for (data, p) in [("0.34,0.56,2.47,0.14,-0.79,0.0,2.42", 0.2644752611581911), ("1.03,1.73,1.12,-1.3,1.26", 0.0567220154987082)] {
        let out = run("test", &format!("ks; {data}; mu=0; sigma=1.5"));
        assert!((number(&out, "p =") - p).abs() < 1e-9, "{out}");
    }
}

#[test]
fn curvature_of_known_spaces() {
    assert!(run("metric", "r,θ; diag(1,r^2)").ends_with("R = 0"));
    // Sphere of radius a: R = 2/a²
    let out = run("metric", "θ,φ; diag(a^2,a^2*sin(θ)^2)");
    let last = out.lines().last().unwrap().strip_prefix("R = ").unwrap();
    close(&[eval(&expr(last), &HashMap::from([("a".into(), 3.0)])).unwrap()], &[2.0 / 9.0], 1e-12);
    // Schwarzschild is a vacuum solution: no Ricci component is written
    let out = run("metric", "t,r,θ,φ; diag(-(1-2M/r),1/(1-2M/r),r^2,r^2*sin(θ)^2)");
    assert!(out.ends_with("R = 0") && !out.contains("R_{"), "{out}");
}

#[test]
fn vector_operators_in_curved_coordinates() {
    assert_eq!(run("nabla", "∇²(1/r); küresel"), "0");
    assert_eq!(run("nabla", "∇²(ln(r)); silindirik"), "0");
    // div(r² e_r) = 4r; Δ(r² cos θ) = (6−2) cos θ
    close(&values("nabla", "∇·(r^2,0,0); küresel", &[("r", 1.7)]), &[6.8], 1e-12);
    close(&values("nabla", "∇²(r^2*cos(θ)); küresel", &[("r", 1.7), ("θ", 0.4), ("theta", 0.4)]), &[4.0 * 0.4f64.cos()], 1e-12);
    assert_eq!(run("contract", "ii->; [[a,b],[c,d]]"), "a + d");
}

#[test]
fn number_theory_tools() {
    // Machin: π = 16 arctan(1/5) − 4 arctan(1/239)
    let out = run("relation", "pi; arctan(1/5); arctan(1/239)");
    assert!(out.contains("16") && out.contains('4'), "{out}");
    assert!(run("relation", "pi; e; sqrt(2)").contains("bulunamadı"));
    // √2+√3 is a root of x⁴−10x²+1
    let out = run("minpoly", "sqrt(2)+sqrt(3)").replace(['{', '}'], "");
    assert!(out.contains("x^4") && out.contains("10") && !out.contains("x^3"), "{out}");
    // Mazur torsion of the Cremona curve 26b in short form: Z/7
    assert!(run("curve", "a=-43; b=166").contains('7'));
}

#[test]
fn delay_equation_by_steps() {
    // y' = −y(x−1), y = 1 before 0: y = 1−x on [0,1], then 1−x+(x−1)²/2
    let h = Expr::Num(1.0);
    let s = rustmath_core::ode::delay::solve(&expr("y'(x)=-y(x-1)"), "y", "x", &h, rustmath_core::Rational::from_int(0), 3).unwrap();
    for (x, y) in [(0.5, 0.5), (1.5, -0.5 + 0.125), (2.5, -1.5 + 1.125 - 0.125 / 6.0)] {
        assert!((s.eval("x", x).unwrap() - y).abs() < 1e-12, "{x}");
    }
}

#[test]
fn finite_elements_against_exact_solutions() {
    use rustmath_core::fem::{End, Rectangle, interval};
    let (one, zero) = (Expr::Num(1.0), Expr::Num(0.0));
    // −u'' = x, u(0)=u(1)=0: u = (x − x³)/6
    let u = interval(&one, &zero, &expr("x"), 0.0, 1.0, (End::Value(0.0), End::Value(0.0)), 100).unwrap();
    assert!((u[50] - (0.5 - 0.125) / 6.0).abs() < 1e-5);
    // Centre of the unit square for −Δu = 1 (Timoshenko): 0.0736713
    let square = Rectangle { p: &one, q: &zero, f: &one, boundary: &zero, x: (0.0, 1.0), y: (0.0, 1.0) };
    let u = square.solve(32).unwrap();
    assert!((square.value(&u, 32, 0.5, 0.5) - 0.0736713).abs() < 2e-4);
}

#[test]
fn uncertainty_keeps_units() {
    // σ = 10 MPa, relative √(0.02²+0.02²+0.025²) = 0.03775
    let out = run("uncertainty", "F/(w*h); F=100±2 [N]; w=5.0±0.1 [mm]; h=2.0±0.05 [mm]; birim=[MPa]");
    assert!(out.starts_with("10.00 ± 0.38 MPa"), "{out}");
    assert!(run("uncertainty", "x-y; x=10±1; y=5±1; r(x,y)=1").starts_with('5'));
    assert!(run("uncertainty", "x^2; x=0±1").contains("Uyarı"));
    fails("uncertainty", "x+y; x=1±0.1 [mm]; y=2±0.1 [s]");
    fails("uncertainty", "x+y; x=1±0.1");
    // ∂(x²y) at (2,3) = 12 and 4
    let out = run("sensitivity", "x^2*y; x=2; y=3");
    assert!(out.contains("∂f/∂x = 12") && out.contains("∂f/∂y = 4"), "{out}");
}

#[test]
fn generated_code_shares_subexpressions() {
    let out = run("codegen", "sin(x*y)*exp(x*y)");
    assert_eq!(out.matches(".sin()").count(), 1, "{out}");
    assert_eq!(out.matches(".exp()").count(), 1, "{out}");
    assert!(run("codegen", "x^2; dil=cpp; ad=g").contains("std::array<double, 2> g(double x)"));
    fails("codegen", "gamma(x)");
}

#[test]
fn forms_keep_the_domain() {
    let out = run("forms", "(x^2-1)/(x^2+3x+2)");
    let factored = out.lines().find(|l| l.starts_with("çarpanlı")).unwrap();
    assert!(factored.contains("x + 1 \\ne 0"), "{out}");
}

#[test]
fn time_limit_and_cancel_return_no_result() {
    let forever = || loop {
        std::hint::black_box(rustmath_core::simplify(&expr("(x+1)^2/(x+1)")));
    };
    let start = Instant::now();
    let r: Result<(), _> = limits::run(Some(Duration::from_millis(100)), &Cancel::new(), forever);
    assert_eq!(r, Err(Stopped::TimeLimit));
    assert!(start.elapsed() < Duration::from_secs(5));
    let cancel = Cancel::new();
    let other = cancel.clone();
    let stopper = std::thread::spawn(move || {
        std::thread::sleep(Duration::from_millis(50));
        other.cancel();
    });
    let r: Result<(), _> = limits::run(None, &cancel, forever);
    assert_eq!(r, Err(Stopped::Cancelled));
    stopper.join().unwrap();
    // The thread is usable afterwards, and an unlimited run returns its value.
    assert_eq!(limits::run(None, &Cancel::new(), || 7), Ok(7));
}
