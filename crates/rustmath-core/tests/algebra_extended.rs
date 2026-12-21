use rustmath_core::cas::{eval, expr_to_latex, mathlist_to_expr};
use rustmath_core::parse_auto;
use rustmath_core::solve_exact::solve_system;
use rustmath_core::tidy::tidy;
use std::collections::HashMap;

fn expr(s: &str) -> rustmath_core::cas::Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

#[test]
fn trigonometric_identities() {
    for (src, want) in [
        (r"1+\tan^2 x", r"\sec^2 x"),
        (r"\sec^2 x - 1", r"\tan^2 x"),
        (r"3x - 3x\sin^2 x", r"3x\cos^2 x"),
        (r"\cos^2 x - \sin^2 x", r"\cos(2x)"),
        (r"\sin x \cos y + \cos x \sin y", r"\sin(x+y)"),
        (r"\cos x \cos y + \sin x \sin y", r"\cos(x-y)"),
        (r"\cosh^2 x - \sinh^2 x", "1"),
        (r"1-\tanh^2(2x)", r"\operatorname{sech}^2(2x)"),
    ] {
        let (a, b) = (tidy(&expr(src)), tidy(&expr(want)));
        assert_eq!(expr_to_latex(&a), expr_to_latex(&b), "{src}");
        let env = HashMap::from([("x".to_string(), 0.7), ("y".to_string(), 0.4)]);
        assert!((eval(&expr(src), &env).unwrap() - eval(&a, &env).unwrap()).abs() < 1e-13);
    }
}

#[test]
fn complex_solutions_of_systems() {
    let sys = |e: &[&str]| solve_system(&e.iter().map(|s| expr(s)).collect::<Vec<_>>()).unwrap();
    let s = sys(&["x^2+y^2=1", "x+y=3"]);
    assert_eq!(s.matches("(x, y").count(), 2, "{s}");
    assert!(s.contains(r"\sqrt{7}") && s.contains('i'), "{s}");
    let s = sys(&["x^3=y", "y^3=x"]);
    assert_eq!(s.matches("(x, y").count(), 9, "{s}");
}
