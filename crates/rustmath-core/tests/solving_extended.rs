//! WP10: exact equation, system and inequality solving.

use rustmath_core::solve_exact::solve_system;
use rustmath_core::{mathlist_to_expr, parse_auto, solve_equation_steps, solve_inequality_steps, Expr};

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("{src}: {e}"))
}

fn solve(src: &str) -> String {
    solve_equation_steps(&expr(src), "x").unwrap_or_else(|e| panic!("{src}: {e}")).result_latex
}

fn inequality(src: &str) -> String {
    solve_inequality_steps(&expr(src), "x").unwrap_or_else(|e| panic!("{src}: {e}")).result_latex
}

#[test]
fn trigonometric_general_solutions() {
    let z = r",\quad k\in\mathbb{Z}";
    assert_eq!(solve(r"\cos(2x)=0"), format!(r"x = \frac{{\pi}}{{4}} + \frac{{k\pi}}{{2}}{z}"));
    assert_eq!(solve(r"\tan(x)=1"), format!(r"x = \frac{{\pi}}{{4}} + k\pi{z}"));
    assert_eq!(solve(r"\tan(x)=\sqrt{3}"), format!(r"x = \frac{{\pi}}{{3}} + k\pi{z}"));
    assert_eq!(solve(r"\sin(x)=\cos(x)"), format!(r"x = \frac{{\pi}}{{4}} + k\pi{z}"));
    assert_eq!(solve(r"\sin(x)\cos(x)=0"), format!(r"x = \frac{{k\pi}}{{2}}{z}"));
    assert_eq!(solve(r"\sin^2(x)=\cos^2(x)"), format!(r"x = \frac{{\pi}}{{4}} + \frac{{k\pi}}{{2}}{z}"));
    assert_eq!(solve(r"\sin(2x+\frac{\pi}{3})=1"), format!(r"x = \frac{{\pi}}{{12}} + k\pi{z}"));
    assert_eq!(solve(r"\sqrt{3}\sin(x)=\cos(x)"), format!(r"x = \frac{{\pi}}{{6}} + k\pi{z}"));
    assert_eq!(
        solve(r"2\sin^2(x)-\sin(x)-1=0"),
        format!(r"x = -\frac{{\pi}}{{6}} + 2k\pi,\quad x = \frac{{\pi}}{{2}} + 2k\pi,\quad x = \frac{{7\pi}}{{6}} + 2k\pi{z}")
    );
    let cos = solve(r"\cos(x)=-\frac{\sqrt{3}}{2}");
    assert!(cos.contains(r"\frac{5\pi}{6}") && cos.contains(r"-\frac{5\pi}{6}"), "{cos}");
    assert_eq!(solve(r"\sin(x)=2"), r"\emptyset");
}

#[test]
fn exponential_logarithmic_and_lambert() {
    assert_eq!(solve(r"e^{2x}-3e^x+2=0"), r"x_{1} = 0,\quad x_{2} = \ln\left(2\right)");
    assert_eq!(solve("2^{x+1}=8"), "x = 2");
    assert_eq!(solve(r"\ln(x)+\ln(x-1)=\ln(6)"), "x = 3");
    assert!(solve("x e^x=1").starts_with(r"x = W\left(1\right) \approx 0.567143290409"));
}

#[test]
fn polynomial_roots_in_closed_form() {
    assert_eq!(
        solve("x^6=64"),
        r"x_{1} = 2,\quad x_{2} = 1 + \sqrt{3}\,i,\quad x_{3} = -1 + \sqrt{3}\,i,\quad x_{4} = -2,\quad x_{5} = -1 - \sqrt{3}\,i,\quad x_{6} = 1 - \sqrt{3}\,i"
    );
    assert_eq!(solve("x^4=16"), r"x_{1} = 2,\quad x_{2} = 2\,i,\quad x_{3} = -2,\quad x_{4} = -2\,i");
    assert!(solve("x^3-2=0").starts_with(r"x_{1} = \sqrt[3]{2}"));
    assert!(solve("x^4+1=0").contains(r"\frac{\sqrt{2}}{2} + \frac{\sqrt{2}}{2}\,i"));
    // Numeric roots that are exact fractions are shown exactly.
    assert_eq!(solve(r"\frac{1}{x}+\frac{1}{x-1}=0"), r"x = \frac{1}{2}");
    assert_eq!(solve(r"\sqrt{x+3}=x-3"), "x = 6");
}

#[test]
fn systems() {
    let sys = |eqs: &[&str]| solve_system(&eqs.iter().map(|e| expr(e)).collect::<Vec<_>>()).unwrap();
    assert_eq!(sys(&["x+y=3", "x-y=1"]), r"x = 2,\quad y = 1");
    assert_eq!(sys(&["2x+3y-z=1", "x-y+2z=5", "3x+y+z=6"]), r"x = \frac{7}{5},\quad y = 0,\quad z = \frac{9}{5}");
    assert!(sys(&["x+y=1", "2x+2y=3"]).contains("tutarsız"));
    let free = sys(&["x+y+z=1", "x-y=0"]);
    assert!(free.contains("serbest"), "{free}");
    let circle = sys(&["x^2+y^2=25", "x+y=7"]);
    assert!(circle.contains(r"\left(3, 4\right)") && circle.contains(r"\left(4, 3\right)"), "{circle}");
}

#[test]
fn inequalities_by_sign_chart() {
    assert_eq!(inequality(r"\frac{x-1}{x+2}\ge 0"), r"x \in \left(-\infty, -2\right) \cup \left[1, \infty\right)");
    assert_eq!(inequality(r"\frac{x^2-1}{x-3}<0"), r"x \in \left(-\infty, -1\right) \cup \left(1, 3\right)");
    assert_eq!(inequality("|x-1|<2"), r"x \in \left(-1, 3\right)");
    assert_eq!(inequality(r"|x^2-4|\le 5"), r"x \in \left[-3, 3\right]");
}

#[test]
fn tidy_gives_textbook_forms_and_keeps_domains() {
    use rustmath_core::tidy::tidy;
    use rustmath_core::{differentiate, eval, expr_to_latex, symbolic_integrate};
    use std::collections::HashMap;
    let t = |src: &str| expr_to_latex(&tidy(&expr(src)));
    assert_eq!(t("(e^x)^2"), "e^{2x}");
    assert_eq!(t(r"\ln(e^{3x})"), "3x");
    assert_eq!(t(r"2\sin(x)\cos(x)"), r"\sin\left(2x\right)");
    assert_eq!(t(r"\frac{\sin(x)}{\cos(x)}"), r"\tan\left(x\right)");
    assert_eq!(t(r"x \cdot x^2 / x^4"), r"\frac{1}{x}");
    // Domain-preserving: no cancellation of factors that may vanish.
    assert_eq!(t("x/x"), r"\frac{x}{x}");
    assert_eq!(t(r"(\sqrt{x})^2"), r"\left(\sqrt{x}\right)^{2}");
    let d = differentiate(&expr(r"\ln(\ln(x+2))"), "x").unwrap();
    assert_eq!(expr_to_latex(&tidy(&d)), r"\frac{1}{\left(x + 2\right) \cdot \ln\left(x + 2\right)}");
    let i = symbolic_integrate(&expr("x e^{2x}"), "x").unwrap();
    assert_eq!(expr_to_latex(&tidy(&i)), r"\frac{x \cdot e^{2x}}{2} - \frac{e^{2x}}{4}");
    // Every tidied result equals its input numerically.
    for src in [r"\frac{x}{\sqrt{1+x^2}}", r"\arctan(e^x)", r"x^2 e^{-x}", r"\tan(x)^2", r"\frac{e^{2x}}{x}"] {
        let d = differentiate(&expr(src), "x").unwrap();
        let tidied = tidy(&d);
        for x in [0.3, 0.9, 1.7] {
            let env = HashMap::from([("x".to_string(), x)]);
            let (a, b) = (eval(&d, &env).unwrap(), eval(&tidied, &env).unwrap());
            assert!((a - b).abs() < 1e-10 * (1.0 + a.abs()), "{src} at {x}: {a} vs {b}");
        }
    }
}
