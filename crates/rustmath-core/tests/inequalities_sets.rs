//! WP13: general inequalities (periodic families, exp/log/root, exact surd endpoints) and sets.

use rustmath_core::sets::evaluate_set_latex;
use rustmath_core::{mathlist_to_expr, parse_auto, solve_inequality_steps};

fn ineq(src: &str) -> String {
    let e = mathlist_to_expr(&parse_auto(src)).unwrap();
    solve_inequality_steps(&e, "x").unwrap_or_else(|err| panic!("{src}: {err}")).result_latex
}

#[test]
fn trigonometric_inequalities_as_families() {
    let z = r",\quad k \in \mathbb{Z}";
    assert_eq!(ineq(r"\sin(x)>\frac{1}{2}"), format!(r"x \in \left(\frac{{\pi}}{{6}} + 2k\pi, \frac{{5\pi}}{{6}} + 2k\pi\right){z}"));
    assert_eq!(ineq(r"\cos(x)\le 0"), format!(r"x \in \left[\frac{{\pi}}{{2}} + 2k\pi, \frac{{3\pi}}{{2}} + 2k\pi\right]{z}"));
    assert_eq!(ineq(r"\tan(x)\ge 1"), format!(r"x \in \left[\frac{{\pi}}{{4}} + k\pi, \frac{{\pi}}{{2}} + k\pi\right){z}"));
    assert_eq!(ineq(r"\cos(2x)>0"), format!(r"x \in \left(-\frac{{\pi}}{{4}} + k\pi, \frac{{\pi}}{{4}} + k\pi\right){z}"));
    assert_eq!(
        ineq(r"\sin(x)>\frac{1}{3}"),
        format!(r"x \in \left(\arcsin\left(\frac{{1}}{{3}}\right) + 2k\pi, \pi - \arcsin\left(\frac{{1}}{{3}}\right) + 2k\pi\right){z}")
    );
    assert_eq!(ineq(r"\sin(x)\le 1"), r"x \in \mathbb{R}");
    assert_eq!(ineq(r"\cos(x)>2"), r"x \in \emptyset");
}

#[test]
fn exponential_logarithmic_radical_inequalities() {
    assert_eq!(ineq("2^x>8"), r"x \in \left(3, \infty\right)");
    assert_eq!(ineq("e^{x}<3"), r"x \in \left(-\infty, \ln\left(3\right)\right)");
    assert_eq!(ineq(r"\ln(x)>1"), r"x \in \left(e, \infty\right)");
    assert_eq!(ineq(r"\ln(x)\le 5"), r"x \in \left(0, e^{5}\right]");
    assert_eq!(ineq(r"\sqrt{x-1}<2"), r"x \in \left[1, 5\right)");
    assert_eq!(ineq(r"\frac{x}{x^2+1}\ge\frac{1}{4}"), r"x \in \left[2 - \sqrt{3}, 2 + \sqrt{3}\right]");
}

#[test]
fn quadratic_inequalities_with_surd_endpoints() {
    assert_eq!(ineq("x^2-2x-1>0"), r"x \in \left(-\infty, 1 - \sqrt{2}\right) \cup \left(1 + \sqrt{2}, \infty\right)");
    assert_eq!(ineq("x^2<3"), r"x \in \left(-\sqrt{3}, \sqrt{3}\right)");
    assert_eq!(ineq(r"x^2 \le 3"), r"x \in \left[-\sqrt{3}, \sqrt{3}\right]");
}

#[test]
fn half_open_intervals_and_integer_sets() {
    assert_eq!(evaluate_set_latex(r"[0,2)\cup(1,3]").unwrap(), r"\left[0, 3\right]");
    assert_eq!(evaluate_set_latex(r"[1,2)\setminus\{1\}").unwrap(), r"\left(1, 2\right)");
    assert_eq!(evaluate_set_latex(r"(0,1]^c").unwrap(), r"\left(-\infty, 0\right] \cup \left(1, \infty\right)");
    assert_eq!(evaluate_set_latex(r"\mathbb{N}\cap[0,5]").unwrap(), r"\left\{ 0,\; 1,\; 2,\; 3,\; 4,\; 5 \right\}");
    assert_eq!(evaluate_set_latex(r"\mathbb{Z}\cap(-2.5,3)").unwrap(), r"\left\{ -2,\; -1,\; 0,\; 1,\; 2 \right\}");
    assert!(evaluate_set_latex(r"\mathbb{Z}\cap[0,\infty)").is_err());
    assert_eq!(
        evaluate_set_latex(r"\bigcup_{k=1}^{3} [k, k+\frac12)").unwrap(),
        r"\left[1, \frac{3}{2}\right) \cup \left[2, \frac{5}{2}\right) \cup \left[3, \frac{7}{2}\right)"
    );
}
