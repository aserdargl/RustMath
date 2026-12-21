//! WP11–WP12: factorization over ℚ, together/apart/collect, Cardano/Ferrari, denesting.

use rustmath_core::algebra::{apart, collect, factor_full, together};
use rustmath_core::{expr_to_latex, mathlist_to_expr, parse_auto, solve_equation_steps, Expr};

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("{src}: {e}"))
}

fn factor(src: &str) -> String {
    expr_to_latex(&factor_full(&expr(src)).unwrap())
}

fn solve(src: &str) -> String {
    solve_equation_steps(&expr(src), "x").unwrap().result_latex
}

#[test]
fn factorization_over_q() {
    assert_eq!(factor("x^4+4"), r"\left(x^{2} - 2x + 2\right) \cdot \left(x^{2} + 2x + 2\right)");
    assert_eq!(factor("x^4+x^2+1"), r"\left(x^{2} - x + 1\right) \cdot \left(x^{2} + x + 1\right)");
    assert_eq!(
        factor("x^8-1"),
        r"\left(x - 1\right) \cdot \left(x + 1\right) \cdot \left(x^{2} + 1\right) \cdot \left(x^{4} + 1\right)"
    );
    assert_eq!(factor("2x^3-3x^2-11x+6"), r"\left(x - 3\right) \cdot \left(x + 2\right) \cdot \left(2x - 1\right)");
    assert_eq!(factor("x^5-x^4-x+1"), r"\left(x - 1\right)^{2} \cdot \left(x + 1\right) \cdot \left(x^{2} + 1\right)");
    assert_eq!(factor("x^3-x"), r"x \cdot \left(x - 1\right) \cdot \left(x + 1\right)");
    // Irreducible (minimal polynomial of √2 + √3).
    assert_eq!(factor("x^4-10x^2+1"), r"x^{4} - 10x^{2} + 1");
    // Multivariate: common monomial, homogeneous forms.
    assert_eq!(factor("x^2y-y"), r"y \cdot \left(x - 1\right) \cdot \left(x + 1\right)");
    assert_eq!(factor("x^3-y^3"), r"\left(x - y\right) \cdot \left(x^{2} + x \cdot y + y^{2}\right)");
    assert_eq!(factor("6x^2+5xy+y^2"), r"\left(2x + y\right) \cdot \left(3x + y\right)");
    // Rational expressions are reduced to lowest terms.
    assert_eq!(factor(r"\frac{x^2-1}{x^2+2x+1}"), r"\frac{x - 1}{x + 1}");
}

#[test]
fn together_apart_collect() {
    let t = |s: &str| expr_to_latex(&together(&expr(s)).unwrap());
    assert_eq!(t(r"\frac{1}{x}+\frac{1}{x+1}"), r"\frac{2x + 1}{x \cdot \left(x + 1\right)}");
    assert_eq!(t(r"\frac{x}{x^2-1}+\frac{1}{x+1}"), r"\frac{2x - 1}{\left(x - 1\right) \cdot \left(x + 1\right)}");
    let a = |s: &str| expr_to_latex(&apart(&expr(s), "x").unwrap());
    assert_eq!(a(r"\frac{1}{x^2-1}"), r"\frac{1}{2 \cdot \left(x - 1\right)} - \frac{1}{2 \cdot \left(x + 1\right)}");
    assert_eq!(a(r"\frac{1}{(x^2+1)(x^2+2)}"), r"\frac{1}{x^{2} + 1} - \frac{1}{x^{2} + 2}");
    assert_eq!(
        a(r"\frac{3x+5}{(x-1)^2(x+2)}"),
        r"\frac{1}{9 \cdot \left(x - 1\right)} + \frac{8}{3\left(x - 1\right)^{2}} - \frac{1}{9 \cdot \left(x + 2\right)}"
    );
    assert_eq!(expr_to_latex(&collect(&expr("(x+a)^2+b x"), "x").unwrap()), r"x^{2} + \left(2a + b\right) \cdot x + a^{2}");
}

#[test]
fn closed_form_cubics_and_quartics() {
    assert_eq!(
        solve("x^3-3x+1=0"),
        r"x_{1} = 2\cos\left(\frac{8\pi}{9}\right),\quad x_{2} = 2\cos\left(\frac{4\pi}{9}\right),\quad x_{3} = 2\cos\left(\frac{2\pi}{9}\right)"
    );
    let cardano = solve("x^3+x+1=0");
    assert!(cardano.starts_with(r"x_{1} = \sqrt[3]{-\frac{1}{2} + \frac{\sqrt{93}}{18}} + \sqrt[3]{-\frac{1}{2} - \frac{\sqrt{93}}{18}} \approx -0.6823278038"), "{cardano}");
    assert_eq!(
        solve("x^4-10x^2+1=0"),
        r"x_{1} = -\left(\sqrt{3} + \sqrt{2}\right),\quad x_{2} = -\left(\sqrt{3} - \sqrt{2}\right),\quad x_{3} = \sqrt{3} - \sqrt{2},\quad x_{4} = \sqrt{3} + \sqrt{2}"
    );
    assert_eq!(
        solve("x^4-2x^3+3x^2-2x-3=0"),
        r"x_{1} = \frac{1}{2} - \frac{\sqrt{5}}{2},\quad x_{2} = \frac{1}{2} + \frac{\sqrt{5}}{2},\quad x_{3} = \frac{1}{2} + \frac{\sqrt{11}}{2}\,i,\quad x_{4} = \frac{1}{2} - \frac{\sqrt{11}}{2}\,i"
    );
    let ferrari = solve("x^4-8x^2+8x+1=0");
    assert!(ferrari.contains(r"\sqrt{14 + 8\sqrt{2}}") && ferrari.contains(r"\approx 1.8085297436"), "{ferrari}");
    assert_eq!(solve("(x^2+1)(x^2+2)=0"), r"x_{1} = i,\quad x_{2} = -i,\quad x_{3} = \sqrt{2}\,i,\quad x_{4} = -\sqrt{2}\,i");
}

#[test]
fn radical_denesting() {
    use rustmath_core::tidy::tidy;
    let s = |src: &str| expr_to_latex(&tidy(&expr(src)));
    assert_eq!(s(r"\sqrt{3+2\sqrt{2}}"), r"\sqrt{2} + 1");
    assert_eq!(s(r"\sqrt{5-2\sqrt{6}}"), r"\sqrt{3} - \sqrt{2}");
    assert_eq!(s(r"\sqrt{7+4\sqrt{3}}"), r"2 + \sqrt{3}");
    assert_eq!(s(r"\sqrt{6}"), r"\sqrt{6}");
}
