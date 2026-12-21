//! WP8: exact limits, iterated / multiple / contour integrals, nested absolute values and
//! real interval-set algebra. Expected values are textbook results.

use std::collections::HashMap;
use std::f64::consts::PI;

use rustmath_core::sets::evaluate_set_latex;
use rustmath_core::{
    eval, eval_complex, eval_exact_big_rational, mathlist_to_expr, parse_auto, symbolic_limit_exact, Expr,
    LimitPoint, LimitResult,
};

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("{src}: {e}"))
}

fn limit(src: &str, point: LimitPoint) -> LimitResult {
    symbolic_limit_exact(&expr(src), "x", point)
}

fn limit_value(src: &str, point: LimitPoint) -> f64 {
    match limit(src, point) {
        LimitResult::Finite(v) => v,
        LimitResult::Symbolic(e) => eval(&e, &HashMap::new()).unwrap(),
        other => panic!("{src}: {other:?}"),
    }
}

fn exact(src: &str) -> String {
    eval_exact_big_rational(&expr(src), &HashMap::new())
        .unwrap_or_else(|| panic!("{src}: no exact value"))
        .to_string()
}

#[test]
fn indeterminate_forms_are_exact() {
    use LimitPoint::{Finite, PosInfinity};
    let cases: &[(&str, LimitPoint, f64)] = &[
        ("x*ln(x)", Finite(0.0), 0.0),
        ("(sin(x)-x)/x^3", Finite(0.0), -1.0 / 6.0),
        ("(tan(x)-sin(x))/x^3", Finite(0.0), 0.5),
        ("(e^x-1-x)/x^2", Finite(0.0), 0.5),
        ("sqrt(x^2+x)-x", PosInfinity, 0.5),
        ("x^(1/x)", PosInfinity, 1.0),
        ("(1+2/x)^x", PosInfinity, (2.0f64).exp()),
        ("((x+1)/(x-1))^x", PosInfinity, (2.0f64).exp()),
        ("(1-1/x)^(2x)", PosInfinity, (-2.0f64).exp()),
        ("(2^x-1)/x", Finite(0.0), 2f64.ln()),
        ("x^2/e^x", PosInfinity, 0.0),
        ("ln(x+1)-ln(x)", PosInfinity, 0.0),
        ("sin(x)/(x-pi)", Finite(PI), -1.0),
        ("x*(e^(1/x)-1)", PosInfinity, 1.0),
        ("1/x-1/sin(x)", Finite(0.0), 0.0),
    ];
    for (src, point, want) in cases {
        let got = limit_value(src, *point);
        assert!((got - want).abs() < 1e-12, "{src}: got {got}, want {want}");
    }
    assert_eq!(limit("(1+x)^(1/x)", LimitPoint::Finite(0.0)).to_latex(), "e");
    assert!(matches!(limit("e^x/x^10", LimitPoint::PosInfinity), LimitResult::PosInfinity));
    assert!(matches!(limit("1/x", LimitPoint::Left(0.0)), LimitResult::NegInfinity));
}

#[test]
fn nested_and_multiple_integrals() {
    assert_eq!(exact(r"\int_0^1 \int_0^2 x y \, dy \, dx"), "1");
    assert_eq!(exact(r"\int_0^1 \int_0^x x y \, dy \, dx"), "1/8");
    assert_eq!(exact(r"\int_0^1\int_0^1\int_0^1 x y z \, dz \, dy \, dx"), "1/8");
    assert_eq!(exact(r"\iint_{[0,1]\times[0,2]} x y \, dx \, dy"), "1");
    assert_eq!(exact(r"\iint_{0 \le x \le 1, 0 \le y \le x} x y \, dy \, dx"), "1/8");
    assert_eq!(exact(r"\iiint_{[0,1]\times[0,1]\times[0,2]} x y z \, dx \, dy \, dz"), "1/2");
    assert_eq!(exact(r"\iint_{[0,1]^2} x y \, dA"), "1/4");
    assert_eq!(exact(r"\iiint_{[0,1]^3} x y z \, dV"), "1/8");
    // Quarter disc area, non-polynomial inner bound -> numeric.
    let quarter = eval(&expr(r"\int_0^1 \int_0^{\sqrt{1-x^2}} 1 \, dy \, dx"), &HashMap::new()).unwrap();
    assert!((quarter - PI / 4.0).abs() < 1e-8, "{quarter}");
    let mixed = eval(&expr(r"\int_0^{\pi} \int_0^{1} y \sin x \, dy \, dx"), &HashMap::new()).unwrap();
    assert!((mixed - 1.0).abs() < 1e-10);
}

#[test]
fn contour_integrals_by_residues() {
    let contour = |src: &str| eval_complex(&expr(src), &HashMap::new()).unwrap();
    let z = contour(r"\oint_{|z|=1} \frac{1}{z} \, dz");
    assert!(z.re.abs() < 1e-12 && (z.im - 2.0 * PI).abs() < 1e-10);
    let z = contour(r"\oint_{|z|=1} \frac{e^z}{z^3} \, dz");
    assert!((z.im - PI).abs() < 1e-10);
    let z = contour(r"\oint_{|z-3|=1} \frac{1}{z} \, dz");
    assert!(z.re.abs() < 1e-12 && z.im.abs() < 1e-12);
    let z = contour(r"\oint_{|z|=2} \frac{z}{z^2+1} \, dz");
    assert!((z.im - 2.0 * PI).abs() < 1e-10);
    assert!(mathlist_to_expr(&parse_auto(r"\oint_{|z|=1} \frac{1}{z-1} \, dz")).is_err());
}

#[test]
fn nested_absolute_values() {
    let at = |src: &str, x: f64| eval(&expr(src), &HashMap::from([("x".to_string(), x)])).unwrap();
    assert_eq!(at("||x|-1|", -3.0), 2.0);
    assert_eq!(at(r"\lvert \lvert x \rvert - 1 \rvert", -3.0), 2.0);
    assert_eq!(at(r"\left| \left| x \right| - 1 \right|", 0.5), 0.5);
    assert_eq!(at(r"\left\lvert x \right\rvert", -4.0), 4.0);
    assert_eq!(at("|x|+|2x|", -1.0), 3.0);
}

#[test]
fn interval_set_algebra() {
    let set = |src: &str| evaluate_set_latex(src).unwrap_or_else(|e| panic!("{src}: {e}"));
    assert_eq!(set(r"[0,1] \cup [1,2]"), r"\left[0, 2\right]");
    assert_eq!(set(r"(0,2) \cap [1,3]"), r"\left[1, 2\right)");
    assert_eq!(set(r"[0,5] \setminus (1,2)"), r"\left[0, 1\right] \cup \left[2, 5\right]");
    assert_eq!(set(r"[0,1] \cap [2,3]"), r"\emptyset");
    assert_eq!(set(r"\mathbb{R} \setminus \{0\}"), r"\left(-\infty, 0\right) \cup \left(0, \infty\right)");
    assert_eq!(
        set(r"\bigcup_{k=1}^{3} [k, k+\frac{1}{2}]"),
        r"\left[1, \frac{3}{2}\right] \cup \left[2, \frac{5}{2}\right] \cup \left[3, \frac{7}{2}\right]"
    );
    assert_eq!(set(r"\bigcap_{n=1}^{5} (-\frac{1}{n}, \frac{1}{n})"), r"\left(-\frac{1}{5}, \frac{1}{5}\right)");
    assert_eq!(set(r"\{1,2,3\} \cup [2,4]"), r"\left[2, 4\right] \cup \left\{ 1 \right\}");
}
