use rustmath_core::{
    LimitPoint, LimitPoint::*, LimitResult, mathlist_to_expr, parse_auto, symbolic_limit_exact,
};
fn limit(s: &str, p: LimitPoint) -> LimitResult {
    symbolic_limit_exact(&mathlist_to_expr(&parse_auto(s)).unwrap(), "x", p)
}
#[test]
fn punctured_branches() {
    // floor(t)+floor(-t)=-1 off the integers.
    for (s, p, w) in [
        (r"\lfloor x\rfloor+\lfloor -x\rfloor", Finite(0.), "-1"),
        ("1+floor(x)", Left(0.), "0"),
        ("1+floor(x)", Right(0.), "1"),
        ("floor(-x^2)", Finite(0.), "-1"),
        ("sign(x)*sign(-x)", Finite(0.), "-1"),
        ("|x|/x", Left(0.), "-1"),
        (r"2+\begin{cases}1&x<0\\3&x\ge0\end{cases}", Left(0.), "3"),
    ] {
        assert_eq!(limit(s, p).to_latex(), w, "{s}");
    }
    for s in ["1+floor(x)", "1e-13*floor(x)", "sin(floor(x))", "|x|/x"] {
        assert!(
            matches!(limit(s, Finite(0.)), LimitResult::Undefined(_)),
            "{s}"
        );
    }
}
#[test]
fn positive_base_derivative() {
    // d exp(x log a)/dx at zero.
    assert!(limit("(a^x-1)/x", Finite(0.)).to_latex().contains("ln"));
    assert!(!limit("a/x", Finite(0.)).to_latex().contains("farklı"));
}
#[test]
fn growth_hierarchy() {
    // Stirling, log=o(x^p), and first-order binomial expansion.
    for (f, w) in [
        ("ln(x)/sqrt(x)", "0"),
        ("ln x/sqrt x", "0"),
        ("ln ln x/ln x", "0"),
        ("(e^x-e^(-x))/(e^x+e^(-x))", "1"),
        ("ln(ln(x))/ln(x)", "0"),
        ("x!/x^x", "0"),
        ("2^x/x!", "0"),
        ("sqrt(x^2+x)-x", r"\frac{1}{2}"),
        ("sqrt(x^2+3x)-x", r"\frac{3}{2}"),
        (r"\sqrt[3]{x^3+x^2}-x", r"\frac{1}{3}"),
    ] {
        assert_eq!(limit(f, PosInfinity).to_latex(), w, "{f}");
    }
}
