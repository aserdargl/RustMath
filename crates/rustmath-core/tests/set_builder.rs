use rustmath_core::sets::evaluate_set_latex;
#[test]
fn solution_intervals() {
    // x²-4=(x+2)(x-2); keep the open endpoints on intersection.
    for (s, w) in [
        (r"\{x \mid x^2<4\}", r"\left(-2, 2\right)"),
        (r"\{x : x^2<4\}\cap[0,3]", r"\left[0, 2\right)"),
        (r"\{t : t^2\le0\}", r"\left\{ 0 \right\}"),
    ] {
        assert_eq!(evaluate_set_latex(s).unwrap(), w);
    }
}
