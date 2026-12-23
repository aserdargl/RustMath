use rustmath_core::{eval, mathlist_to_expr, parse_auto};
fn check(s: &str, w: f64) {
    let got = eval(
        &mathlist_to_expr(&parse_auto(s)).unwrap(),
        &Default::default(),
    )
    .unwrap();
    assert!((got - w).abs() < 2e-12 * (1. + w.abs()), "{s} {got} vs {w}");
}
#[test]
fn slow_sums() {
    // Fourier sawtooth, mpmath zeta(1.01), sumem with integral=1/log(N).
    check(
        r"\sum_{n=1}^{\infty}\frac{\sin n}{n}",
        (std::f64::consts::PI - 1.) / 2.,
    );
    check(r"\sum_{n=1}^{\infty}\frac{1}{n^{1.01}}", 100.57794333849687);
    check(r"\sum_{n=2}^{\infty}\frac{1}{n\ln^2 n}", 2.109742801236892);
}
#[test]
fn oscillatory_and_improper() {
    // Direct antiderivatives on each side of the singular point.
    check(r"\int_0^{100}\sin(100x)\,dx", (1. - 10000f64.cos()) / 100.);
    check(r"\int_0^3(x-1)^{-2/3}\,dx", 3. * (1. + 2f64.cbrt()));
    check(r"\int_{-1}^1|x|^{-1/2}\,dx", 4.);
}
