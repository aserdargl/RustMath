use rustmath_core::{
    calculus::taylor_series, eval, mathlist_to_expr, parse_auto, poly::UniPoly,
    solve_equation_steps, transforms::laplace,
};
fn expr(s: &str) -> rustmath_core::Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}
#[test]
fn removable() {
    // Bernoulli numbers B0..B6 divided by factorials.
    let p = taylor_series(&expr("x/(e^x-1)"), "x", 0., 6).unwrap();
    assert_eq!(
        UniPoly::from_expr(&p, "x").unwrap(),
        UniPoly::from_expr(&expr("1-x/2+x^2/12-x^4/720+x^6/30240"), "x").unwrap()
    );
}
#[test]
fn laplace_integrals() {
    // mpmath.quad on (0,1,infinity) with s=2.
    for (s, w) in [
        ("sin t/t", 0.4636476090008061),
        ("ln t", -0.6351814227307391),
    ] {
        let f = laplace(&expr(s), "t", "s").unwrap();
        let v = eval(&f, &[("s".into(), 2.)].into()).unwrap();
        assert!((v - w).abs() < 1e-12, "{f:?}");
    }
}
#[test]
fn filter_after_squaring_or_combining() {
    // Candidates {-3,7}, {1,6}, {-1,2}; direct substitution removes 1 and -1.
    for (s, w) in [
        ("|x-2|=5", r"x = -3,\quad x = 7"),
        ("sqrt(x+3)=x-3", "x = 6"),
        ("ln x+ln(x-1)=ln 2", "x = 2"),
    ] {
        assert_eq!(
            solve_equation_steps(&expr(s), "x").unwrap().result_latex,
            w,
            "{s}"
        );
    }
}
