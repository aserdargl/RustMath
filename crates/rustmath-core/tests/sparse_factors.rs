use rustmath_core::{
    Expr, algebra::factor_full, mathlist_to_expr, parser::parse_algebra, poly::MultiPoly,
};
#[test]
fn textbook_products() {
    // Compare against hand-factored polynomials independently of factor order.
    let parse = |s| mathlist_to_expr(&parse_algebra(s)).unwrap();
    for (s, expected) in [
        ("a^2b-ab^2", "a*b*(a-b)"),
        ("x^2y^2-1", "(x*y-1)*(x*y+1)"),
        ("ab+ac+db+dc", "(a+d)*(b+c)"),
        ("x^3+y^3+z^3-3xyz", "(x+y+z)*(x^2+y^2+z^2-x*y-x*z-y*z)"),
    ] {
        let f = factor_full(&parse(s)).unwrap();
        assert!(matches!(f, Expr::Mul(..)), "{s} {f:?}");
        assert_eq!(
            MultiPoly::from_expr(&f).unwrap(),
            MultiPoly::from_expr(&parse(expected)).unwrap(),
            "{s}"
        );
    }
}
