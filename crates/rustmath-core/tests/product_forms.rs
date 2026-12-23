use rustmath_core::{
    Expr, mathlist_to_expr, parse_auto, parser::parse_algebra, poly::expand, tidy::tidy,
};
#[test]
fn binomial_and_root_products() {
    // Binomial theorem and multiplication of positive radicals.
    for s in [
        "(a+b)^2-a^2-2ab-b^2",
        "(a+b)^2-a^2-2*b*a-b^2",
        r"\sqrt2\sqrt3-\sqrt6",
    ] {
        let e = mathlist_to_expr(&parse_algebra(s)).unwrap();
        assert_eq!(tidy(&e), Expr::Num(0.), "{s}");
        assert_eq!(expand(&e), Expr::Num(0.), "{s}");
    }
    assert_eq!(
        mathlist_to_expr(&parse_auto("ab")).unwrap(),
        Expr::Var("ab".into())
    );
}
#[test]
fn products_retain_domains() {
    for (s, x) in [("x/x", 0.), ("x^2/x", 0.), ("sqrt(x)*sqrt(x)", -1.)] {
        let e = tidy(&mathlist_to_expr(&parse_auto(s)).unwrap());
        assert!(
            rustmath_core::eval(&e, &[("x".into(), x)].into()).is_err(),
            "{s} {e:?}"
        );
    }
}
