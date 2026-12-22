//! Real logarithm identities (product, quotient and power laws).
use rustmath_core::{
    Assumption::*, AssumptionContext, Expr, combine_logs, eval, expand_logs, mathlist_to_expr,
    parse_auto, simplify_with_assumptions,
};

fn e(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

#[test]
fn cancel_only_proved_products_and_keep_the_base_restriction() {
    let mut ctx = AssumptionContext::new();
    for k in ["x", "y", "z", "b"] {
        ctx.assume(k, Positive);
    }
    for (input, expected) in [
        ("ln(x)-ln(x)", "0"),
        ("ln(x)+ln(y)-ln(x)", "ln(y)"),
        ("ln(x*y)-ln(z*x)", "ln(y/z)"),
        ("ln((x*y)/x)", "ln(y)"),
        ("ln(2*x)+ln(y/2)", "ln(x*y)"),
        ("ln(x)+ln(x)", "ln(x^2)"),
        ("2*ln(x)-ln(x)", "ln(x)"),
        ("(5/3)*ln(x)-(2/3)*ln(x)", "ln(x)"),
        ("log2(x)-log2(x)+z", "z"),
        ("log(x,3)-log(x,3)", "0"),
        ("log(x,b)-log(x,b)", "log(1,b)"),
    ] {
        assert_eq!(combine_logs(&e(input), &ctx), e(expected), "{input}");
    }
    let out = combine_logs(&e("log(x,b)-log(x,b)"), &ctx);
    assert!(eval(&out, &[("b".into(), 1.)].into()).is_err());
    for input in ["ln(u)-ln(u)", "ln(u*x)-ln(u)", "ln(u/u)", "ln(x-y)-ln(x-y)"] {
        assert_eq!(combine_logs(&e(input), &ctx), e(input));
    }
}

#[test]
fn signs_are_proofs_not_samples() {
    let mut ctx = AssumptionContext::new();
    ctx.assume("x", NonZero).assume("y", Positive);
    for s in [
        "ln(x)-ln(x)",
        "ln(x)+ln(y)",
        "ln(x^2)",
        "ln(x*y)",
        "ln(y-1)+ln(y)",
        "ln(x^2)+ln(y)",
    ] {
        let input = e(s);
        assert_eq!(combine_logs(&input, &ctx), input);
        assert_eq!(expand_logs(&input, &ctx), input);
    }
    assert_eq!(
        simplify_with_assumptions(&e("ln(x)-ln(x)"), &ctx),
        e("ln(x)-ln(x)")
    );
    ctx.assume("x", Real);
    assert_eq!(
        expand_logs(&e("ln(x^2)"), &ctx),
        Expr::Mul(
            Box::new(Expr::Num(2.)),
            Box::new(Expr::Call(
                "ln".into(),
                Box::new(Expr::Abs(Box::new(e("x"))))
            ))
        )
    );
    ctx.assume("x", NonNegative);
    assert_eq!(
        simplify_with_assumptions(&e("ln(x)+ln(y)"), &ctx),
        e("ln(x*y)")
    );
    assert_eq!(simplify_with_assumptions(&e("2*ln(x)"), &ctx), e("2*ln(x)"));
}

#[test]
fn equal_bases_and_real_coefficients() {
    let mut ctx = AssumptionContext::new();
    for v in ["x", "y", "b"] {
        ctx.assume(v, Positive);
    }
    ctx.assume("r", Real);
    assert_eq!(combine_logs(&e("2*ln(x)/3"), &ctx), e("ln(x^(2/3))"));
    for (a, b) in [
        ("ln(x)-ln(y)", "ln(x/y)"),
        ("r*ln(x)", "ln(x^r)"),
        ("(2/3)*ln(x)", "ln(x^(2/3))"),
        (r"\log_2(x)+\log_2(y)", r"\log_2(x*y)"),
        ("log_b(x)+log_b(y)", "log(x*y,b)"),
        ("log_3(x)+log_3(y)", "log(x*y,3)"),
        ("log10(x)+log(y)", "log(x*y)"),
        ("log2(x)+log2(y)", "log2(x*y)"),
        (r"\log_{b}(x)-\log_{b}(y)", r"\log_{b}(x/y)"),
        ("log(x)+log(y)", "log(x*y)"),
    ] {
        assert_eq!(combine_logs(&e(a), &ctx), e(b), "{a}");
        assert_eq!(expand_logs(&e(b), &ctx), e(a), "{b}");
    }
    for s in [
        "log(x)+ln(y)",
        "z*ln(x)",
        r"\log_2(x)+\log_3(y)",
        "ln(x)+ln(z)",
    ] {
        assert_eq!(combine_logs(&e(s), &ctx), e(s));
    }
}

#[test]
fn mixed_sums_retain_terms_and_signs() {
    let mut ctx = AssumptionContext::new();
    ctx.assume("x", Positive).assume("y", Positive);
    let input = e("u-ln(x)+2*ln(y)-ln(z)+log(x)-v+log(y)");
    let out = combine_logs(&input, &ctx);
    assert_eq!(out, e("u+ln(y^2/x)-ln(z)+log(x*y)-v"));
    let vars = [("u", 1.), ("x", 3.), ("y", 5.), ("z", 2.), ("v", 0.4)]
        .map(|(k, v)| (k.to_string(), v))
        .into();
    let reference = 0.6 + (25.0_f64 / 6.).ln() + 15.0_f64.log10();
    assert!((eval(&out, &vars).unwrap() - reference).abs() < 1e-13);
    assert!((eval(&expand_logs(&out, &ctx), &vars).unwrap() - reference).abs() < 1e-13);
}
