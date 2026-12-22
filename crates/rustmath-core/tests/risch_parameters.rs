//! Independent power, logarithm, partial fraction and product-rule witnesses.
use rustmath_core::{
    Expr, RischOutcome::*, eval, mathlist_to_expr, parse_auto, risch_integrate_with_conditions,
    symbolic_integrate,
};
use std::collections::HashMap;

fn parse(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}

#[test]
fn primitives_with_specializations() {
    for (src, oracle, expected) in [
        ("x^n", "x^(n+1)/(n+1)", "n != -1"),
        ("x^n*ln(x)", "x^(n+1)*(ln(x)-1/(n+1))/(n+1)", "n != -1"),
        ("exp(a*x)", "exp(a*x)/a", "a != 0"),
        ("exp(a*x+b)", "exp(a*x+b)/a", "a != 0"),
        ("1/(a*x+b)", "ln(a*x+b)/a", "a != 0"),
        ("(x+a)/(x+b)^9", "-1/(7*(x+b)^7)-(a-b)/(8*(x+b)^8)", ""),
        ("1/(x^2+a^2)", "arctan(x/a)/a", "a != 0"),
        (
            "exp(a*x)*sin(b*x)",
            "exp(a*x)*(a*sin(b*x)-b*cos(b*x))/(a^2+b^2)",
            "!= 0",
        ),
        ("exp(a*x)*(a*x-1)/x^2", "exp(a*x)/x", ""),
        ("(a*x+b)^n", "(a*x+b)^(n+1)/(a*(n+1))", "n != -1"),
        ("(a*b*x+a^2*x)/(b+a)", "a*x^2/2", "!= 0"),
        ("x^2*exp(a*x)", "exp(a*x)*(a^2*x^2-2*a*x+2)/a^3", "a != 0"),
        ("a*ln(x)^2", "a*x*(ln(x)^2-2*ln(x)+2)", ""),
        ("exp(pi*x)", "exp(pi*x)/pi", ""),
        ("sin(e*x)", "-cos(e*x)/e", ""),
    ] {
        let result = risch_integrate_with_conditions(&parse(src), "x");
        let Elementary(answer) = result.outcome else {
            panic!("{src}: {result:?}")
        };
        let conditions = result.conditions.join(", ");
        assert!(conditions.contains(expected), "{src}: {conditions}");
        if src == "exp(a*x)*sin(b*x)" {
            assert!(conditions.contains("a^{2}") && conditions.contains("b^{2}"));
        }
        for (a, b, n) in [(1.2, 1.4, 0.37), (-0.67, 2.6, -2.39), (1.81, 0.37, 2.13)] {
            let at = |e: &Expr, x| {
                eval(
                    e,
                    &HashMap::from([
                        ("a".into(), a),
                        ("b".into(), b),
                        ("n".into(), n),
                        ("x".into(), x),
                    ]),
                )
                .unwrap()
            };
            let delta = |e: &Expr| at(e, 1.35) - at(e, 0.49);
            let want = delta(&parse(oracle));
            assert!(
                (delta(&answer) - want).abs() < 1e-8 * (1. + want.abs()),
                "{src}"
            );
        }
    }
}

#[test]
fn quadratic_uses_both_real_branches() {
    let result = risch_integrate_with_conditions(&parse("1/(x^2+a)"), "x");
    let Elementary(anti) = result.outcome else {
        panic!("{result:?}")
    };
    assert!(result.conditions.contains(&"a != 0".into()));
    for a in [-4.0_f64, 9.] {
        let at = |x| eval(&anti, &HashMap::from([("a".into(), a), ("x".into(), x)])).unwrap();
        let oracle = |x: f64| {
            if a > 0. {
                (x / 3.).atan() / 3.
            } else {
                ((x - 2.) / (x + 2.)).abs().ln() / 4.
            }
        };
        for x in [-3.6, 0.4, 2.8] {
            assert!((at(x + 0.2) - at(x) - oracle(x + 0.2) + oracle(x)).abs() < 1e-9);
        }
    }
}

#[test]
fn certificates_are_generic_only() {
    // At a=0 the exponential is constant, or the Gaussian multiplier
    // vanishes. At n=0,1,... repeated IBP gives a polynomial times exp(x).
    for (s, condition) in [
        ("a*exp(x^2)", "a != 0"),
        ("exp(a*x^2)", "a != 0"),
        ("exp(a*x)/x", "a != 0"),
        ("exp(a*x)/(x+b)", "a != 0"),
        ("ln(x)/(x+a)", "a != 0"),
        ("x^n*exp(x)", "n ∉ ℤ"),
        ("exp(x)*x^n", "n ∉ ℤ"),
        ("x^n*exp(a*x)", "a != 0"),
        ("exp(a*x)*sqrt(x)", "a != 0"),
    ] {
        let r = risch_integrate_with_conditions(&parse(s), "x");
        let NonElementary { proof } = r.outcome else {
            panic!("{s}: {r:?}")
        };
        if s == "x^n*exp(x)" {
            assert!(proof.contains("n ∈ {0, 1, 2, …}"));
        }
        assert!(
            proof.contains("genel (cebirsel bağımsız)") && proof.contains(condition),
            "{s}: {proof}"
        );
        assert!(r.conditions.join(", ").contains(condition));
    }
    for s in ["pi*exp(x^2)", "e*exp(x^2)", "ln(2)*exp(x^2)"] {
        assert!(
            matches!(
                risch_integrate_with_conditions(&parse(s), "x").outcome,
                NonElementary { .. }
            ),
            "{s}"
        );
    }
    for s in [
        "pi*e*exp(x^2)",
        "(pi+ln(2))*exp(x^2)",
        "exp(x^160)*a",
        "a/(b-b)",
    ] {
        assert!(
            matches!(
                risch_integrate_with_conditions(&parse(s), "x").outcome,
                Undecided { .. }
            ),
            "{s}"
        );
    }
}

#[test]
fn fallback_keeps_conditions_and_domain() {
    for s in ["exp(a*x)*sin(b*x)", "x^n*ln(x)", "exp(a*x^2)"] {
        assert!(
            symbolic_integrate(&parse(s), "x")
                .unwrap_err()
                .contains("--to risch")
        );
    }
    assert!(symbolic_integrate(&parse("exp(a*x)"), "x").is_ok());
    let r = risch_integrate_with_conditions(&parse("(a*x+b)/(a*x+b)"), "x");
    let Elementary(anti) = r.outcome else {
        panic!("{r:?}")
    };
    assert!(
        !eval(
            &anti,
            &HashMap::from([("a".into(), 2.), ("b".into(), 4.), ("x".into(), -2.)])
        )
        .is_ok_and(f64::is_finite)
    );
}
