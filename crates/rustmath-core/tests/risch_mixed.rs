//! Textbook primitives, independently integrated endpoint checks and
//! explicit Liouville obstructions. No primitive is compared as a string.
use rustmath_core::{
    Expr, RischOutcome::*, eval, mathlist_to_expr, parse_auto, risch_integrate, symbolic_integrate,
};
use std::collections::HashMap;

fn parse(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn at(e: &Expr, x: f64) -> f64 {
    eval(e, &HashMap::from([("x".into(), x)])).unwrap_or(f64::NAN)
}
fn elementary(s: &str) -> Expr {
    let r = risch_integrate(&parse(s), "x");
    let Elementary(a) = r else {
        panic!("{s}: {r:?}")
    };
    a
}

#[test]
fn substitutions_and_character_primitives() {
    for (s, reference) in [
        ("exp(5*sqrt(x/7))/sqrt(x)", "2*sqrt(7)*exp(5*sqrt(x/7))/5"),
        ("exp(6*x)/sqrt(exp(6*x)^2+3)", "asinh(exp(6*x)/sqrt(3))/6"),
        ("exp(sqrt(x))", "2*(sqrt(x)-1)*exp(sqrt(x))"),
        ("exp(cbrt(x))", "3*(cbrt(x)^2-2*cbrt(x)+2)*exp(cbrt(x))"),
        ("sin(sqrt(x))", "2*(sin(sqrt(x))-sqrt(x)*cos(sqrt(x)))"),
        ("ln(1+sqrt(x))", "(x-1)*ln(1+sqrt(x))-x/2+sqrt(x)"),
        ("exp(sqrt(3*x+1))", "2*(sqrt(3*x+1)-1)*exp(sqrt(3*x+1))/3"),
        (
            "exp(sqrt((x+1)/(x+2)))/((x+2)^2*sqrt((x+1)/(x+2)))",
            "2*exp(sqrt((x+1)/(x+2)))",
        ),
        ("ln(x)/sqrt(x)", "2*sqrt(x)*(ln(x)-2)"),
        ("1/sqrt(exp(x)-1)", "2*arctan(sqrt(exp(x)-1))"),
        ("exp(x)/sqrt(1+exp(2*x))", "asinh(exp(x))"),
        ("cos(x)/sqrt(1+sin(x)^2)", "asinh(sin(x))"),
        ("sqrt(sin(x))*cos(x)", "2*sin(x)*sqrt(sin(x))/3"),
        ("cos(x)*cbrt(sin(x))", "3*sin(x)*cbrt(sin(x))/4"),
        ("(1+exp(x))/(2*sqrt(x+exp(x)))", "sqrt(x+exp(x))"),
        ("(1+1/x)/(2*sqrt(2+x+ln(x)))", "sqrt(2+x+ln(x))"),
        ("arcsin(x)", "x*arcsin(x)+sqrt(1-x^2)"),
        ("x*arctan(x)", "((1+x^2)*arctan(x)-x)/2"),
        ("asinh(x)", "x*asinh(x)-sqrt(1+x^2)"),
    ] {
        let delta = |e: &Expr| at(e, 0.84) - at(e, 0.43);
        let want = delta(&parse(reference));
        let got = delta(&elementary(s));
        assert!(
            (got - want).abs() < 2e-8 * (1. + want.abs()),
            "{s}: {got} != {want}"
        );
    }
    assert!(symbolic_integrate(&parse("sqrt(1+exp(x))"), "x").is_ok());
}

#[test]
fn real_branches_and_conic_charts() {
    // Composite Simpson quadrature on smooth subintervals.
    for (s, a, b) in [
        ("sqrt(tan(x))", 0.2, 1.1),
        ("sqrt(cot(x))", 0.32, 0.92),
        ("sqrt(1-cos(x))", -2.8, -0.24),
        ("sqrt(1-cos(x))", 0.22, 5.6),
        ("sqrt(1+sin(x))", 0.7, 4.4),
        ("sqrt(1+sin(x))", 4.9, 6.2),
        ("1/sqrt(1+sin(x))", 5.1, 6.3),
        ("sqrt(1+exp(x))", -1.3, 0.76),
        ("sqrt(5+exp(-12*x))", 3.1, 4.3),
        ("sqrt(1+exp(x)+exp(2*x))", -0.7, 0.65),
        ("sqrt((exp(x)+1)/(exp(x)-1))", 0.6, 1.12),
        ("sqrt((ln(x)+1)/(ln(x)+2))/x", 1.2, 1.82),
        ("sqrt(1+exp(exp(x)))*exp(x)", -0.55, 0.62),
        ("sqrt(1+ln(2*x))/x", 0.75, 2.32),
        ("exp(x)*sqrt(1+exp(2*x))", -0.5, 1.4),
    ] {
        let f = parse(s);
        let anti = elementary(s);
        let h = (b - a) / 512.;
        let sum: f64 = (1..512)
            .map(|i| at(&f, a + h * i as f64) * (if i % 2 == 0 { 2. } else { 4. }))
            .sum();
        let want = (at(&f, a) + at(&f, b) + sum) * h / 3.;
        assert!(
            (at(&anti, b) - at(&anti, a) - want).abs() < 2e-8 * (1. + want.abs()),
            "{s}"
        );
    }
    for (s, x) in [
        ("ln(x)/sqrt(x)", -1.),
        ("sqrt(sin(x))*cos(x)", -0.2),
        ("1/sqrt(exp(x)-1)", 0.),
    ] {
        assert!(!at(&elementary(s), x).is_finite(), "{s}");
    }
}

#[test]
fn mixed_certificates() {
    // Gaussian RDE, inverse trig/logarithmic residue, and elliptic
    // differentials of first/second kind, including poles at infinity.
    for s in [
        "sqrt(x)*exp(x)",
        "exp(x)/sqrt(x)",
        "sqrt(ln(x))",
        "1/sqrt(ln(x))",
        "sqrt(x^2+1)*ln(x)",
        "sqrt((2*x+1)/(x+1))*exp(x)",
        "arcsin(x)/x",
        "sqrt(sin(x))",
        "1/sqrt(sin(x))",
        "sqrt(cos(x))",
        "sqrt(1+sin(x)^2)",
        "1/sqrt(1+sin(x)^2)",
        "cbrt(sin(x))",
        "(sin(x))^(1/3)+(sin(x))^(2/3)",
        "exp(x)*sqrt(2+exp(x)^3)",
    ] {
        let r = risch_integrate(&parse(s), "x");
        let NonElementary { proof } = r else {
            panic!("{s}: {r:?}")
        };
        assert!(proof.contains("Liouville"), "{s}: {proof}");
        if proof.contains("ζ") {
            assert!(proof.contains("sonsuz") && proof.contains("=0"));
        }
    }
    let NonElementary { proof } = risch_integrate(&parse("x*sqrt(sin(x))/(2+sin(x))"), "x") else {
        panic!("missing nonconstant residue")
    };
    assert!(proof.contains("sabit değil"));
}

#[test]
fn no_claim_with_unresolved_divisors() {
    for s in [
        "sqrt(sin(x))/(2+sin(x))",
        "sqrt(1+sin(x)^2)/(2+sin(x))",
        "x/sqrt(sin(x))",
        "sqrt(x+exp(x))",
        "sqrt(sin(x))+sqrt(cos(x))",
        "sqrt(-1-exp(x))",
        "sqrt(1+exp(x)+exp(3*x))",
        // Nonzero residues at zero and infinity, respectively. In each
        // case the residue at the other special place vanishes.
        "sqrt(1+exp(x)+exp(4*x))",
        "sqrt(1+exp(3*x)+exp(4*x))*exp(-2*x)",
    ] {
        let r = risch_integrate(&parse(s), "x");
        assert!(matches!(r, Undecided { .. }), "{s}: {r:?}");
    }
}
