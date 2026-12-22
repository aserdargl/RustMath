//! Independent checks: Liouville obstructions, textbook primitives and
//! random derivatives (every generating expression is itself a witness).
use rustmath_core::{
    Expr, RischOutcome::*, differentiate, eval, expr_to_latex, mathlist_to_expr, parse_auto,
    risch_integrate, symbolic_integrate,
};
use std::collections::HashMap;

fn parse(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}

#[test]
fn obstructions() {
    // Gaussian, Ei, Si, Fresnel, li, dilogarithm, nested exponentials,
    // elliptic differentials, and a variable logarithmic residue.
    let cases = [
        "exp(x^2)",
        "exp(-x^2)",
        "exp(x)/x",
        "sin(x)/x",
        "cos(x^2)",
        "1/ln(x)",
        "ln(x)/(x+1)",
        "x^x",
        "exp(x*ln(x))",
        "exp(exp(x))",
        "ln(ln(x))",
        "1/sqrt(1-x^4)",
        "sqrt(1+x^3)",
        "1/sqrt(x^3+1)",
        "sqrt(1+x^4)",
        "x*tan(x)",
    ];
    let mut misses = vec![];
    for s in cases {
        match risch_integrate(&parse(s), "x") {
            NonElementary { proof } => {
                println!("{s}: {proof}");
                assert!(!proof.is_empty());
            }
            r => misses.push((s, r)),
        }
    }
    assert!(misses.is_empty(), "{misses:?}");
}

#[test]
fn elementary() {
    let cases = [
        "(2*x^2+1)*exp(x^2)",
        "ln(x)",
        "ln(x)^3",
        "1/(x*ln(x))",
        "1/(x*ln(x)*ln(ln(x)))",
        "x*ln(x)-1",
        "exp(x)/(1+exp(x))",
        "x*exp(x)/(1+x)^2",
        "(ln(x)-1)/ln(x)^2",
        "x^x*(1+ln(x))",
        "exp(exp(x))*exp(x)",
        "1/(1+exp(x))",
        "tan(x)",
        "x/sqrt(1+x^4)",
        "1/(1+x^2)",
        "1/(x^3+x+1)",
        "(x^2+1)/(x^3-5*x+1)",
        "1/(x^4+1)",
        "(x^3+x+3)/(x^4+5*x^2+4)",
        "(x+1)/(x^4+2*x^2-7)",
        "1/(1-x^2)",
        "1/(x+1)^4",
        "1/sqrt(1-x^2)",
        "sqrt(1+x^2)",
        "exp(2*x)+exp(x)",
        "exp(x)+exp(x/2)",
        "exp(x/3)+exp(x/2)",
        "exp(exp(exp(x)))*exp(exp(x))*exp(x)",
        "ln(exp(x)+1)/(1+exp(-x))",
        "1/(x*sqrt(x^2+2*x+5))",
        "1/((x+2)*sqrt(1-x^2))",
        "sin(x)",
        "x*cos(x)",
        "tan(x)^2",
        "exp(ln(x))",
        "exp(x+ln(x))",
        "ln(x^2)+ln(x)",
        "sinh(x)",
        "tanh(x)",
    ];
    let mut misses = vec![];
    for s in cases {
        let f = parse(s);
        match risch_integrate(&f, "x") {
            Elementary(a) => println!("{s}: {}", expr_to_latex(&a)),
            r => misses.push((s, r)),
        }
    }
    assert!(misses.is_empty(), "{misses:?}");
}

#[test]
fn refusal_is_not_a_proof() {
    // Former refusals. The sine differential is of the second kind on
    // an elliptic curve. The other obstructions reduce to the Gaussian
    // RDE (translate x by 1 in the third example, then put x=u²).
    for s in [
        "sqrt(sin(x))",
        "sqrt(x)*exp(x)",
        "exp(x)*sqrt(x+1)",
        "pi*exp(x^2)",
        "a*exp(x^2)",
    ] {
        assert!(
            matches!(risch_integrate(&parse(s), "x"), NonElementary { .. }),
            "{s}"
        );
    }
    for (s, witness) in [
        ("ln(x)+ln(2*x)", "x*(ln(x)+ln(2*x)-2)"),
        ("exp(x)+exp(x+1)", "(1+e)*exp(x)"),
    ] {
        let Elementary(a) = risch_integrate(&parse(s), "x") else {
            panic!("{s}")
        };
        let at = |e: &Expr, x| eval(e, &HashMap::from([("x".to_owned(), x)])).unwrap();
        let delta = |e: &Expr| at(e, 1.8) - at(e, 0.45);
        assert!((delta(&a) - delta(&parse(witness))).abs() < 1e-9, "{s}");
    }
    for s in [
        "sqrt(-x^4-1)",
        "ln(-x^2)/(x+1)",
        "exp(x^150)",
        "1/((x-1)*sqrt(x^3+x+5))",
        "1/sqrt((x+1)^2*(x^2+x+1))",
    ] {
        assert!(
            matches!(risch_integrate(&parse(s), "x"), Undecided { .. }),
            "{s}"
        );
    }
    for s in ["1/(x^3+x+1)", "(x+3)/(x^5-4*x+7)", "1/(x^2+1)^3"] {
        assert!(
            !matches!(risch_integrate(&parse(s), "x"), NonElementary { .. }),
            "{s}"
        );
    }
}

#[test]
fn preserves_domain_and_big_integers() {
    for (formula, x) in [("x/x", 0.0), ("exp(ln(x))", -0.5), ("(x^2-1)/(x-1)", 1.0)] {
        let Elementary(a) = risch_integrate(&parse(formula), "x") else {
            panic!("{formula}")
        };
        assert!(!eval(&a, &HashMap::from([("x".to_string(), x)])).is_ok_and(f64::is_finite));
    }
    let big = "340282366920938463463374607431768211461";
    let f = Expr::Mul(Box::new(Expr::ExactInt(big.into())), Box::new(parse("x")));
    let Elementary(a) = risch_integrate(&f, "x") else {
        panic!("large coefficient")
    };
    assert!(expr_to_latex(&a).contains(big));
    let f = Expr::Mul(
        Box::new(Expr::ExactInt(big.into())),
        Box::new(parse("exp(x^2)")),
    );
    assert!(matches!(risch_integrate(&f, "x"), NonElementary { .. }));
}

#[test]
fn special_functions_and_fallback() {
    for (s, name) in [
        ("exp(-x^2)", "erf"),
        ("exp(x^2)", "erfi"),
        ("sin(x)/x", "Si"),
        ("exp(x)/x", "Ei"),
        ("1/ln(x)", "li"),
    ] {
        let a = symbolic_integrate(&parse(s), "x").unwrap();
        assert!(format!("{a:?}").contains(name), "{s}: {a:?}");
    }
    let err = symbolic_integrate(&parse("x^x"), "x").unwrap_err();
    assert!(
        err.contains("Liouville") && err.contains("Temel kapalı form yok"),
        "{err}"
    );
    assert!(symbolic_integrate(&parse("(ln(x)-1)/ln(x)^2"), "x").is_ok());
}

#[test]
fn chebyshev_and_curve() {
    for s in [
        "(1+x^4)^(1/3)",
        "x^(1/2)*(1+x^3)^(1/3)",
        "1/sqrt(x^5+x+1)",
        "x/sqrt(x^5+x+1)",
        "1/(x^2*sqrt(x^3+1))",
        "1/((1+x^3)*sqrt(1+x^3))",
    ] {
        let r = risch_integrate(&parse(s), "x");
        assert!(matches!(r, NonElementary { .. }), "{s}: {r:?}");
    }
    for s in [
        "x^2*(1+x^3)^(1/3)",
        "x^(1/2)*(1+x)",
        "(3*x^2+1)/sqrt(x^3+x+1)",
        "sqrt(x^3+1)+(3*x^3)/(2*sqrt(x^3+1))",
        "(3*x^2)/(1+x^3)^(3/2)",
        "(x^3-2)/(2*x^2*sqrt(x^3+1))",
    ] {
        let r = risch_integrate(&parse(s), "x");
        assert!(matches!(r, Elementary(_)), "{s}: {r:?}");
    }
}

#[test]
fn random_elementary_derivatives() {
    // Deterministic xorshift. Coefficients, powers, rational tails and
    // generators vary independently. Never infer a reference by integration.
    let mut seed = 0x5a31_8912_b14c_5de7_u64;
    let mut pick = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let (mut ok, mut unknown) = (0, 0);
    let mut reasons = std::collections::BTreeMap::new();
    let mut generated = std::collections::BTreeSet::new();
    while generated.len() < 320 {
        let (a, b, c, k) = (pick(5) + 1, pick(5) + 1, pick(7) + 1, pick(3) + 1);
        let u = format!("({a}*x+{b})");
        let f = match pick(18) {
            0 => format!("{u}^ {k}/(x+{c})"),
            1 => format!("{u}*ln(x+{c})^{k}"),
            2 => format!("ln({u})/(x+{c})^{k}"),
            3 => format!("exp({a}*x^2+{b}*x)/(x+{c})"),
            4 => format!("exp({a}*x)*({b}*x+{c})^{k}"),
            5 => format!("ln(ln({u})+{c})"),
            6 => format!("{u}/({c}+exp(x))^{k}"),
            7 => format!("exp(x*ln({u}))*x^{k}"),
            8 => format!("exp(exp(x))*({u}+{c}*exp(x))"),
            9 => format!("{u}*ln(x)^{k}*exp({c}*x)"),
            10 => format!("ln({u}+{c}*exp(x))"),
            11 => format!("exp(1/{u})*(x+{c})^{k}"),
            12 => format!("exp(exp(x)-{a}*x)/(exp(x)+{c})"),
            13 => format!("ln({u})^2*ln(ln(x+{c})+1)"),
            14 => format!("{u}*exp(ln(x)^2)/x^{k}"),
            15 => format!("exp({a}*x)*sin({b}*x)+{c}*cos(x)"),
            16 => format!("ln(ln(x+{a})+{c}*exp(x))"),
            _ => format!("({u}+{c}*ln(x))^ {k}/(1+ln(x))"),
        };
        if !generated.insert(f.clone()) {
            continue;
        }
        let original = parse(&f);
        let d = differentiate(&original, "x").unwrap();
        match risch_integrate(&d, "x") {
            NonElementary { proof } => {
                panic!("false proof for D({f}) = {}: {proof}", expr_to_latex(&d))
            }
            Undecided { reason } => {
                unknown += 1;
                *reasons.entry(reason).or_insert(0) += 1;
            }
            Elementary(anti) => {
                ok += 1;
                // Antiderivatives must differ by a constant on the common interval.
                let at =
                    |a: &Expr, x: f64| eval(a, &HashMap::from([("x".to_string(), x)])).unwrap();
                let delta = |a: &Expr| at(a, 0.86) - at(a, 0.57);
                let expected = delta(&original);
                assert!(
                    (delta(&anti) - expected).abs() < 1e-7 * (1.0 + expected.abs()),
                    "{f}: {}",
                    expr_to_latex(&anti)
                );
            }
        }
    }
    println!("320 traps: {ok} Elementary, {unknown} Undecided, 0 NonElementary. {reasons:?}");
    assert!(ok >= 300);
}

#[test]
fn cancellation_and_parametric_reduction() {
    // Direct product-rule witnesses. In the first two examples the
    // exceptional exponent at zero/infinity lies outside the naive bound.
    for (s, witness) in [
        ("exp(exp(x)+2*x)/exp(x)", "exp(exp(x))"),
        ("-exp(2*x)*exp(exp(-x)-3*x)", "exp(exp(-x))"),
        ("exp(1/ln(x))*(2*ln(x)-1)/x", "ln(x)^2*exp(1/ln(x))"),
        ("ln(x)^4/x", "ln(x)^5/5"),
        ("ln(ln(x))^2/(x*ln(x))", "ln(ln(x))^3/3"),
        ("(1-1/x)*exp(1/x)", "x*exp(1/x)"),
        ("1/(x*(1+ln(x)^2))", "arctan(ln(x))"),
        ("x/sqrt(1+x^4)", "asinh(x^2)/2"),
    ] {
        let f = parse(s);
        let r = risch_integrate(&f, "x");
        let Elementary(anti) = r else {
            panic!("{s}: {r:?}")
        };
        let at = |e: &Expr, x: f64| eval(e, &HashMap::from([("x".to_string(), x)])).unwrap();
        let delta = |e: &Expr| at(e, 1.82) - at(e, 1.54);
        let expected = delta(&parse(witness));
        assert!(
            (delta(&anti) - expected).abs() < 1e-8 * (1. + expected.abs()),
            "{s}"
        );
    }
    // First power sum vanishes; the second detects nonconstant residues.
    let NonElementary { proof } = risch_integrate(&parse("1/(1+ln(x)^2)"), "x") else {
        panic!("missing RT obstruction")
    };
    assert!(proof.contains("2. kuvvet"));
}
