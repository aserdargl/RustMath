//! Random witnesses. Generate F first, differentiate it, and test the
//! decision on F'. The independent endpoint oracle is the original F.
use rustmath_core::{
    Expr, RischOutcome::*, differentiate, eval, expr_to_latex, mathlist_to_expr, parse_auto,
    risch_integrate,
};
use std::collections::{BTreeSet, HashMap};

fn check(s: &str) -> bool {
    let f = mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"));
    let d = differentiate(&f, "x").unwrap();
    let a = match risch_integrate(&d, "x") {
        NonElementary { proof } => {
            panic!("False proof for D({s}) = {}: {proof}", expr_to_latex(&d))
        }
        Undecided { .. } => return false,
        Elementary(a) => a,
    };
    for (a0, b0, n0) in [(0.81, 1.28, 0.43), (1.34, -0.64, 1.37)] {
        let mut env = HashMap::from([("a".into(), a0), ("b".into(), b0), ("n".into(), n0)]);
        let mut at = |v: &Expr, x| {
            env.insert("x".into(), x);
            eval(v, &env).unwrap_or_else(|e| panic!("{s}: {e}"))
        };
        let expected = at(&f, 0.29) - at(&f, 0.18);
        let actual = at(&a, 0.29) - at(&a, 0.18);
        assert!(
            (actual - expected).abs() < 2e-7 * (1. + expected.abs()),
            "{s}: {} -> {actual}, expected {expected}",
            expr_to_latex(&a)
        );
    }
    true
}

#[test]
fn generated_mixed_and_parametric_derivatives() {
    let mut state = 0x3a57_f829_0124_efc7u64;
    let mut draw = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        1 + state % n
    };
    let mut total = 0;
    for (family, name) in [
        "affine root/exp",
        "log root",
        "exp root",
        "sin root/exp",
        "quartic phase",
        "Euler/log",
        "power/root/exp",
        "trig/root",
        "power/log",
        "rational/exp",
    ]
    .into_iter()
    .enumerate()
    {
        let mut cases = BTreeSet::new();
        while cases.len() < 40 {
            let (i, k, c, m) = (draw(5), draw(4), draw(7) + 1, draw(3));
            let s = match family {
                0 => format!("sqrt({i}*x+{c})*exp({k}*a*x)"),
                1 => format!("sqrt(ln({i}*x+{c}))*(a*x+{k})^{m}"),
                2 => format!("sqrt({c}+exp(a*x))*({i}*x+{k})^{m}"),
                3 => format!("sqrt(sin({i}*x))*exp({k}*a*x)*(x+{c})"),
                4 => format!("sqrt({c}+sin({i}*x)^2)*(a*x+{k})^{m}"),
                5 => format!("sqrt(x^2+{c})*ln({i}*a*x+{k})"),
                6 => format!("x^n*exp({k}*a*x)*sqrt({i}*x+{c})"),
                7 => format!("sin({i}*a*x)*sqrt(x+{c})*(x+{k})"),
                8 => format!("x^({i}*n)*ln(x)^{m}*(a*x+{c})"),
                _ => format!("exp(a*x^2+{i}*b*x)/(x+{c})^{m}"),
            };
            cases.insert(s);
        }
        let ok = cases.iter().filter(|s| check(s)).count();
        println!(
            "{name}: {ok} Elementary, {} Undecided, 0 NonElementary",
            cases.len() - ok
        );
        total += ok;
    }
    assert!(total >= 300, "only {total} verified answers");
}
