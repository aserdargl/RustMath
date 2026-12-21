//! Coarse ceilings that catch accidental exponential behaviour. They are roughly a hundred
//! times the time measured in an unoptimised build, so a busy machine does not fail them.

use std::collections::HashMap;
use std::time::{Duration, Instant};

use rustmath_core::{Expr, differentiate, eval, evaluate_decimal, mathlist_to_expr, parse_auto, simplify, symbolic_integrate, to_latex};

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap()
}

fn within(limit: u64, what: &str, f: impl FnOnce()) {
    let start = Instant::now();
    f();
    let took = start.elapsed();
    println!("{what}: {took:?}");
    assert!(took < Duration::from_secs(limit), "{what} took {took:?}");
}

#[test]
fn long_inputs_scale() {
    let long = (1..=2000).map(|k| format!(r"\frac{{x^{{{k}}}}}{{{k}}}")).collect::<Vec<_>>().join("+");
    within(20, "parse and print 2000 terms", || {
        let list = parse_auto(&long);
        assert!(to_latex(&list).len() > 20_000);
    });
    // the parser refuses more than 400 nested levels
    assert!(mathlist_to_expr(&parse_auto(&long)).is_err());
    let long = long.split('+').take(300).collect::<Vec<_>>().join("+");
    within(20, "evaluate 300 terms", || {
        let v = eval(&expr(&long), &HashMap::from([("x".to_string(), 0.5)])).unwrap();
        assert!((v - 2f64.ln()).abs() < 1e-12);
    });
}

#[test]
fn nested_calculus() {
    within(30, "sixth derivative of a composition", || {
        let mut e = expr(r"\sin(x^2) e^{\cos x}");
        for _ in 0..6 {
            e = simplify(&differentiate(&e, "x").unwrap());
        }
        assert!(eval(&e, &HashMap::from([("x".to_string(), 0.4)])).unwrap().is_finite());
    });
    within(60, "ten textbook integrals", || {
        for src in [r"x^3 e^x", r"\sin^4 x", r"\frac{1}{x^4+1}", r"x \arctan x", r"\ln^2 x", r"\frac{x}{\sqrt{1-x^2}}", r"e^x \cos x", r"\frac{1}{1+\sin x}", r"\sec^3 x", r"\frac{x^2}{(x^2+1)^2}"] {
            symbolic_integrate(&expr(src), "x").unwrap_or_else(|e| panic!("{src}: {e}"));
        }
    });
}

#[test]
fn high_precision() {
    within(30, "1000 digits of pi", || {
        let v = evaluate_decimal(r"\pi", &HashMap::new(), 1000).unwrap();
        assert!(v.starts_with("3.14159265358979") && v.len() == 1002);
    });
}
