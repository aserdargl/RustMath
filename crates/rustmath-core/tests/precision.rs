use rustmath_core::{BigFloat, evaluate_decimal};
use std::collections::HashMap;
fn dec(s: &str, n: u32) -> String {
    evaluate_decimal(s, &HashMap::new(), n).unwrap()
}
#[test]
fn literals_and_rounding() {
    let a = "1.0000000000000000000000000000000000000000000000000000000000000000000001";
    assert_eq!(dec(&format!("({a}-1)*1e70"), 5), "1.00000");
    assert_eq!(dec("-1.005", 2), "-1.01");
    assert_eq!(dec("2/3", 50), format!("0.{}7", "6".repeat(49)));
    let vars = HashMap::from([("x".into(), a.into())]);
    assert_eq!(
        evaluate_decimal("x-1", &vars, 70).unwrap(),
        format!("0.{}1", "0".repeat(69))
    );
    assert_eq!(dec(r"\frac{1}{7}", 8), "0.14285714");
}
#[test]
fn large_precision() {
    assert_eq!(
        dec("sqrt(2)", 50),
        "1.41421356237309504880168872420969807856967187537695"
    );
    assert_eq!(dec("ln(exp(1))", 500), format!("1.{}", "0".repeat(500)));
    assert_eq!(dec("sin(pi/6)", 100), format!("0.5{}", "0".repeat(99)));
    assert_eq!(dec("sqrt(1e500)", 0), format!("1{}", "0".repeat(250)));
    assert!(BigFloat::pi(500).to_f64().is_finite());
}
#[test]
fn reject_invalid() {
    for s in ["1/0", "sqrt(-1)", "ln(0)", "x+1", "exp(99999)", "1e99999"] {
        assert!(evaluate_decimal(s, &HashMap::new(), 30).is_err(), "{s}");
    }
}

#[test]
fn guard_digits_follow_magnitude() {
    assert_eq!(
        dec("1e50*pi", 20),
        "314159265358979323846264338327950288419716939937510.58209749445923078164"
    );
    assert_eq!(
        dec(
            "1e50*pi-314159265358979323846264338327950288419716939937510",
            20
        ),
        "0.58209749445923078164"
    );
}

#[test]
fn ties_and_neighbors() {
    use rustmath_core::{Rounding::HalfEven, evaluate_decimal_with_rounding};
    let even = |s| evaluate_decimal_with_rounding(s, &Default::default(), 2, HalfEven).unwrap();
    for (s, expected) in [
        ("1.005", "1.00"),
        ("-1.005", "-1.00"),
        ("1.015", "1.02"),
        ("201/200", "1.00"),
        ("1.005+1e-200", "1.01"),
        ("1.005-1e-200", "1.00"),
        ("9.995", "10.00"),
    ] {
        assert_eq!(even(s), expected, "{s}");
    }
    assert_eq!(dec("sin(pi/6)", 0), "1");
    assert_eq!(
        evaluate_decimal_with_rounding("sin(pi/6)", &Default::default(), 0, HalfEven).unwrap(),
        "0"
    );
}
#[test]
fn root_midpoints() {
    for (s, expected) in [
        ("sqrt(2.25-1e-200)", "1"),
        ("sqrt(2.25+1e-200)", "2"),
        ("-sqrt(2.25-1e-200)", "-1"),
        ("sqrt(2.25)", "2"),
    ] {
        assert_eq!(dec(s, 0), expected, "{s}");
    }
}
#[test]
fn adaptive_midpoint() {
    assert_eq!(dec("0.5+sin(1e-90)", 0), "1");
    assert_eq!(dec("0.5-sin(1e-90)", 0), "0");
}

#[test]
fn nested_midpoints_and_domains() {
    use rustmath_core::{Rounding, evaluate_decimal_with_rounding};
    let vars = HashMap::new();
    for (s, even, away) in [
        ("sin(pi/6)+1", "2", "2"),
        ("cos(pi/3)+1", "2", "2"),
        ("0.5+sin(0)", "0", "1"),
        ("sqrt(2)^2/4", "0", "1"),
        ("sin(pi/2)/2", "0", "1"),
        ("-sin(pi/6)", "0", "-1"),
        ("-sqrt(2)^2/4", "0", "-1"),
        ("sqrt(2)^(-2)", "0", "1"),
        ("sqrt(2)^4/8", "0", "1"),
        ("sin(pi/6)+1e-200", "1", "1"),
        ("sin(pi/6)-1e-200", "0", "0"),
        ("sqrt(2)^2/4-1e-200", "0", "0"),
    ] {
        for (mode, want) in [(Rounding::HalfEven, even), (Rounding::HalfAway, away)] {
            assert_eq!(
                evaluate_decimal_with_rounding(s, &vars, 0, mode).as_deref(),
                Ok(want),
                "{s} with {mode:?}"
            );
        }
    }
    for s in ["sqrt(-2)^2/4", "sqrt(0)^(-2)", "1/sin(0)"] {
        assert!(evaluate_decimal(s, &vars, 0).is_err(), "{s}");
    }
    // Constants are reserved names; a binding that tries to shadow one is refused.
    let shadow = HashMap::from([("pi".into(), "0".into())]);
    assert!(evaluate_decimal("sin(pi/6)+1", &shadow, 2).is_err());
}

#[test]
fn nested_power_limits_and_real_roots() {
    for source in [
        "(9^9999)^9999",
        "(9^99999)^99999",
        "(9^9999)^(-9999)",
        "(1/9^9999)^9999",
        "sqrt(9^9999)^9998",
        "(exp(10))^9999",
        "(-8)^(1/2)",
    ] {
        assert!(evaluate_decimal(source, &HashMap::new(), 5).is_err(), "{source}");
    }
    assert_eq!(dec("(9^3)^2", 1), "531441.0");
    assert_eq!(dec("(-8)^(1/3)", 5), "-2.00000");
    assert_eq!(dec("(-8)^(-2/3)", 5), "0.25000");
}

#[test]
fn checked_integer_division() {
    use rustmath_core::BigInt;
    let n = BigInt::from_i64(-7);
    assert_eq!(n.checked_div(&BigInt::zero()), None);
    assert_eq!(n.checked_div(&BigInt::from_i64(3)), Some(BigInt::from_i64(-2)));
}
