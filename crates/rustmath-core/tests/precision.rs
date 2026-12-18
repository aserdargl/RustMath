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
