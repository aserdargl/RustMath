use rustmath_core::{Rounding::*, evaluate_decimal_certified as cert};
#[test]
fn enclosure() {
    for (f, y) in [
        ("exp(1)", "2.71828182845904523536"),
        ("ln(2)", "0.69314718055994530942"),
        ("ln(0.1)", "-2.30258509299404568402"),
        ("sin(1)", "0.84147098480789650665"),
        ("cos(1)", "0.54030230586813971740"),
        ("tan(1)", "1.55740772465490223051"),
        ("sin(-2)", "-0.90929742682568169540"),
        ("pi", "3.14159265358979323846"),
        ("(-2)^(1/3)", "-1.25992104989487316477"),
        ("2^(1/3)", "1.25992104989487316477"),
        ("sqrt(2)+1", "2.41421356237309504880"),
        ("log(100)", "2.00000000000000000000"),
        ("1/(-exp(1))", "-0.36787944117144232160"),
    ] {
        assert_eq!(
            cert(f, &Default::default(), 20, HalfEven).unwrap(),
            y,
            "{f}"
        );
    }
}
#[test]
fn boundary() {
    let run = |f| cert(f, &Default::default(), 2, HalfEven);
    assert_eq!(run("1.005").unwrap(), "1.00");
    assert_eq!(run("1.005+sin(1)/10^70").unwrap(), "1.01");
    assert_eq!(run("1.005-sin(1)/10^70").unwrap(), "1.00");
    assert!(run("1.005+sin(1)-sin(1)").is_err());
    for bad in ["1/0", "ln(-1)", "tan(pi/2)", "sqrt(-exp(1))"] {
        assert!(run(bad).is_err(), "{bad}")
    }
}
