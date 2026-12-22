//! WP7: exact rational / big-integer evaluation and arbitrary-precision decimals.
//! Reference digits come from independent sources (published constants, Python `decimal`).

use std::collections::HashMap;

use rustmath_core::{
    BigInt, Complex, eval_complex, eval_exact_big_rational, evaluate_decimal,
    evaluate_decimal_certified, format_factorization_latex, format_real_precise, is_prime_big,
    mathlist_to_expr, next_prime_big, parse_auto,
};

fn dec(src: &str, digits: u32) -> Result<String, String> {
    evaluate_decimal(src, &HashMap::new(), digits)
}

fn exact(src: &str) -> String {
    let expr = mathlist_to_expr(&parse_auto(src)).unwrap();
    eval_exact_big_rational(&expr, &HashMap::new())
        .unwrap_or_else(|| panic!("{src}: no exact value"))
        .to_string()
}

#[test]
fn forty_digit_functions_match_references() {
    let cases = [
        (r"\gamma", "0.5772156649015328606065120900824024310422"),
        (r"\Gamma(1/3)", "2.6789385347077476336556929409746776441287"),
        (r"\operatorname{erf}(1)", "0.8427007929497148693412206350826092592961"),
        (r"\arctan(1)", "0.7853981633974483096156608458198757210493"),
        (r"\arcsin(1/2)", "0.5235987755982988730771072305465838140329"),
        (r"\arccos(-1)", "3.1415926535897932384626433832795028841972"),
        (r"\Gamma(1/2)", "1.7724538509055160272981674833411451827975"),
        (r"(2.5)!", "3.3233509704478425511840640312646472177454"),
        (r"\Gamma(-1.5)", "2.3632718012073547030642233111215269103967"),
        (r"\sinh(1)", "1.1752011936438014568823818505956008151557"),
        (r"\cosh(1)", "1.5430806348152437784779056207570616826015"),
        (r"\tanh(1)", "0.7615941559557648881194582826047935904128"),
        (r"\operatorname{arsinh}(1)", "0.8813735870195430252326093249797923090282"),
        (r"\operatorname{arcosh}(2)", "1.3169578969248167086250463473079684440270"),
        (r"\operatorname{artanh}(1/2)", "0.5493061443340548456976226184612628523237"),
        (r"\log_2(10)", "3.3219280948873623478703194294893901758648"),
        (r"cbrt(-8)", "-2.0000000000000000000000000000000000000000"),
        (r"\sqrt[3]{2}", "1.2599210498948731647672106072782283505703"),
        (r"\cot(\pi/4)", "1.0000000000000000000000000000000000000000"),
        (r"\sum_{k=1}^{20} \sqrt{k}", "61.6659778114198007983733457248213288570156"),
    ];
    for (src, want) in cases {
        assert_eq!(dec(src, 40).as_deref(), Ok(want), "{src}");
    }
}

#[test]
fn hundred_digit_euler_gamma_and_gamma_third() {
    assert_eq!(
        dec(r"\gamma", 100).unwrap(),
        "0.5772156649015328606065120900824024310421593359399235988057672348848677267776646709369470632917467495"
    );
    assert!(dec(r"\Gamma(1/3)", 60).unwrap().starts_with("2.678938534707747633655692940974677644128689377957301100950"));
}

#[test]
fn decimal_domain_errors_and_certified_mode_refuses_uncertified_functions() {
    assert!(dec(r"\arcsin(2)", 20).is_err());
    assert!(dec(r"\Gamma(-2)", 20).is_err());
    assert!(dec(r"\operatorname{artanh}(1)", 20).is_err());
    assert!(dec(r"\ln(-1)", 20).is_err());
    // Certified mode refuses functions it has no enclosure for, and domain errors.
    let cert = |e: &str| evaluate_decimal_certified(e, &HashMap::new(), 30, rustmath_core::Rounding::HalfAway);
    assert_eq!(cert(r"\operatorname{lambertw}(1)").as_deref(), Ok("0.567143290409783872999968662210"));
    assert!(cert(r"\operatorname{lambertw}(2,1)").is_err());
    assert!(cert(r"\operatorname{Cl2}(1)").is_err());
    assert!(cert(r"\arcsin(2)").is_err());
    assert!(cert(r"\Gamma(-2)").is_err());
}

#[test]
fn exact_rational_sums_products_and_integer_functions() {
    assert_eq!(
        exact(r"\sum_{k=1}^{100} \frac{1}{k^2}"),
        "1589508694133037873112297928517553859702383498543709859889432834803818131090369901/972186144434381030589657976672623144161975583995746241782720354705517986165248000"
    );
    assert_eq!(exact(r"\prod_{k=1}^{10} \frac{k}{k+1}"), "1/11");
    assert_eq!(exact("30!"), "265252859812191058636308480000000");
    assert_eq!(exact(r"\binom{50}{25}"), "126410606437752");
    assert_eq!(exact("9!!"), "945");
    assert_eq!(exact("2^{-3}"), "1/8");
    assert_eq!(exact(r"\lfloor \frac{7}{2} \rfloor + \lceil \frac{7}{2} \rceil"), "7");
    assert_eq!(exact(r"floor(\frac{7}{2})"), "3");
}

#[test]
fn big_integer_number_theory() {
    let n = BigInt::parse_str("1000000000000000009").unwrap();
    assert!(is_prime_big(&n));
    assert_eq!(
        next_prime_big(&BigInt::parse_str("1000000000000000000").unwrap()).to_string(),
        "1000000000000000003"
    );
    let f = |s: &str| format_factorization_latex(&BigInt::parse_str(s).unwrap()).unwrap();
    assert_eq!(f("360"), r"2^{3} \cdot 3^{2} \cdot 5");
    assert_eq!(f("600851475143"), r"71 \cdot 839 \cdot 1471 \cdot 6857");
    // 2^64 + 1 (Landry): 274177 * 67280421310721
    assert_eq!(f("18446744073709551617"), r"274177 \cdot 67280421310721");
}

#[test]
fn gamma_constant_versus_gamma_function() {
    let ev = |s: &str| {
        let e = mathlist_to_expr(&parse_auto(s)).unwrap();
        rustmath_core::eval(&e, &HashMap::new()).unwrap()
    };
    assert!((ev(r"\gamma + 1") - 1.577_215_664_901_533).abs() < 1e-15);
    assert!((ev(r"\gamma(5)") - 24.0).abs() < 1e-12);
    assert!((ev(r"\Gamma(5)") - 24.0).abs() < 1e-12);
}

#[test]
fn complex_cbrt_and_precise_display() {
    let c = |s: &str| eval_complex(&mathlist_to_expr(&parse_auto(s)).unwrap(), &HashMap::new()).unwrap();
    assert_eq!(c("cbrt(-8)"), Complex::from_real(-2.0));
    let g = c(r"\Gamma(0.5+10i)");
    // |Γ(1/2 + iy)| = sqrt(π / cosh(π y))
    let want = (std::f64::consts::PI / (10.0 * std::f64::consts::PI).cosh()).sqrt();
    assert!((g.abs() - want).abs() < 1e-18);
    assert!(g.format_latex_precise().starts_with("0.000000337872437"));
    assert_eq!(format_real_precise(2.0884875837625446e-45), r"2.08848758376254 \times 10^{-45}");
    assert_eq!(format_real_precise(1.0 / 3.0), "0.333333333333333");
    assert_eq!(format_real_precise(-2.0), "-2");
}
