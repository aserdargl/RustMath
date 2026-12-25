//! WP17: certified (interval-enclosure) evaluation of inverse trigonometric, hyperbolic,
//! error and gamma functions. Reference digits were computed independently.

use std::collections::HashMap;

use rustmath_core::{Rounding, evaluate_decimal_certified};

fn cert(src: &str, digits: u32) -> String {
    evaluate_decimal_certified(src, &HashMap::new(), digits, Rounding::HalfAway).unwrap_or_else(|e| panic!("{src}: {e}"))
}

#[test]
fn inverse_trigonometric() {
    assert_eq!(cert(r"\arctan(1)", 40), "0.7853981633974483096156608458198757210493");
    assert_eq!(cert(r"\arctan(3)", 40), "1.2490457723982544258299170772810901230778");
    assert_eq!(cert(r"\arcsin(0.5)", 40), "0.5235987755982988730771072305465838140329");
    assert_eq!(cert(r"\arccos(0.3)", 40), "1.2661036727794991112593187304122222751440");
    assert_eq!(cert(r"\operatorname{atan2}(1, 2)", 30), "0.463647609000806116214256231461");
}

#[test]
fn hyperbolic_and_inverse() {
    assert_eq!(cert(r"\sinh(1)", 40), "1.1752011936438014568823818505956008151557");
    assert_eq!(cert(r"\tanh(0.4)", 40), "0.3799489622552248852677481238968733105132");
    assert_eq!(cert(r"\operatorname{arsinh}(2)", 40), "1.4436354751788103424932767402731052694056");
    assert_eq!(cert(r"\operatorname{artanh}(0.5)", 40), "0.5493061443340548456976226184612628523237");
}

#[test]
fn error_and_gamma_functions() {
    assert_eq!(cert(r"\operatorname{erf}(1)", 40), "0.8427007929497148693412206350826092592961");
    assert_eq!(cert(r"\operatorname{erfc}(0.5)", 40), "0.4795001221869534623172533461080354712635");
    assert_eq!(cert(r"\Gamma(0.5)", 40), "1.7724538509055160272981674833411451827975");
    assert_eq!(cert(r"\Gamma(\frac{1}{3})", 40), "2.6789385347077476336556929409746776441287");
    assert_eq!(cert(r"\Gamma(-1.5)", 40), "2.3632718012073547030642233111215269103967");
    assert_eq!(cert(r"0.5!", 40), "0.8862269254527580136490837416705725913988");
    assert_eq!(cert(r"\operatorname{beta}(0.5, 0.5)", 30), "3.141592653589793238462643383280");
    assert_eq!(cert(r"\log_2(10)", 30), "3.321928094887362347870319429489");
}

#[test]
fn integral_zeta_and_bessel_functions() {
    for (src, want) in [
        (r"\gamma", "0.5772156649015328606065120900824024310422"),
        (r"\zeta(3)", "1.2020569031595942853997381615114499907650"),
        (r"\operatorname{Si}(1)", "0.9460830703671830149413533138231796578123"),
        (r"\operatorname{Ei}(1)", "1.8951178163559367554665209343316342690171"),
        ("J_0(1)", "0.7651976865579665514497175261026632209093"),
        (r"Y_{0}(1)", "0.0882569642156769579829267660235151628278"),
        (r"\operatorname{Ai}(0)", "0.3550280538878172392600631860041831763980"),
    ] {
        assert_eq!(cert(src, 40), want, "{src}");
    }
    // closed forms: ζ(2) = π²/6, ζ(−7) = 1/240, half-integer Bessel functions, Wronskians
    for src in [
        r"\zeta(2) - \frac{\pi^2}{6}",
        r"\zeta(-7) - \frac{1}{240}",
        r"J_{\frac{1}{2}}(3) - \sqrt{\frac{2}{3\pi}} \sin(3)",
        r"K_{\frac{1}{2}}(3) - \sqrt{\frac{\pi}{6}} e^{-3}",
        r"J_{3}(2)Y_{2}(2)-J_{2}(2)Y_{3}(2)-\frac{1}{\pi}",
        r"I_{2}(2)K_{3}(2)+I_{3}(2)K_{2}(2)-\frac{1}{2}",
        r"\operatorname{Ai}(2)\operatorname{Bi}'(2)-\operatorname{Ai}'(2)\operatorname{Bi}(2)-\frac{1}{\pi}",
        r"\operatorname{Ei}(-2) + E_{1}(2)",
        r"\operatorname{li}(e) - \operatorname{Ei}(1)",
    ] {
        assert_eq!(cert(src, 45).trim_matches(['0', '.', '-']), "", "{src}");
    }
}

#[test]
fn certified_special_functions_agree_with_double_precision() {
    use rustmath_core::{eval, mathlist_to_expr, parse_auto};
    for x in ["0.3", "2.5", "9"] {
        for f in [r"\operatorname{Si}(X)", r"\operatorname{Ci}(X)", r"\operatorname{Ei}(X)", "E_{1}(X)", r"\operatorname{Ai}(X)", r"\operatorname{Bi}(X)", "J_{2}(X)", "Y_{1}(X)", "I_{4}(X)", "K_{3}(X)", "Y_{1.25}(X)", "K_{0.3}(X)", r"\zeta(X)"] {
            let src = f.replace('X', x);
            let double = eval(&mathlist_to_expr(&parse_auto(&src)).unwrap(), &HashMap::new()).unwrap();
            let sure: f64 = cert(&src, 25).parse().unwrap();
            assert!((sure - double).abs() < 1e-9 * (1e-3 + sure.abs()), "{src}: {sure} {double}");
        }
    }
}

#[test]
fn undefined_arguments_are_refused() {
    for src in [r"\operatorname{Ci}(-1)", r"\operatorname{Ei}(0)", "Y_{0}(-1)", "J_{0.5}(-1)", r"\zeta(1)", r"\operatorname{Si}(100000)"] {
        assert!(evaluate_decimal_certified(src, &HashMap::new(), 20, Rounding::HalfAway).is_err(), "{src}");
    }
}

#[test]
fn certified_atan2_axes_and_quadrants() {
    for (args, value) in [("1,-1","2.356194490192"), ("-1,-1","-2.356194490192"),
        ("1,0","1.570796326795"), ("-1,0","-1.570796326795"), ("0,-1","3.141592653590")] {
        assert_eq!(cert(&format!(r"\operatorname{{atan2}}({args})"),12),value);
    }
    assert!(evaluate_decimal_certified(r"\operatorname{atan2}(0,0)", &HashMap::new(), 12, Rounding::HalfAway).is_err());
}
