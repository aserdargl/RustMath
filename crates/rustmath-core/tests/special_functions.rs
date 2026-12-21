use rustmath_core::*;
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, LN_2, PI};

fn parse_eval(src: &str) -> Result<f64, String> {
    let expr = mathlist_to_expr(&parse_auto(src))?;
    eval(&expr, &HashMap::new())
}

fn assert_rel_close(actual: f64, expected: f64, rtol: f64, label: &str) {
    assert!(
        actual.is_finite(),
        "{label}: expected {expected}, got non-finite {actual}"
    );
    let diff = (actual - expected).abs();
    let tol = (rtol * expected.abs()).max(1e-14);
    assert!(
        diff <= tol,
        "{label}: got {actual:?}, expected {expected:?}, diff={diff:.3e}, tol={tol:.3e}"
    );
}

#[test]
fn inverse_and_reciprocal_hyperbolic_and_trig() {
    // Inverse hyperbolic + aliases + \operatorname forms
    for src in ["asinh(1.5)", "arsinh(1.5)", "arcsinh(1.5)", r"\operatorname{arsinh}(1.5)", r"\asinh(1.5)"] {
        assert_rel_close(parse_eval(src).unwrap(), 1.5_f64.asinh(), 1e-14, src);
    }
    for src in ["acosh(2.5)", "arcosh(2.5)", "arccosh(2.5)", r"\operatorname{arcosh}(2.5)"] {
        assert_rel_close(parse_eval(src).unwrap(), 2.5_f64.acosh(), 1e-14, src);
    }
    assert_rel_close(parse_eval("acosh(1)").unwrap(), 0.0, 1e-14, "acosh(1)");
    for src in ["atanh(0.5)", "artanh(0.5)", "arctanh(0.5)", r"\operatorname{artanh}(0.5)"] {
        assert_rel_close(parse_eval(src).unwrap(), 0.5_f64.atanh(), 1e-14, src);
    }

    // Reciprocal hyperbolic
    assert_rel_close(parse_eval("coth(2)").unwrap(), 1.0 / 2.0_f64.tanh(), 1e-14, "coth(2)");
    assert_rel_close(parse_eval(r"\coth(2)").unwrap(), 1.0 / 2.0_f64.tanh(), 1e-14, r"\coth(2)");
    assert_rel_close(parse_eval("sech(1.5)").unwrap(), 1.0 / 1.5_f64.cosh(), 1e-14, "sech(1.5)");
    assert_rel_close(parse_eval(r"\operatorname{sech}(0)").unwrap(), 1.0, 1e-14, "sech(0)");
    assert_rel_close(parse_eval("csch(1.5)").unwrap(), 1.0 / 1.5_f64.sinh(), 1e-14, "csch(1.5)");

    // Inverse reciprocal hyperbolic
    assert_rel_close(parse_eval("acoth(2)").unwrap(), 0.5_f64.atanh(), 1e-14, "acoth(2)");
    assert_rel_close(parse_eval("acoth(-3)").unwrap(), (-1.0_f64 / 3.0).atanh(), 1e-14, "acoth(-3)");
    assert_rel_close(parse_eval("asech(0.5)").unwrap(), 2.0_f64.acosh(), 1e-14, "asech(0.5)");
    assert_rel_close(parse_eval("asech(1)").unwrap(), 0.0, 1e-14, "asech(1)");
    assert_rel_close(parse_eval("acsch(2)").unwrap(), 0.5_f64.asinh(), 1e-14, "acsch(2)");
    assert_rel_close(parse_eval("acsch(-0.5)").unwrap(), (-2.0_f64).asinh(), 1e-14, "acsch(-0.5)");

    // Inverse reciprocal trig + aliases
    for src in ["acot(1)", "arccot(1)", r"\operatorname{arccot}(1)"] {
        assert_rel_close(parse_eval(src).unwrap(), PI / 4.0, 1e-14, src);
    }
    assert_rel_close(parse_eval("acot(0)").unwrap(), FRAC_PI_2, 1e-14, "acot(0)");
    assert_rel_close(parse_eval("acot(-1)").unwrap(), -PI / 4.0, 1e-14, "acot(-1)");
    for src in ["asec(2)", "arcsec(2)", r"\operatorname{arcsec}(2)"] {
        assert_rel_close(parse_eval(src).unwrap(), PI / 3.0, 1e-14, src);
    }
    assert_rel_close(parse_eval("asec(-2)").unwrap(), 2.0 * PI / 3.0, 1e-14, "asec(-2)");
    for src in ["acsc(2)", "arccsc(2)", r"\operatorname{arccsc}(2)"] {
        assert_rel_close(parse_eval(src).unwrap(), PI / 6.0, 1e-14, src);
    }
    assert_rel_close(parse_eval("acsc(-2)").unwrap(), -PI / 6.0, 1e-14, "acsc(-2)");

    // Domain errors -> Err
    for bad in [
        "acosh(0.5)",
        "atanh(1)",
        "atanh(-1.1)",
        "acoth(1)",
        "acoth(0.5)",
        "acoth(-1)",
        "asech(0)",
        "asech(-0.2)",
        "asech(1.1)",
        "acsch(0)",
        "coth(0)",
        "csch(0)",
        "asec(0.5)",
        "asec(0)",
        "acsc(0.5)",
        "acsc(0)",
    ] {
        assert!(parse_eval(bad).is_err(), "expected domain error for {bad}");
    }
}

#[test]
fn logarithms_arbitrary_base_and_cbrt() {
    assert_rel_close(parse_eval("log2(8)").unwrap(), 3.0, 1e-14, "log2(8)");
    assert_rel_close(parse_eval("log2(0.25)").unwrap(), -2.0, 1e-14, "log2(0.25)");
    assert_rel_close(parse_eval("log10(1000)").unwrap(), 3.0, 1e-14, "log10(1000)");
    assert_rel_close(parse_eval(r"\operatorname{log10}(100)").unwrap(), 2.0, 1e-14, "op log10");
    assert_rel_close(parse_eval("cbrt(-8)").unwrap(), -2.0, 1e-14, "cbrt(-8)");
    assert_rel_close(parse_eval("cbrt(27)").unwrap(), 3.0, 1e-14, "cbrt(27)");
    assert_rel_close(parse_eval("cbrt(0)").unwrap(), 0.0, 1e-14, "cbrt(0)");
    assert_rel_close(parse_eval(r"\operatorname{cbrt}(-27)").unwrap(), -3.0, 1e-14, "op cbrt");

    // \log_{b}(x) and \log_b x
    assert_rel_close(parse_eval(r"\log_{2}(8)").unwrap(), 3.0, 1e-14, r"\log_{2}(8)");
    assert_rel_close(parse_eval(r"\log_2 8").unwrap(), 3.0, 1e-14, r"\log_2 8");
    assert_rel_close(parse_eval(r"\log_{3}(81)").unwrap(), 4.0, 1e-14, r"\log_{3}(81)");
    assert_rel_close(parse_eval(r"\log_5 125").unwrap(), 3.0, 1e-14, r"\log_5 125");
    assert_rel_close(parse_eval(r"\log_{0.5}(4)").unwrap(), -2.0, 1e-14, r"\log_{0.5}(4)");
    assert_rel_close(parse_eval(r"\log_{2}^{2}(8)").unwrap(), 9.0, 1e-14, r"\log_{2}^{2}(8)");
    assert_rel_close(parse_eval(r"\log_{2}(8)^2").unwrap(), 9.0, 1e-14, r"\log_{2}(8)^2");

    for bad in ["log2(0)", "log2(-4)", r"\log_{1}(5)", r"\log_{-2}(8)", r"\log_{2}(-8)"] {
        assert!(parse_eval(bad).is_err(), "expected error for {bad}");
    }
}

#[test]
fn integer_modulo_and_floor_division_with_precedence() {
    // Mathematical modulo: sign of divisor
    assert_eq!(parse_eval("17 % 5").unwrap(), 2.0);
    assert_eq!(parse_eval("-7 % 3").unwrap(), 2.0);
    assert_eq!(parse_eval("7 % -3").unwrap(), -2.0);
    assert_eq!(parse_eval("-7 % -3").unwrap(), -1.0);
    assert_eq!(parse_eval("-6 % 3").unwrap(), 0.0);
    assert_eq!(parse_eval(r"17 \bmod 5").unwrap(), 2.0);
    assert_eq!(parse_eval(r"-7 \bmod 3").unwrap(), 2.0);
    assert_eq!(parse_eval(r"\operatorname{mod}(-7, 3)").unwrap(), 2.0);
    assert_eq!(parse_eval("mod(-7, 3)").unwrap(), 2.0);

    // Floor division
    assert_eq!(parse_eval("7 // 3").unwrap(), 2.0);
    assert_eq!(parse_eval("-7 // 3").unwrap(), -3.0);
    assert_eq!(parse_eval("7 // -3").unwrap(), -3.0);
    assert_eq!(parse_eval("-7 // -3").unwrap(), 2.0);
    assert_eq!(parse_eval("div(-7, 3)").unwrap(), -3.0);
    assert_eq!(parse_eval(r"\operatorname{div}(-7, 3)").unwrap(), -3.0);

    // Precedence same as * and /
    assert_eq!(parse_eval("1 + 17 % 5 * 3").unwrap(), 7.0);
    assert_eq!(parse_eval("2 + 7 // 3 * 4").unwrap(), 10.0);
    assert_eq!(parse_eval("10 - 7 // 3").unwrap(), 8.0);
    assert_eq!(parse_eval("2 * 10 // 3").unwrap(), 6.0);
    assert_eq!(parse_eval(r"1 + 7 \bmod 3 \cdot 2").unwrap(), 3.0);

    // Division by zero errors
    for bad in ["7 % 0", "7 // 0", "mod(7, 0)", "div(7, 0)", r"7 \bmod 0"] {
        assert!(parse_eval(bad).is_err(), "expected div-by-zero error for {bad}");
    }
}

#[test]
fn gamma_beta_digamma_and_zeta() {
    assert_rel_close(parse_eval("gamma(5)").unwrap(), 24.0, 1e-14, "gamma(5)");
    assert_rel_close(parse_eval(r"\Gamma(5)").unwrap(), 24.0, 1e-14, r"\Gamma(5)");
    assert_rel_close(parse_eval(r"\Gamma(0.5)").unwrap(), PI.sqrt(), 1e-14, "Gamma(1/2)");
    assert_rel_close(parse_eval("gamma(-0.5)").unwrap(), -2.0 * PI.sqrt(), 1e-14, "gamma(-1/2)");
    assert_rel_close(parse_eval("gamma(-1.5)").unwrap(), 4.0 * PI.sqrt() / 3.0, 1e-14, "gamma(-3/2)");
    assert_rel_close(parse_eval("gamma(150)").unwrap(), 3.808_922_637_630_570_3e260, 1e-13, "gamma(150)");
    for pole in ["gamma(0)", "gamma(-1)", "gamma(-5)", r"\Gamma(-2)", "lgamma(0)", "lgamma(-3)"] {
        assert!(parse_eval(pole).is_err(), "expected pole error for {pole}");
    }

    assert_rel_close(parse_eval("beta(2, 3)").unwrap(), 1.0 / 12.0, 1e-14, "beta(2,3)");
    assert_rel_close(parse_eval(r"\Beta(0.5, 0.5)").unwrap(), PI, 1e-14, "Beta(1/2,1/2)");
    assert!(parse_eval("beta(0, 2)").is_err());
    assert!(parse_eval("beta(-1, 3)").is_err());

    let eg = special::EULER_GAMMA;
    assert_rel_close(parse_eval("digamma(1)").unwrap(), -eg, 1e-14, "digamma(1)");
    assert_rel_close(parse_eval(r"\psi(2)").unwrap(), 1.0 - eg, 1e-14, "psi(2)");
    assert_rel_close(parse_eval("psi(0.5)").unwrap(), -eg - 2.0 * LN_2, 1e-14, "psi(0.5)");
    assert_rel_close(parse_eval("digamma(-0.5)").unwrap(), 2.0 - eg - 2.0 * LN_2, 1e-14, "digamma(-0.5)");
    assert!(parse_eval("digamma(0)").is_err());
    assert!(parse_eval("digamma(-2)").is_err());

    assert_rel_close(parse_eval(r"\zeta(2)").unwrap(), PI * PI / 6.0, 1e-14, "zeta(2)");
    assert_rel_close(parse_eval("zeta(3)").unwrap(), 1.202_056_903_159_594_2, 1e-14, "zeta(3)");
    assert_rel_close(parse_eval("zeta(4)").unwrap(), PI.powi(4) / 90.0, 1e-14, "zeta(4)");
    assert_rel_close(parse_eval("zeta(0.5)").unwrap(), -1.460_354_508_809_586_8, 1e-13, "zeta(0.5)");
    assert_rel_close(parse_eval("zeta(0)").unwrap(), -0.5, 1e-14, "zeta(0)");
    assert_rel_close(parse_eval("zeta(-1)").unwrap(), -1.0 / 12.0, 1e-14, "zeta(-1)");
    assert_rel_close(parse_eval("zeta(-2)").unwrap(), 0.0, 1e-14, "zeta(-2)");
    assert_rel_close(parse_eval("zeta(-3)").unwrap(), 1.0 / 120.0, 1e-14, "zeta(-3)");
    assert_rel_close(parse_eval("zeta(-4)").unwrap(), 0.0, 1e-14, "zeta(-4)");
    assert!(parse_eval("zeta(1)").is_err());
}

#[test]
fn error_functions_and_integrals() {
    // erfc accurate in deep tails (not 1 - erf(x))
    assert_rel_close(parse_eval("erfc(0)").unwrap(), 1.0, 1e-14, "erfc(0)");
    assert_rel_close(parse_eval("erfc(10)").unwrap(), 2.088_487_583_762_545e-45, 1e-13, "erfc(10)");
    assert_rel_close(parse_eval("erfc(25)").unwrap(), 8.300_172_571_196_522e-274, 1e-13, "erfc(25)");
    assert_rel_close(parse_eval("erfc(-2)").unwrap(), 1.995_322_265_018_952_8, 1e-14, "erfc(-2)");

    // erfinv round-trip with erf
    for y in [-0.9999, -0.7, -0.2, 0.0, 0.5, 0.9, 0.999999] {
        let x = special::erfinv(y).unwrap();
        assert_rel_close(special::erf(x), y, 1e-14, &format!("erf(erfinv({y}))"));
    }
    assert!(parse_eval("erfinv(1)").is_err());
    assert!(parse_eval("erfinv(-1)").is_err());

    // Si, Ci, Ei, E1, li
    assert_rel_close(parse_eval("Si(0)").unwrap(), 0.0, 1e-14, "Si(0)");
    assert_rel_close(parse_eval("Si(1)").unwrap(), 0.946_083_070_367_183, 1e-14, "Si(1)");
    assert_rel_close(parse_eval("Si(10)").unwrap(), 1.658_347_594_218_874, 1e-14, "Si(10)");
    assert_rel_close(parse_eval("Si(-2)").unwrap(), -parse_eval("Si(2)").unwrap(), 1e-14, "Si odd");
    assert_rel_close(parse_eval("Ci(1)").unwrap(), 0.337_403_922_900_968_13, 1e-14, "Ci(1)");
    assert_rel_close(parse_eval("Ci(10)").unwrap(), -0.045_456_433_004_455_37, 1e-13, "Ci(10)");
    assert!(parse_eval("Ci(0)").is_err());
    assert!(parse_eval("Ci(-1)").is_err());

    assert_rel_close(parse_eval("E1(1)").unwrap(), 0.219_383_934_395_520_27, 1e-14, "E1(1)");
    assert_rel_close(parse_eval("E1(5)").unwrap(), 0.001_148_295_591_275_325_7, 1e-13, "E1(5)");
    assert!(parse_eval("E1(0)").is_err());
    assert_rel_close(parse_eval("Ei(1)").unwrap(), 1.895_117_816_355_936_8, 1e-14, "Ei(1)");
    assert_rel_close(parse_eval("Ei(-1)").unwrap(), -0.219_383_934_395_520_27, 1e-14, "Ei(-1)");
    assert!(parse_eval("Ei(0)").is_err());
    assert_rel_close(parse_eval("li(2)").unwrap(), 1.045_163_780_117_493, 1e-14, "li(2)");
    assert_rel_close(parse_eval("li(0)").unwrap(), 0.0, 1e-14, "li(0)");
    assert!(parse_eval("li(1)").is_err());
    assert!(parse_eval("li(-2)").is_err());

    // Fresnel S, C
    assert_rel_close(parse_eval("fresnel_s(1)").unwrap(), 0.438_259_147_390_354_76, 1e-14, "S(1)");
    assert_rel_close(parse_eval("fresnel_c(1)").unwrap(), 0.779_893_400_376_822_8, 1e-14, "C(1)");
    assert_rel_close(parse_eval("S(3)").unwrap(), 0.496_312_998_967_375, 1e-13, "S(3)");
    assert_rel_close(parse_eval("C(3)").unwrap(), 0.605_720_789_297_685_6, 1e-13, "C(3)");
    assert_rel_close(parse_eval("fresnel_s(-2)").unwrap(), -parse_eval("fresnel_s(2)").unwrap(), 1e-14, "S odd");
}

#[test]
fn bessel_lambertw_airy_elliptic_and_polylog() {
    // Bessel J, Y, I, K (integer & real orders + LaTeX J_n(x))
    assert_rel_close(parse_eval("bessel_j(0, 1)").unwrap(), 0.765_197_686_557_966_6, 1e-14, "J0(1)");
    assert_rel_close(parse_eval(r"J_{0}(1)").unwrap(), 0.765_197_686_557_966_6, 1e-14, "J_{0}(1)");
    assert_rel_close(parse_eval("bessel_j(2, 5)").unwrap(), 0.046_565_116_277_752_216, 1e-13, "J2(5)");
    assert_rel_close(parse_eval("bessel_j(0.5, 2)").unwrap(), (2.0 / (PI * 2.0)).sqrt() * 2.0_f64.sin(), 1e-14, "J_{1/2}(2)");
    assert_rel_close(parse_eval("bessel_y(0, 1)").unwrap(), 0.088_256_964_215_676_96, 1e-13, "Y0(1)");
    assert_rel_close(parse_eval("bessel_y(1, 3)").unwrap(), 0.324_674_424_791_8, 1e-13, "Y1(3)");
    assert_rel_close(parse_eval("bessel_y(0.5, 2)").unwrap(), -(2.0 / (PI * 2.0)).sqrt() * 2.0_f64.cos(), 1e-14, "Y_{1/2}(2)");
    assert_rel_close(parse_eval("bessel_i(0, 2)").unwrap(), 2.279_585_302_336_067_3, 1e-14, "I0(2)");
    assert_rel_close(parse_eval("bessel_i(2, 3)").unwrap(), 2.245_212_440_929_950_7, 1e-13, "I2(3)");
    assert_rel_close(parse_eval("bessel_k(0, 1)").unwrap(), 0.421_024_438_240_708_34, 1e-14, "K0(1)");
    assert_rel_close(parse_eval("bessel_k(1, 3)").unwrap(), 0.040_156_431_128_194_19, 1e-13, "K1(3)");
    assert!(parse_eval("bessel_y(0, 0)").is_err());
    assert!(parse_eval("bessel_k(0, -1)").is_err());

    // Lambert W (W_0 and W_{-1})
    let w1 = parse_eval("lambertw(1)").unwrap();
    assert_rel_close(w1 * w1.exp(), 1.0, 1e-14, "W0(1)*exp(W0(1)) = 1");
    assert_rel_close(parse_eval("lambertw(e)").unwrap(), 1.0, 1e-14, "W0(e) = 1");
    let wm1 = parse_eval("lambertw(-1, -0.2)").unwrap();
    assert!(wm1 < -1.0);
    assert_rel_close(wm1 * wm1.exp(), -0.2, 1e-14, "W_{-1}(-0.2) identity");
    assert_rel_close(parse_eval(r"W_{-1}(-0.2)").unwrap(), wm1, 1e-14, r"W_{-1}(-0.2)");
    assert!(parse_eval("lambertw(-0.5)").is_err());
    assert!(parse_eval("lambertw(-1, 0)").is_err());
    assert!(parse_eval("lambertw(-1, 0.5)").is_err());

    // Airy Ai, Bi
    assert_rel_close(parse_eval("airy_ai(0)").unwrap(), 0.355_028_053_887_817_2, 1e-14, "Ai(0)");
    assert_rel_close(parse_eval("airy_bi(0)").unwrap(), 0.614_926_627_446_000_7, 1e-14, "Bi(0)");
    assert_rel_close(parse_eval("airy_ai(2)").unwrap(), 0.034_924_130_423_274_36, 1e-13, "Ai(2)");
    assert_rel_close(parse_eval("airy_bi(2)").unwrap(), 3.298_094_999_978_214_3, 1e-13, "Bi(2)");
    assert_rel_close(parse_eval("airy_ai(-3)").unwrap(), -0.378_814_293_677_658_06, 1e-13, "Ai(-3)");
    assert_rel_close(parse_eval("airy_bi(-3)").unwrap(), -0.198_289_626_374_926_64, 1e-13, "Bi(-3)");

    // Complete elliptic integrals K(m), E(m)
    assert_rel_close(parse_eval("elliptic_k(0)").unwrap(), FRAC_PI_2, 1e-14, "K(0)");
    assert_rel_close(parse_eval("elliptic_e(0)").unwrap(), FRAC_PI_2, 1e-14, "E(0)");
    assert_rel_close(parse_eval("elliptic_e(1)").unwrap(), 1.0, 1e-14, "E(1)");
    assert_rel_close(parse_eval("elliptic_k(0.5)").unwrap(), 1.854_074_677_301_371_9, 1e-14, "K(0.5)");
    assert_rel_close(parse_eval("elliptic_e(0.5)").unwrap(), 1.350_643_881_047_675_5, 1e-14, "E(0.5)");
    assert_rel_close(parse_eval("elliptic_k(-1)").unwrap(), 1.854_074_677_301_371_9 / 2.0_f64.sqrt(), 1e-14, "K(-1)");
    assert!(parse_eval("elliptic_k(1)").is_err());
    assert!(parse_eval("elliptic_e(1.5)").is_err());

    // Polylogarithm Li_s(x)
    assert_rel_close(parse_eval("polylog(2, 1)").unwrap(), PI * PI / 6.0, 1e-14, "Li_2(1)");
    assert_rel_close(parse_eval("polylog(2, -1)").unwrap(), -PI * PI / 12.0, 1e-14, "Li_2(-1)");
    assert_rel_close(parse_eval("polylog(2, 0.5)").unwrap(), PI * PI / 12.0 - 0.5 * LN_2 * LN_2, 1e-14, "Li_2(0.5)");
    assert_rel_close(parse_eval("polylog(2, 0.8)").unwrap(), 1.074_794_600_008_248_4, 1e-13, "Li_2(0.8)");
    assert_rel_close(parse_eval(r"\operatorname{Li}_{3}(0.5)").unwrap(), 0.537_213_193_608_040_2, 1e-13, "Li_3(0.5)");
    assert_rel_close(parse_eval("polylog(1, -1)").unwrap(), -LN_2, 1e-14, "Li_1(-1)");
    assert!(parse_eval("polylog(2, 1.5)").is_err());
    assert!(parse_eval("polylog(1, 1)").is_err());
}

#[test]
fn number_theory_and_generalized_binomial_from_eval() {
    assert_eq!(parse_eval("gcd(48, 18)").unwrap(), 6.0);
    assert_eq!(parse_eval("gcd(48, 18, 12)").unwrap(), 6.0);
    assert_eq!(parse_eval(r"\gcd(48, 18)").unwrap(), 6.0);
    assert_eq!(parse_eval("lcm(12, 18)").unwrap(), 36.0);
    assert_eq!(parse_eval("lcm(4, 6, 15)").unwrap(), 60.0);
    assert_eq!(parse_eval(r"\lcm(12, 18)").unwrap(), 36.0);

    assert_eq!(parse_eval("binomial(10, 3)").unwrap(), 120.0);
    assert_eq!(parse_eval("nCr(10, 3)").unwrap(), 120.0);
    assert_eq!(parse_eval("choose(10, 3)").unwrap(), 120.0);
    assert_eq!(parse_eval(r"\binom{10}{3}").unwrap(), 120.0);
    assert_rel_close(parse_eval("binomial(0.5, 2)").unwrap(), -0.125, 1e-14, "C(0.5, 2)");
    assert_rel_close(parse_eval(r"\binom{0.5}{2}").unwrap(), -0.125, 1e-14, r"\binom{0.5}{2}");
    assert_rel_close(parse_eval("binomial(-3, 2)").unwrap(), 6.0, 1e-14, "C(-3, 2)");
    assert_eq!(parse_eval("nPr(10, 3)").unwrap(), 720.0);
    assert_eq!(parse_eval("permutations(10, 3)").unwrap(), 720.0);

    assert_eq!(parse_eval("euler_totient(36)").unwrap(), 12.0);
    assert_eq!(parse_eval("phi(36)").unwrap(), 12.0);
    assert_eq!(parse_eval(r"\phi(36)").unwrap(), 12.0);

    assert_eq!(parse_eval("mod_pow(2, 10, 1000)").unwrap(), 24.0);
    assert_eq!(parse_eval("mod_pow(3, 100, 7)").unwrap(), 4.0);
    assert_eq!(parse_eval("mod_inverse(3, 11)").unwrap(), 4.0);
    assert!(parse_eval("mod_inverse(2, 4)").is_err());

    assert_eq!(parse_eval("is_prime(97)").unwrap(), 1.0);
    assert_eq!(parse_eval("is_prime(91)").unwrap(), 0.0);
    assert_eq!(parse_eval("is_prime(1)").unwrap(), 0.0);
    assert_eq!(parse_eval("next_prime(10)").unwrap(), 11.0);
    assert_eq!(parse_eval("next_prime(11)").unwrap(), 13.0);
    assert_eq!(parse_eval("prime_pi(100)").unwrap(), 25.0);
    assert_eq!(parse_eval("prime_pi(10000)").unwrap(), 1229.0);
    assert_eq!(parse_eval("prime_pi(1000000)").unwrap(), 78_498.0);
    assert_eq!(parse_eval("nth_prime(100)").unwrap(), 541.0);
}

#[test]
fn double_factorial_bug_fix_and_representation() {
    let e5 = mathlist_to_expr(&parse_auto("5!!")).unwrap();
    assert!(
        matches!(&e5, Expr::Call(name, _) if name == "double_factorial"),
        "expected Expr::Call(\"double_factorial\", ..), got {e5:?}"
    );
    assert_eq!(eval(&e5, &HashMap::new()).unwrap(), 15.0);
    assert_eq!(parse_eval("6!!").unwrap(), 48.0);
    assert_eq!(parse_eval("0!!").unwrap(), 1.0);
    assert_eq!(parse_eval("1!!").unwrap(), 1.0);
    assert_eq!(parse_eval("7!!").unwrap(), 105.0);
    assert_eq!(parse_eval(r"5!! + \sin(0)").unwrap(), 15.0);
    assert!(parse_eval("(-5)!!").is_err());
    assert!(parse_eval("2.5!!").is_err());

    // Parenthesized (5!)! still computes 120!
    let nested = mathlist_to_expr(&parse_auto("(5!)!")).unwrap();
    assert!(matches!(nested, Expr::Factorial(_)));
    let exact = eval_exact_big_rational(&nested, &HashMap::new()).unwrap();
    assert_eq!(exact.num, BigInt::factorial(120));

    // Optional subfactorial
    assert_eq!(parse_eval("subfactorial(0)").unwrap(), 1.0);
    assert_eq!(parse_eval("subfactorial(4)").unwrap(), 9.0);
    assert_eq!(parse_eval("subfactorial(5)").unwrap(), 44.0);
}

#[test]
fn latex_formatting_roundtrip_and_codegen_no_panic() {
    let samples = [
        ("gamma(5)", r"\Gamma"),
        ("zeta(2)", r"\zeta"),
        ("digamma(2)", r"\psi"),
        ("beta(2, 3)", r"\Beta"),
        ("Si(1)", r"\operatorname{Si}"),
        ("bessel_j(0, 1)", r"J_{0}"),
        ("bessel_y(1, 2)", r"Y_{1}"),
        ("bessel_i(0, 1)", r"I_{0}"),
        ("bessel_k(1, 2)", r"K_{1}"),
        ("lambertw(-1, -0.2)", r"W_{-1}"),
        ("polylog(2, 0.5)", r"\operatorname{Li}_{2}"),
        ("17 % 5", r"\bmod"),
        ("5!!", "!!"),
        (r"\log_{2}(8)", r"\log_{2}"),
        (r"\binom{10}{3}", r"\binom"),
        ("asinh(1)", "asinh"),
        ("cbrt(-8)", r"\sqrt[3]"),
    ];

    for (src, expected_substr) in samples {
        let ast = parse_auto(src);
        let expr = mathlist_to_expr(&ast).unwrap();
        let ltx = expr_to_latex(&expr);
        assert!(
            ltx.contains(expected_substr),
            "{src} -> expected {expected_substr:?} in LaTeX {ltx:?}"
        );
        // Round-trip LaTeX back through eval
        let v1 = eval(&expr, &HashMap::new()).unwrap();
        let v2 = parse_eval(&ltx).unwrap();
        assert_rel_close(v2, v1, 1e-13, &format!("roundtrip {src} -> {ltx}"));

        // Codegen must never panic across all export targets
        for &lang in TargetLang::all_export_targets() {
            let code = generate_code(&ast, lang);
            assert!(!code.is_empty(), "empty codegen for {src} in {lang:?}");
        }
    }

    // Ensure (5!)! does not format as 5!!
    let nested = mathlist_to_expr(&parse_auto("(5!)!")).unwrap();
    let nested_ltx = expr_to_latex(&nested);
    assert!(!nested_ltx.contains("!!"), "nested factorial printed as !!: {nested_ltx}");
}
