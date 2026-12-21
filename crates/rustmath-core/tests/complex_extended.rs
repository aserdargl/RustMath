use rustmath_core::complex::{
    complex_beta, complex_erf, complex_erfc, complex_erfi, complex_gamma, complex_lambertw,
    complex_lgamma, complex_zeta,
};
use rustmath_core::*;
use std::collections::HashMap;
use std::f64::consts::{E, FRAC_PI_2, FRAC_PI_4, LN_2, PI};

fn eval_c(src: &str) -> Complex {
    let ast = parse_auto(src);
    let expr = mathlist_to_expr(&ast).unwrap_or_else(|e| panic!("parse failed for `{src}`: {e}"));
    eval_complex(&expr, &HashMap::new())
        .unwrap_or_else(|e| panic!("eval_complex failed for `{src}`: {e}"))
}

fn eval_c_with(src: &str, vars: &HashMap<String, Complex>) -> Result<Complex, String> {
    let ast = parse_auto(src);
    let expr = mathlist_to_expr(&ast)?;
    eval_complex(&expr, vars)
}

fn assert_c_close(got: Complex, want: Complex, tol: f64, label: &str) {
    let err = (got - want).abs();
    let scale = 1.0 + want.abs();
    assert!(
        err <= tol * scale,
        "{label}: got ({}, {}), expected ({}, {}), err={err:.3e} > tol={:.3e}",
        got.re,
        got.im,
        want.re,
        want.im,
        tol * scale
    );
}

#[test]
fn unary_trig_hyperbolic_inverses_and_branch_cuts() {
    // Reference branch-cut value: C99/NumPy asin(2 + 0i) = pi/2 + i*ln(2 + sqrt(3))
    let acosh_2 = (2.0 + 3.0_f64.sqrt()).ln(); // 1.3169578969248166
    assert_c_close(
        eval_c("arcsin(2)"),
        Complex::new(FRAC_PI_2, acosh_2),
        1e-14,
        "arcsin(2)",
    );
    assert_c_close(
        eval_c("asin(2)"),
        Complex::new(FRAC_PI_2, acosh_2),
        1e-14,
        "asin(2) alias",
    );
    assert_c_close(
        eval_c("arccos(2)"),
        Complex::new(0.0, -acosh_2),
        1e-14,
        "arccos(2)",
    );
    assert_c_close(
        eval_c("acos(-2)"),
        Complex::new(PI, -acosh_2),
        1e-14,
        "acos(-2)",
    );
    // arcsin(z) + arccos(z) = pi/2 everywhere
    for z in [
        Complex::new(2.0, 0.0),
        Complex::new(-2.0, 0.0),
        Complex::new(0.3, 1.4),
        Complex::new(-1.7, -0.8),
        Complex::new(50.0, -30.0),
    ] {
        assert_c_close(z.asin() + z.acos(), Complex::from_real(FRAC_PI_2), 1e-13, "asin+acos=pi/2");
    }

    // Branch cuts of atan, atanh, asinh, acosh
    assert_c_close(
        eval_c("atanh(2)"),
        Complex::new(0.5 * 3.0_f64.ln(), FRAC_PI_2),
        1e-14,
        "atanh(2)",
    );
    assert_c_close(
        eval_c("arctan(2*i)"),
        Complex::new(FRAC_PI_2, 0.5 * 3.0_f64.ln()),
        1e-14,
        "arctan(2i)",
    );
    assert_c_close(
        eval_c("asinh(2*i)"),
        Complex::new(acosh_2, FRAC_PI_2),
        1e-14,
        "asinh(2i)",
    );
    assert_c_close(
        eval_c("acosh(-2)"),
        Complex::new(acosh_2, PI),
        1e-14,
        "acosh(-2)",
    );
    assert_c_close(eval_c("acosh(0)"), Complex::new(0.0, FRAC_PI_2), 1e-14, "acosh(0)");

    // Reciprocal trig & hyperbolic and their inverses (+ aliases)
    for alias_pair in [
        ("arccot(1+i)", "acot(1+i)"),
        ("arcsec(1+i)", "asec(1+i)"),
        ("arccsc(1+i)", "acsc(1+i)"),
        ("asinh(1+i)", "arsinh(1+i)"),
        ("asinh(1+i)", "arcsinh(1+i)"),
        ("acosh(1+i)", "arcosh(1+i)"),
        ("acosh(1+i)", "arccosh(1+i)"),
        ("atanh(1+i)", "artanh(1+i)"),
        ("atanh(1+i)", "arctanh(1+i)"),
        ("acoth(1+i)", "arcoth(1+i)"),
        ("acoth(1+i)", "arccoth(1+i)"),
        ("asech(1+i)", "arsech(1+i)"),
        ("asech(1+i)", "arcsech(1+i)"),
        ("acsch(1+i)", "arcsch(1+i)"),
        ("acsch(1+i)", "arccsch(1+i)"),
    ] {
        assert_c_close(eval_c(alias_pair.0), eval_c(alias_pair.1), 1e-14, alias_pair.1);
    }

    // Reciprocal identities at z = 0.7 - 1.2i
    let z = Complex::new(0.7, -1.2);
    assert_c_close(z.tan() * z.cot(), Complex::ONE, 1e-14, "tan*cot=1");
    assert_c_close(z.cos() * z.sec(), Complex::ONE, 1e-14, "cos*sec=1");
    assert_c_close(z.sin() * z.csc(), Complex::ONE, 1e-14, "sin*csc=1");
    assert_c_close(z.tanh() * z.coth(), Complex::ONE, 1e-14, "tanh*coth=1");
    assert_c_close(z.cosh() * z.sech(), Complex::ONE, 1e-14, "cosh*sech=1");
    assert_c_close(z.sinh() * z.csch(), Complex::ONE, 1e-14, "sinh*csch=1");

    // log2, log10, cbrt (principal), abs, arg, conj, re, im, sign
    assert_c_close(eval_c("log2(-4)"), Complex::new(2.0, PI / LN_2), 1e-14, "log2(-4)");
    assert_c_close(
        eval_c("log10(-100)"),
        Complex::new(2.0, PI / 10.0_f64.ln()),
        1e-14,
        "log10(-100)",
    );
    // `cbrt` is the real surd on the real axis (consistent with real mode): cbrt(-8) = -2.
    // The principal cube root 2 e^{i pi/3} = 1 + i sqrt(3) stays available as (-8)^{1/3}.
    assert_c_close(eval_c("cbrt(-8)"), Complex::from_real(-2.0), 1e-14, "cbrt(-8) real surd");
    assert_c_close(
        eval_c("(-8)^{1/3}"),
        Complex::new(1.0, 3.0_f64.sqrt()),
        1e-14,
        "(-8)^(1/3) principal",
    );
    assert_c_close(eval_c("cbrt(8i)"), Complex::new(3.0_f64.sqrt(), 1.0), 1e-14, "cbrt(8i) principal");
    assert_c_close(eval_c("abs(3+4*i)"), Complex::from_real(5.0), 1e-14, "abs(3+4i)");
    assert_c_close(eval_c("arg(1+i)"), Complex::from_real(FRAC_PI_4), 1e-14, "arg(1+i)");
    assert_c_close(eval_c("conj(3-4*i)"), Complex::new(3.0, 4.0), 1e-14, "conj(3-4i)");
    assert_c_close(eval_c(r"\Re(3+4i)"), Complex::from_real(3.0), 1e-14, "Re(3+4i)");
    assert_c_close(eval_c(r"\Im(3+4i)"), Complex::from_real(4.0), 1e-14, "Im(3+4i)");
    assert_c_close(eval_c("sign(3+4*i)"), Complex::new(0.6, 0.8), 1e-14, "sign(3+4i)");
    assert_c_close(eval_c("sign(0)"), Complex::ZERO, 1e-14, "sign(0)");

    // Poles must return Err (never NaN)
    assert!(eval_c_with("ln(0)", &HashMap::new()).is_err());
    assert!(eval_c_with("arctan(i)", &HashMap::new()).is_err());
    assert!(eval_c_with("atanh(1)", &HashMap::new()).is_err());
    assert!(eval_c_with("arcsec(0)", &HashMap::new()).is_err());
    assert!(eval_c_with("arccsc(0)", &HashMap::new()).is_err());
    assert!(eval_c_with("asech(0)", &HashMap::new()).is_err());
    assert!(eval_c_with("acsch(0)", &HashMap::new()).is_err());
}

#[test]
fn numerical_stability_and_random_complex_identities() {
    // Deterministic PRNG (xorshift64) for 40 diverse complex points across all 4 quadrants & scales
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next_f64 = || -> f64 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state as f64 / u64::MAX as f64) * 2.0 - 1.0
    };

    let mut samples = Vec::new();
    for k in 0..40 {
        let scale = if k < 25 { 3.0 } else if k < 35 { 15.0 } else { 0.05 };
        samples.push(Complex::new(next_f64() * scale, next_f64() * scale));
    }
    // Also add near-cut and large-|z| points
    samples.push(Complex::new(1.0 + 1e-12, 1e-12));
    samples.push(Complex::new(-1.0 - 1e-12, -1e-12));
    samples.push(Complex::new(0.0, 1.0 + 1e-10));
    samples.push(Complex::new(1e-10, 2.0));

    for &z in &samples {
        assert_c_close(z.asin().sin(), z, 1e-11, "sin(asin z)=z");
        assert_c_close(z.acos().cos(), z, 1e-11, "cos(acos z)=z");
        assert_c_close(z.atan().tan(), z, 1e-11, "tan(atan z)=z");
        assert_c_close(z.acot().cot(), z, 1e-11, "cot(acot z)=z");
        assert_c_close(z.asec().sec(), z, 1e-11, "sec(asec z)=z");
        assert_c_close(z.acsc().csc(), z, 1e-11, "csc(acsc z)=z");
        assert_c_close(z.asinh().sinh(), z, 1e-11, "sinh(asinh z)=z");
        assert_c_close(z.acosh().cosh(), z, 1e-11, "cosh(acosh z)=z");
        assert_c_close(z.atanh().tanh(), z, 1e-11, "tanh(atanh z)=z");
        assert_c_close(z.acoth().coth(), z, 1e-11, "coth(acoth z)=z");
        assert_c_close(z.asech().sech(), z, 1e-11, "sech(asech z)=z");
        assert_c_close(z.acsch().csch(), z, 1e-11, "csch(acsch z)=z");
        assert_c_close(z.ln().exp(), z, 1e-12, "exp(ln z)=z");
        assert_c_close(z.sqrt() * z.sqrt(), z, 1e-12, "sqrt(z)^2=z");
        assert_c_close(z.cbrt() * z.cbrt() * z.cbrt(), z, 1e-12, "cbrt(z)^3=z");

        // Hyperbolic & trig Pythagorean identities (for moderate |z| where cosh/sinh stay moderate)
        if z.re.abs() < 5.0 && z.im.abs() < 5.0 {
            let ch = z.cosh();
            let sh = z.sinh();
            assert_c_close(ch * ch - sh * sh, Complex::ONE, 1e-10, "cosh^2 - sinh^2 = 1");
            let c = z.cos();
            let s = z.sin();
            assert_c_close(c * c + s * s, Complex::ONE, 1e-10, "cos^2 + sin^2 = 1");
        }
    }

    // Large |z| stability test (must NOT overflow or cancel to NaN!)
    for z_big in [
        Complex::new(1e200, 1e200),
        Complex::new(-1e200, 1e199),
        Complex::new(1e100, -1e100),
        Complex::new(-1e100, 0.0),
    ] {
        let as_v = z_big.asinh();
        assert!(as_v.is_finite(), "asinh({z_big}) overflowed");
        let want_re = (z_big.abs().ln() + LN_2).copysign(z_big.re);
        assert!(
            (as_v.re - want_re).abs() < 1e-11 * want_re.abs(),
            "asinh large |z| mismatch: got {}, expected {}",
            as_v.re,
            want_re
        );
        assert!(z_big.acosh().is_finite(), "acosh({z_big}) overflowed");
        assert!(z_big.asin().is_finite(), "asin({z_big}) overflowed");
        assert!(z_big.acos().is_finite(), "acos({z_big}) overflowed");
        assert!(z_big.atanh().is_finite(), "atanh({z_big}) overflowed");
        assert!(z_big.atan().is_finite(), "atan({z_big}) overflowed");
        assert!(z_big.ln().is_finite(), "ln({z_big}) overflowed");
        assert!(z_big.sqrt().is_finite(), "sqrt({z_big}) overflowed");
    }
}

#[test]
fn complex_special_functions_gamma_lgamma_beta_erf_zeta_lambertw() {
    // 1. Complex Gamma: Γ(1 + i) = 0.49801566811835604 - 0.15494982830181068i
    //    and |Γ(1 + i)|^2 = pi / sinh(pi), Γ(z + 1) = z * Γ(z), reflection Γ(z)Γ(1-z) = pi/sin(pi*z)
    let g_1pi = eval_c("gamma(1+i)");
    assert_c_close(
        g_1pi,
        Complex::new(0.498_015_668_118_356, -0.154_949_828_301_810_68),
        1e-13,
        "gamma(1+i)",
    );
    let mod_sq = g_1pi.norm_sqr();
    assert!((mod_sq - PI / PI.sinh()).abs() < 1e-14);

    // Reflection & recurrence across complex plane including negative Re(z)
    for z in [
        Complex::new(-2.3, 1.7),
        Complex::new(-0.4, -0.9),
        Complex::new(3.2, -2.5),
        Complex::new(0.5, 4.0),
    ] {
        let gz = complex_gamma(z).unwrap();
        let gz1 = complex_gamma(z + Complex::ONE).unwrap();
        assert_c_close(gz1, z * gz, 1e-12, "Gamma(z+1) = z*Gamma(z)");
        let g1mz = complex_gamma(Complex::ONE - z).unwrap();
        let refl = Complex::from_real(PI) / (Complex::from_real(PI) * z).sin();
        assert_c_close(gz * g1mz, refl, 1e-11, "Gamma reflection");
    }
    assert!(complex_gamma(Complex::ZERO).is_err());
    assert!(complex_gamma(Complex::from_real(-3.0)).is_err());

    // 2. Complex lgamma: exp(lgamma(z)) == gamma(z) AND continuous imaginary part (no 2π jumps!)
    let lg_10i = complex_lgamma(Complex::new(1.0, 10.0)).unwrap();
    // Exact |Γ(1 + 10i)|^2 = 10π / sinh(10π) => Re(LogGamma(1 + 10i)) = 0.5 * ln(10π / sinh(10π)) = -13.637732188247215
    // Continuous branch Im(LogGamma(1 + 10i)) = 13.80291297422989 (> 4π, NOT wrapped modulo 2π!)
    assert_c_close(
        lg_10i,
        Complex::new(-13.637_732_188_247_215, 13.802_912_974_229_89),
        1e-12,
        "lgamma(1+10i) unwrapped branch",
    );
    assert_c_close(lg_10i.exp(), complex_gamma(Complex::new(1.0, 10.0)).unwrap(), 1e-12, "exp(lgamma)=gamma");

    // Negative real part lgamma continuity & exp(lgamma) == gamma
    for z in [
        Complex::new(-3.4, 2.1),
        Complex::new(-25.5, 1.2),
        Complex::new(-0.5, 0.0),
    ] {
        let lg = complex_lgamma(z).unwrap();
        let g = complex_gamma(z).unwrap();
        assert_c_close(lg.exp(), g, 1e-11, "exp(lgamma(z)) == gamma(z)");
    }

    // 3. Complex Beta: B(a, b) = Γ(a)Γ(b)/Γ(a+b) and symmetry B(a, b) = B(b, a)
    let a = Complex::new(1.5, 0.8);
    let b = Complex::new(2.2, -0.6);
    let bab = eval_c("beta(1.5+0.8*i, 2.2-0.6*i)");
    let expected_b = complex_gamma(a).unwrap() * complex_gamma(b).unwrap()
        / complex_gamma(a + b).unwrap();
    assert_c_close(bab, expected_b, 1e-12, "beta(a,b)");
    assert_c_close(complex_beta(a, b).unwrap(), complex_beta(b, a).unwrap(), 1e-13, "beta symmetry");

    // 4. Complex erf / erfc / erfi — verify against exact defining integral (2z/√π) ∫_0^1 exp(-z^2 t^2) dt!
    let erf_by_quad = |z: Complex| -> Complex {
        // Composite Simpson's rule with 16000 subintervals on [0, 1] -> < 1e-13 rel error for |z| <= 4.5
        let n = 16000usize;
        let h = 1.0 / (n as f64);
        let z2 = z * z;
        let mut sum = Complex::ONE + (-z2).exp();
        for k in 1..n {
            let t = (k as f64) * h;
            let w = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum = sum + (-(z2 * Complex::from_real(t * t))).exp() * Complex::from_real(w);
        }
        sum * Complex::from_real(h / 3.0 * 2.0 / PI.sqrt()) * z
    };
    assert_c_close(
        eval_c("erf(1+i)"),
        Complex::new(1.316_151_281_697_947_6, 0.190_453_469_237_834_69),
        1e-13,
        "erf(1+i)",
    );
    // Test Weideman regime (|z| > 2.5) across all sectors: x > y, x ≈ y, y > x, and negative quadrants!
    for z in [
        Complex::new(3.0, 2.0),
        Complex::new(2.5, 2.5),
        Complex::new(1.0, 3.5),
        Complex::new(0.2, 4.0),
        Complex::new(4.0, 0.3),
        Complex::new(-2.7, 1.8),
        Complex::new(-1.3, -3.1),
    ] {
        assert_c_close(
            complex_erf(z).unwrap(),
            erf_by_quad(z),
            1e-12,
            &format!("erf({z}) vs defining integral"),
        );
    }
    // Symmetries: erf(-z) = -erf(z), erf(conj(z)) = conj(erf(z)), erf(z) + erfc(z) = 1, erfi(z) = -i*erf(iz)
    for z in [
        Complex::new(0.4, 1.3),
        Complex::new(2.8, -1.9),
        Complex::new(-1.5, 3.1),
        Complex::new(-3.2, -0.7),
    ] {
        let ez = complex_erf(z).unwrap();
        assert_c_close(complex_erf(-z).unwrap(), -ez, 1e-12, "erf odd");
        assert_c_close(complex_erf(z.conj()).unwrap(), ez.conj(), 1e-12, "erf conj");
        assert_c_close(ez + complex_erfc(z).unwrap(), Complex::ONE, 1e-12, "erf+erfc=1");
        let iz = Complex::I * z;
        assert_c_close(
            complex_erfi(z).unwrap(),
            -Complex::I * complex_erf(iz).unwrap(),
            1e-12,
            "erfi(z)=-i*erf(iz)",
        );
    }

    // 5. Complex Riemann Zeta:
    //    - Known values: ζ(2) = π^2/6, ζ(0) = -1/2, ζ(-1) = -1/12, ζ(-2) = 0
    //    - First 3 non-trivial Riemann zeros on critical line Re(s) = 1/2!
    //    - Functional equation check for Re(s) < 0: ζ(-0.5 + 2i)
    assert_c_close(eval_c("zeta(2)"), Complex::from_real(PI * PI / 6.0), 1e-13, "zeta(2)");
    assert_c_close(eval_c("zeta(0)"), Complex::from_real(-0.5), 1e-14, "zeta(0)");
    assert_c_close(eval_c("zeta(-1)"), Complex::from_real(-1.0 / 12.0), 1e-13, "zeta(-1)");
    assert_c_close(eval_c("zeta(-2)"), Complex::ZERO, 1e-14, "zeta(-2)");
    for &t_zero in &[
        14.134_725_141_734_693,
        21.022_039_638_771_555,
        25.010_857_580_145_69,
    ] {
        let z0 = complex_zeta(Complex::new(0.5, t_zero)).unwrap();
        assert!(
            z0.abs() < 1e-11,
            "ζ(1/2 + {t_zero}i) should be ~0, got ({}, {}), |z|={:.3e}",
            z0.re,
            z0.im,
            z0.abs()
        );
    }
    // Reference: ζ(1 + i) = 0.5821580597520036 - 0.9268485643308071i
    assert_c_close(
        eval_c("zeta(1+i)"),
        Complex::new(0.582_158_059_752_003_6, -0.926_848_564_330_807_1),
        1e-12,
        "zeta(1+i)",
    );
    // Functional equation check at s = -0.5 + 2i:
    // ζ(-0.5 + 2i) = -0.10665180614424294 - 0.16834205851568478i
    let s_neg = Complex::new(-0.5, 2.0);
    let zs = complex_zeta(s_neg).unwrap();
    let z1ms = complex_zeta(Complex::ONE - s_neg).unwrap();
    let expected_zs = Complex::from_real(2.0).powc(s_neg)
        * Complex::from_real(PI).powc(s_neg - Complex::ONE)
        * (Complex::from_real(PI * 0.5) * s_neg).sin()
        * complex_gamma(Complex::ONE - s_neg).unwrap()
        * z1ms;
    assert_c_close(zs, expected_zs, 1e-12, "zeta functional equation");
    assert!(complex_zeta(Complex::ONE).is_err());

    // 6. Complex Lambert W across branches k = -2, -1, 0, 1, 2
    for &z in &[
        Complex::new(1.0, 2.0),
        Complex::new(-2.0, 0.0), // below real branch point -1/e -> complex W_0(-2)!
        Complex::new(-0.3, 0.4),
        Complex::new(0.0, 3.0),
        Complex::new(-1.0 / E - 0.01, 0.005),
    ] {
        for k in -2..=2 {
            let w = complex_lambertw(k, z).unwrap();
            assert_c_close(w * w.exp(), z, 1e-12, &format!("W_{k}({z}) * exp(W_{k}({z})) == z"));
        }
    }
    // Check via eval_complex for both unary and 2-arg CallMulti W_k(z) / lambertw(k, z)
    let w0_neg2 = eval_c("lambertw(-2)");
    assert_c_close(w0_neg2 * w0_neg2.exp(), Complex::from_real(-2.0), 1e-13, "W_0(-2)");
    assert!(w0_neg2.im > 0.0, "W_0(-2 + 0i) must be in upper half-plane");
    let w1_i = eval_c("lambertw(1, i)");
    assert_c_close(w1_i * w1_i.exp(), Complex::I, 1e-13, "W_1(i)");
    let wm1_sub = eval_c(r"W_{-1}(1+i)");
    assert_c_close(wm1_sub * wm1_sub.exp(), Complex::new(1.0, 1.0), 1e-13, "W_{-1}(1+i)");
}

#[test]
fn real_only_fallback_callmulti_factorial_and_comparisons() {
    // 2. Real-only functions fall back to real eval when Im == 0, else Err with Turkish message
    assert_c_close(eval_c("floor(3.7)"), Complex::from_real(3.0), 1e-14, "floor(3.7)");
    assert_c_close(eval_c("ceil(-2.3)"), Complex::from_real(-2.0), 1e-14, "ceil(-2.3)");
    assert_c_close(eval_c("gcd(48, 18)"), Complex::from_real(6.0), 1e-14, "gcd(48,18)");
    assert_c_close(
        eval_c("bessel_j(0, 1.0)"),
        Complex::from_real(special::bessel_j(0.0, 1.0).unwrap()),
        1e-14,
        "bessel_j(0,1)",
    );
    assert!(eval_c_with("floor(1+i)", &HashMap::new()).is_err());
    assert!(eval_c_with("ceil(2-3*i)", &HashMap::new()).is_err());
    assert!(eval_c_with("gcd(6+i, 4)", &HashMap::new()).is_err());
    assert!(eval_c_with("bessel_j(0, 1+i)", &HashMap::new()).is_err());

    // 3. CallMulti: log(z, b), pow(z, w), atan2 (real), root(n, z), polar/rect, hypot (real), min/max (real), beta
    assert_c_close(
        eval_c("log(-8, 2)"),
        Complex::new(3.0, PI / LN_2),
        1e-14,
        "log(-8, 2)",
    );
    assert_c_close(
        eval_c("pow(i, i)"),
        Complex::from_real((-FRAC_PI_2).exp()),
        1e-14,
        "pow(i, i) = e^(-pi/2)",
    );
    assert_c_close(
        eval_c("root(3, -8)"),
        Complex::new(1.0, 3.0_f64.sqrt()),
        1e-14,
        "root(3, -8)",
    );
    assert_c_close(eval_c("polar(2, pi/3)"), Complex::new(1.0, 3.0_f64.sqrt()), 1e-14, "polar");
    assert_c_close(eval_c("rect(2, pi/2)"), Complex::new(0.0, 2.0), 1e-14, "rect");
    assert_c_close(eval_c("atan2(1, 1)"), Complex::from_real(FRAC_PI_4), 1e-14, "atan2 real");
    assert!(eval_c_with("atan2(i, 1)", &HashMap::new()).is_err());
    assert_c_close(eval_c("hypot(3, 4)"), Complex::from_real(5.0), 1e-14, "hypot real");
    assert!(eval_c_with("hypot(3+i, 4)", &HashMap::new()).is_err());
    assert_c_close(eval_c("min(3, -2, 5)"), Complex::from_real(-2.0), 1e-14, "min real");
    assert_c_close(eval_c("max(3, -2, 5)"), Complex::from_real(5.0), 1e-14, "max real");
    assert!(eval_c_with("min(1+i, 2)", &HashMap::new()).is_err());
    assert!(eval_c_with("max(1+i, 2)", &HashMap::new()).is_err());

    // 4. Factorial: integer, non-integer real, complex via Γ(z+1), overflow > 170 -> Err "taşma"
    assert_c_close(eval_c("5!"), Complex::from_real(120.0), 1e-14, "5!");
    assert_c_close(
        eval_c("(0.5)!"),
        Complex::from_real(0.5 * PI.sqrt()),
        1e-14,
        "(1/2)! = sqrt(pi)/2",
    );
    assert_c_close(
        eval_c("i!"),
        complex_gamma(Complex::new(1.0, 1.0)).unwrap(),
        1e-14,
        "i! = Gamma(1+i)",
    );
    let err_ovf = eval_c_with("171!", &HashMap::new()).unwrap_err();
    assert!(
        err_ovf.contains("taşma"),
        "171! should return overflow message with 'taşma', got: {err_ovf}"
    );
    assert!(eval_c_with("(-2)!", &HashMap::new()).is_err());

    // 5. Comparisons: equality & inequality allowed; ordering on non-real complex numbers -> Err
    assert_c_close(eval_c("(1+i) == (1+i)"), Complex::ONE, 1e-14, "complex ==");
    assert_c_close(eval_c("(1+i) == (1-i)"), Complex::ZERO, 1e-14, "complex == false");
    assert_c_close(eval_c("(1+i) != (1-i)"), Complex::ONE, 1e-14, "complex !=");
    assert!(eval_c_with("(1+i) < (2+i)", &HashMap::new()).is_err());
    assert!(eval_c_with("i > 0", &HashMap::new()).is_err());
    assert!(eval_c_with("(1+i) <= 2", &HashMap::new()).is_err());
    assert!(eval_c_with("(1+i) >= 0", &HashMap::new()).is_err());
}

#[test]
fn polynomial_roots_complex_and_equation_solver() {
    // 1. x^3 + x + 1 = 0 -> 1 real root + 1 complex conjugate pair
    let roots_c3 = polynomial_roots_complex(&[1.0, 1.0, 0.0, 1.0]);
    assert_eq!(roots_c3.len(), 3);
    let real_cnt = roots_c3.iter().filter(|z| z.im.abs() < 1e-10).count();
    let complex_cnt = roots_c3.iter().filter(|z| z.im.abs() > 0.5).count();
    assert_eq!(real_cnt, 1);
    assert_eq!(complex_cnt, 2);
    for &r in &roots_c3 {
        let p = r * r * r + r + Complex::ONE;
        assert!(p.abs() < 1e-12, "x^3+x+1 residual too large at {r}: {}", p.abs());
    }

    // 2. x^4 + 1 = 0 -> 4 complex roots (±√2/2 ± i√2/2)
    let roots_x4 = polynomial_roots_complex(&[1.0, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(roots_x4.len(), 4);
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    for &r in &roots_x4 {
        assert!((r.re.abs() - s2).abs() < 1e-12, "unexpected Re in x^4+1: {r}");
        assert!((r.im.abs() - s2).abs() < 1e-12, "unexpected Im in x^4+1: {r}");
        let p = r * r * r * r + Complex::ONE;
        assert!(p.abs() < 1e-12);
    }

    // 3. Complex-coefficient polynomial: (z - (1+i))(z - (2-3i))(z + 2i) = 0
    let r1 = Complex::new(1.0, 1.0);
    let r2 = Complex::new(2.0, -3.0);
    let r3 = Complex::new(0.0, -2.0);
    // Expand (z - r1)(z - r2)(z - r3) = z^3 - (r1+r2+r3)z^2 + (r1r2+r1r3+r2r3)z - r1r2r3
    let c0 = -(r1 * r2 * r3);
    let c1 = r1 * r2 + r1 * r3 + r2 * r3;
    let c2 = -(r1 + r2 + r3);
    let c3 = Complex::ONE;
    let found = polynomial_roots_complex(&[c0, c1, c2, c3]);
    assert_eq!(found.len(), 3);
    for target in [r1, r2, r3] {
        assert!(
            found.iter().any(|&z| (z - target).abs() < 1e-11),
            "missing root {target} in {:?}",
            found
        );
    }

    // 4. Higher-degree polynomial with zero root & repeated factor: z^5 - z = z(z-1)(z+1)(z-i)(z+i)
    let roots_z5 = polynomial_roots_complex(&[0.0, -1.0, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(roots_z5.len(), 5);
    for target in [
        Complex::ZERO,
        Complex::ONE,
        Complex::from_real(-1.0),
        Complex::I,
        -Complex::I,
    ] {
        assert!(roots_z5.iter().any(|&z| (z - target).abs() < 1e-12));
    }

    // 5. Equation solver end-to-end:
    //    - x^3 + x + 1 = 0 reports all 3 roots (1 real + 2 complex)
    let eq3 = mathlist_to_expr(&parse_auto("x^3 + x + 1 = 0")).unwrap();
    let sol3 = solve_equation_steps(&eq3, "x").unwrap();
    assert!(
        sol3.result_latex.contains("x_{1}")
            && sol3.result_latex.contains("x_{2}")
            && sol3.result_latex.contains("x_{3}")
            && sol3.result_latex.contains('i'),
        "x^3+x+1=0 should report all 3 roots incl. complex pair, got: {}",
        sol3.result_latex
    );

    //    - x^4 + 1 = 0 reports all 4 complex roots
    let eq4 = mathlist_to_expr(&parse_auto("x^4 + 1 = 0")).unwrap();
    let sol4 = solve_equation_steps(&eq4, "x").unwrap();
    assert!(
        sol4.result_latex.contains("x_{1}")
            && sol4.result_latex.contains("x_{2}")
            && sol4.result_latex.contains("x_{3}")
            && sol4.result_latex.contains("x_{4}")
            && sol4.result_latex.matches('i').count() >= 4,
        "x^4+1=0 should report all 4 complex roots, got: {}",
        sol4.result_latex
    );

    //    - Exact closed forms preserved for quadratic & exponential equations
    let eq2 = mathlist_to_expr(&parse_auto("x^2 + 1 = 0")).unwrap();
    assert_eq!(solve_equation_steps(&eq2, "x").unwrap().result_latex, r"x_{1,2} = \pm i");
    let eq_exp = mathlist_to_expr(&parse_auto("2^x = 8")).unwrap();
    assert_eq!(solve_equation_steps(&eq_exp, "x").unwrap().result_latex, "x = 3");
}
