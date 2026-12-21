use rustmath_core::*;
use std::collections::HashMap;
use std::f64::consts::PI;

fn parse_expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("Failed to parse `{src}`: {e}"))
}

fn eval_at(expr: &Expr, x: f64, extra: &[(&str, f64)]) -> f64 {
    let mut vars = HashMap::new();
    vars.insert("x".to_string(), x);
    for &(k, v) in extra {
        vars.insert(k.to_string(), v);
    }
    eval(expr, &vars).unwrap_or_else(|e| {
        panic!(
            "Failed to eval `{}` at x={x}: {e}",
            expr_to_latex(expr)
        )
    })
}

fn central_diff(expr: &Expr, x: f64, h: f64, extra: &[(&str, f64)]) -> f64 {
    (eval_at(expr, x + h, extra) - eval_at(expr, x - h, extra)) / (2.0 * h)
}

fn assert_deriv_matches(src: &str, points: &[f64], extra: &[(&str, f64)], h: f64, rtol: f64) {
    let expr = parse_expr(src);
    let d = differentiate(&expr, "x")
        .unwrap_or_else(|e| panic!("differentiate failed for `{src}`: {e}"));
    let d_latex = expr_to_latex(&d);
    assert!(
        !d_latex.is_empty(),
        "empty LaTeX for derivative of `{src}`"
    );
    let reparsed = parse_expr(&d_latex);

    for &x in points {
        let analytic = eval_at(&d, x, extra);
        let roundtrip = eval_at(&reparsed, x, extra);
        let numeric = central_diff(&expr, x, h, extra);

        let rt_tol = 1e-12 * analytic.abs().max(1.0);
        assert!(
            (analytic - roundtrip).abs() <= rt_tol,
            "`{src}` LaTeX roundtrip mismatch at x={x}: analytic={analytic}, roundtrip={roundtrip}, latex=`{d_latex}`"
        );

        let tol = (rtol * numeric.abs().max(analytic.abs())).max(1e-7);
        assert!(
            (analytic - numeric).abs() <= tol,
            "`{src}` derivative mismatch at x={x}: analytic={analytic}, numeric={numeric}, diff={:.3e}, tol={tol:.3e}, latex=`{d_latex}`",
            (analytic - numeric).abs()
        );
    }
}

#[test]
fn inverse_and_reciprocal_trig_and_hyperbolic_derivatives() {
    // Inverse hyperbolic + all WP1 aliases
    for src in [
        "asinh(x)",
        "arsinh(x)",
        "arcsinh(x)",
        "asinh(2*x - 0.3)",
        r"\operatorname{arsinh}(x^2 + 1)",
    ] {
        assert_deriv_matches(src, &[-1.3, 0.7, 2.1], &[], 1e-6, 1e-7);
    }
    for src in [
        "acosh(x)",
        "arcosh(x)",
        "arccosh(x)",
        "acosh(2*x + 0.5)",
    ] {
        assert_deriv_matches(src, &[1.5, 2.7], &[], 1e-6, 1e-7);
    }
    for src in [
        "atanh(x)",
        "artanh(x)",
        "arctanh(x)",
        "atanh(0.4*x + 0.1)",
    ] {
        assert_deriv_matches(src, &[-0.6, 0.35], &[], 1e-6, 1e-7);
    }

    // Inverse reciprocal hyperbolic (test both positive and negative domains where applicable)
    for src in ["acoth(x)", "arcoth(x)", "arccoth(x)"] {
        assert_deriv_matches(src, &[-2.5, 1.8, 3.2], &[], 1e-6, 1e-7);
    }
    assert_deriv_matches("acoth(2*x)", &[-1.4, 1.3], &[], 1e-6, 1e-7);

    for src in ["asech(x)", "arsech(x)", "arcsech(x)"] {
        assert_deriv_matches(src, &[0.25, 0.7], &[], 1e-6, 1e-7);
    }
    assert_deriv_matches("asech(0.5*x + 0.1)", &[0.3, 1.2], &[], 1e-6, 1e-7);

    for src in ["acsch(x)", "arcsch(x)", "arccsch(x)"] {
        // Must handle |x| correctly on negative x!
        assert_deriv_matches(src, &[-2.3, -0.6, 0.8, 2.4], &[], 1e-6, 1e-7);
    }
    assert_deriv_matches("acsch(2*x - 0.5)", &[-1.1, 1.2], &[], 1e-6, 1e-7);

    // Reciprocal hyperbolic
    for src in ["coth(x)", "coth(1.5*x + 0.2)", "sech(x)", "sech(2*x - 0.4)", "csch(x)", "csch(1.3*x)"] {
        assert_deriv_matches(src, &[-1.4, 0.9, 2.1], &[], 1e-6, 1e-7);
    }

    // Inverse trig & inverse reciprocal trig + aliases (verify |x| on asec / acsc for x < -1!)
    for src in ["asin(x)", "acos(x)", "atan(x)"] {
        assert_deriv_matches(src, &[-0.5, 0.4], &[], 1e-6, 1e-7);
    }
    for src in ["acot(x)", "arccot(x)", "acot(2*x + 0.3)"] {
        assert_deriv_matches(src, &[-1.7, 0.8, 2.5], &[], 1e-6, 1e-7);
    }
    for src in ["asec(x)", "arcsec(x)", "acsc(x)", "arccsc(x)"] {
        assert_deriv_matches(src, &[-3.1, -1.6, 1.5, 2.8], &[], 1e-6, 1e-7);
    }
    assert_deriv_matches("asec(2*x)", &[-1.3, 1.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("acsc(2*x)", &[-1.3, 1.4], &[], 1e-6, 1e-7);
}

#[test]
fn logarithms_arbitrary_base_and_cbrt_derivatives() {
    for src in [
        "log2(x)",
        "log2(3*x + 1)",
        "log10(x)",
        "log10(x^2 + 1)",
        r"\log_{2}(x)",
        r"\log_2(x)",
        r"\log_2 x",
        r"\log_{3}(x^2 + 1)",
        "log(x, 5)",
        "log(2*x + 1, 3)",
        r"\log_{x}(x^2 + 1)",
        "log(2*x + 1, x + 2)",
    ] {
        assert_deriv_matches(src, &[1.7, 3.4], &[], 1e-6, 1e-7);
    }

    // cbrt works on BOTH negative and positive arguments
    assert_deriv_matches("cbrt(x)", &[-2.7, -0.8, 0.9, 3.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("cbrt(2*x - 1)", &[-1.5, 2.2], &[], 1e-6, 1e-7);
}

#[test]
fn special_function_derivatives_and_evaluators() {
    // Direct accuracy checks for new polygamma & Airy prime evaluators
    assert!((special::polygamma(1, 1.0).unwrap() - PI * PI / 6.0).abs() < 1e-14);
    assert!((special::polygamma(1, 0.5).unwrap() - PI * PI / 2.0).abs() < 1e-13);
    let z3 = special::zeta(3.0).unwrap();
    assert!((special::polygamma(2, 1.0).unwrap() - (-2.0 * z3)).abs() < 1e-13);
    assert!((special::polygamma(3, 1.0).unwrap() - (PI.powi(4) / 15.0)).abs() < 1e-12);
    // Negative non-integer polygamma reflection check via finite diff of digamma
    for &x in &[-0.35, -1.7, 0.25, 3.4] {
        let h = 1e-6;
        let fd1 = (special::digamma(x + h).unwrap() - special::digamma(x - h).unwrap()) / (2.0 * h);
        let pg1 = special::polygamma(1, x).unwrap();
        assert!((pg1 - fd1).abs() < 1e-7 * pg1.abs().max(1.0), "polygamma(1, {x})");
        let fd2 = (special::polygamma(1, x + h).unwrap() - special::polygamma(1, x - h).unwrap()) / (2.0 * h);
        let pg2 = special::polygamma(2, x).unwrap();
        assert!((pg2 - fd2).abs() < 1e-6 * pg2.abs().max(1.0), "polygamma(2, {x})");
    }
    for pole in [0.0, -1.0, -3.0] {
        assert!(special::polygamma(1, pole).is_err());
    }

    // Airy Wronskian identity Ai(x)*Bi'(x) - Ai'(x)*Bi(x) = 1/pi across Maclaurin & Bessel regions
    for &x in &[-4.5, -2.0, -1.5, -0.5, 0.0, 0.8, 1.5, 2.5, 4.0] {
        let ai = special::airy_ai(x).unwrap();
        let bi = special::airy_bi(x).unwrap();
        let aip = special::airy_ai_prime(x).unwrap();
        let bip = special::airy_bi_prime(x).unwrap();
        let wronskian = ai * bip - aip * bi;
        assert!(
            (wronskian - 1.0 / PI).abs() < 1e-12,
            "Airy Wronskian mismatch at x={x}: got {wronskian}, expected {}",
            1.0 / PI
        );
    }

    // Error functions
    assert_deriv_matches("erf(x)", &[-1.1, 0.0, 0.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("erf(2*x - 0.3)", &[-0.5, 0.7], &[], 1e-6, 1e-7);
    assert_deriv_matches("erfc(x)", &[-0.9, 0.6, 1.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("erfinv(x)", &[-0.6, 0.0, 0.55], &[], 1e-6, 1e-7);
    assert_deriv_matches("erfinv(0.5*x + 0.1)", &[-0.8, 0.7], &[], 1e-6, 1e-7);

    // Gamma, lgamma, digamma, polygamma, beta
    assert_deriv_matches("gamma(x)", &[-1.35, 0.7, 2.8], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"\Gamma(2*x + 0.5)", &[0.6, 1.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("lgamma(x)", &[-1.4, 0.8, 3.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("gamma_ln(2*x)", &[0.7, 2.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("digamma(x)", &[-0.65, 0.8, 2.7], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"\psi(2*x + 1)", &[0.4, 1.9], &[], 1e-6, 1e-7);
    assert_deriv_matches("polygamma(1, x)", &[-0.4, 1.3, 3.1], &[], 1e-6, 1e-6);
    assert_deriv_matches("polygamma(2, 2*x)", &[0.7, 1.6], &[], 1e-6, 1e-6);
    assert_deriv_matches("trigamma(x)", &[0.8, 2.4], &[], 1e-6, 1e-6);
    assert_deriv_matches("beta(x, 2.5)", &[0.7, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("beta(1.5, x)", &[0.8, 2.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("beta(x, x^2 + 1)", &[0.6, 1.3], &[], 1e-6, 1e-7);

    // Zeta symbolic derivative must return clear Err
    assert!(differentiate(&parse_expr("zeta(x)"), "x").is_err());

    // Special integrals: Si, Ci, Ei, li, E1, Fresnel S/C
    assert_deriv_matches("Si(x)", &[-2.1, 0.7, 3.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("Si(2*x + 1)", &[0.5, 1.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("Ci(x)", &[0.8, 2.5, 5.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("Ei(x)", &[-1.7, 0.6, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("li(x)", &[0.4, 2.5, 5.0], &[], 1e-6, 1e-7);
    assert_deriv_matches("E1(x)", &[0.6, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("fresnel_s(x)", &[-1.2, 0.7, 2.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("fresnel_c(x)", &[-1.2, 0.7, 2.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("S(1.5*x)", &[0.6, 1.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("C(1.5*x)", &[0.6, 1.3], &[], 1e-6, 1e-7);

    // Lambert W (principal branch W_0 and lower branch W_{-1})
    assert_deriv_matches("lambertw(x)", &[-0.2, 0.7, 2.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("lambertw(2*x + 0.5)", &[0.3, 1.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("lambertw(-1, x)", &[-0.3, -0.12], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"W_{-1}(x)", &[-0.28, -0.08], &[], 1e-6, 1e-7);

    // Bessel J, Y, I, K (integer & fractional orders + LaTeX subscripted)
    assert_deriv_matches("bessel_j(0, x)", &[0.8, 2.7], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_j(1, x)", &[1.1, 3.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_j(2.5, 2*x)", &[0.9, 2.1], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"J_{2}(x)", &[1.3, 3.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_y(0, x)", &[0.9, 2.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_y(1.5, x)", &[1.2, 3.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_i(0, x)", &[0.7, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_i(2, 1.5*x)", &[0.8, 1.9], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_k(0, x)", &[0.7, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("bessel_k(1.5, x)", &[0.9, 2.4], &[], 1e-6, 1e-7);
    assert!(differentiate(&parse_expr("bessel_j(x, 2)"), "x").is_err());

    // Airy Ai, Bi, Ai', Bi'
    assert_deriv_matches("airy_ai(x)", &[-2.4, -0.6, 0.5, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("airy_bi(x)", &[-2.4, -0.6, 0.5, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("airy_ai_prime(x)", &[-2.4, -0.6, 0.5, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("airy_bi_prime(x)", &[-2.4, -0.6, 0.5, 2.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("airy_ai(2*x - 0.5)", &[-0.8, 1.1], &[], 1e-6, 1e-7);

    // Complete elliptic integrals K(m), E(m)
    assert_deriv_matches("elliptic_k(x)", &[-0.7, 0.25, 0.65], &[], 1e-6, 1e-7);
    assert_deriv_matches("elliptic_e(x)", &[-0.7, 0.25, 0.65], &[], 1e-6, 1e-7);
    assert_deriv_matches("elliptic_k(0.5*x)", &[-1.1, 0.8], &[], 1e-6, 1e-7);

    // Polylogarithm
    assert_deriv_matches("polylog(2, x)", &[-0.6, 0.45], &[], 1e-6, 1e-7);
    assert_deriv_matches("polylog(3, 0.5*x)", &[-0.8, 0.9], &[], 1e-6, 1e-7);
}

#[test]
fn piecewise_constant_non_smooth_and_normal_distribution_derivatives() {
    // Piecewise-constant functions -> derivative 0 away from jumps
    for src in [
        "sign(x)",
        "sgn(2*x + 1)",
        "heaviside(x)",
        "step(x - 1)",
        "floor(x)",
        "ceil(x)",
        "round(x)",
        "rect(x)",
    ] {
        let d = differentiate(&parse_expr(src), "x").unwrap();
        assert_eq!(d, Expr::Num(0.0), "expected 0 derivative for `{src}`");
    }

    // abs & ramp
    assert_deriv_matches("abs(2*x - 1)", &[-1.3, 1.7], &[], 1e-6, 1e-7);
    assert_deriv_matches("ramp(2*x - 1)", &[-1.3, 1.7], &[], 1e-6, 1e-7);

    // Standard and general normal_pdf, normal_cdf, normal_quantile
    assert_deriv_matches("normal_pdf(x)", &[-1.2, 0.0, 0.9], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_pdf(2*x - 1)", &[-0.4, 1.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(x)", &[-1.2, 0.0, 0.9], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(2*x - 1)", &[-0.4, 1.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_pdf(x, 1.5, 2.0)", &[-0.5, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_pdf(1.0, x, 2.0)", &[-0.5, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_pdf(1.0, 0.5, x)", &[0.8, 2.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_pdf(2*x, x, x + 1)", &[0.5, 1.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(x, 1.5, 2.0)", &[-0.5, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(1.0, x, 2.0)", &[-0.5, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(1.0, 0.5, x)", &[0.8, 2.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_cdf(2*x, x, x + 1)", &[0.5, 1.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("normal_quantile(x)", &[0.2, 0.75], &[], 1e-6, 1e-6);
    assert_deriv_matches("normal_quantile(x, 1.0, 2.0)", &[0.25, 0.8], &[], 1e-6, 1e-6);
}

#[test]
fn multi_argument_callmulti_derivatives() {
    // atan2 across quadrants
    assert_deriv_matches("atan2(x, 2)", &[-1.5, 1.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("atan2(2, x)", &[-1.5, 1.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("atan2(x^2 - 1, 2*x + 0.5)", &[-1.4, -0.6, 0.7, 2.1], &[], 1e-6, 1e-7);

    // hypot (2-arg and 3-arg)
    assert_deriv_matches("hypot(x, 3)", &[-2.1, 1.7], &[], 1e-6, 1e-7);
    assert_deriv_matches("hypot(2*x, x^2 + 1)", &[-1.2, 1.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("hypot(x, 2*x + 1, 3)", &[-1.5, 1.3], &[], 1e-6, 1e-7);

    // pow & root
    assert_deriv_matches("pow(x^2 + 1, 3)", &[-1.1, 1.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("pow(2, 3*x)", &[-0.5, 1.2], &[], 1e-6, 1e-7);
    assert_deriv_matches("pow(x + 1, x)", &[0.7, 2.1], &[], 1e-6, 1e-7);
    assert_deriv_matches("root(3, 2*x + 1)", &[-2.0, 1.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("root(x + 2, x^2 + 3)", &[0.8, 2.3], &[], 1e-6, 1e-7);

    // min / max (2-arg and 3-arg, tested away from tie points)
    assert_deriv_matches("min(x^2, 2*x + 1)", &[-1.0, 0.5, 3.0], &[], 1e-6, 1e-7);
    assert_deriv_matches("max(x^2, 2*x + 1)", &[-1.0, 0.5, 3.0], &[], 1e-6, 1e-7);
    assert_deriv_matches("min(x^2, 2*x, 1.5)", &[-0.5, 0.4, 1.1, 2.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("max(x^2, 2*x, 1.5)", &[-0.5, 0.4, 1.1, 2.5], &[], 1e-6, 1e-7);

    // clamp (below lo, interior, above hi)
    assert_deriv_matches("clamp(x^2, 1, 4)", &[0.5, 1.5, 2.5], &[], 1e-6, 1e-7);
    assert_deriv_matches("clamp(2*x, x - 1, x + 2)", &[-2.5, 0.5, 3.5], &[], 1e-6, 1e-7);

    // mod / bmod / div (away from integer jumps of a/b)
    assert_deriv_matches("mod(x^2 + 1, 3)", &[0.5, 1.8], &[], 1e-6, 1e-7);
    assert_deriv_matches("mod(5*x, x + 1)", &[0.6, 2.3], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"x^2 \bmod 3", &[0.7, 1.6], &[], 1e-6, 1e-7);
    assert_eq!(differentiate(&parse_expr("div(x^2, 3)"), "x").unwrap(), Expr::Num(0.0));

    // binomial
    assert_deriv_matches("binomial(x + 3, 2)", &[0.7, 2.4], &[], 1e-6, 1e-7);
    assert_deriv_matches("binomial(5.5, x)", &[1.3, 2.7], &[], 1e-6, 1e-7);
}

#[test]
fn big_operator_derivatives_sum_prod_and_leibniz_integral() {
    // Sum with constant bounds
    assert_deriv_matches(r"\sum_{k=1}^{4} \frac{x^k}{k}", &[-0.8, 1.3], &[], 1e-6, 1e-7);
    assert_deriv_matches(r"\sum_{k=1}^{3} \sin(k x)", &[0.4, 1.7], &[], 1e-6, 1e-7);
    // Sum with symbolic upper bound n (independent of x)
    assert_deriv_matches(r"\sum_{k=1}^{n} x^k", &[0.6, 1.4], &[("n", 5.0)], 1e-6, 1e-7);
    // Sum whose bounds depend on x must Err
    assert!(differentiate(&parse_expr(r"\sum_{k=1}^{x} k"), "x").is_err());
    // Shadowed summation index -> 0
    assert_eq!(
        differentiate(&parse_expr(r"\sum_{x=1}^{4} x^2"), "x").unwrap(),
        Expr::Num(0.0)
    );

    // Prod with small numeric bounds (including evaluation right at a zero x = -2!)
    assert_deriv_matches(r"\prod_{k=1}^{3} (x + k)", &[-2.0, 0.5, 1.8], &[], 1e-6, 1e-7);
    // Prod with larger numeric range (uses Π * Σ f'/f path)
    assert_deriv_matches(
        r"\prod_{k=1}^{11} (x + k / 10)",
        &[0.5, 1.4],
        &[],
        1e-6,
        1e-7,
    );
    // Prod with symbolic bound n (uses Π * Σ f'/f path)
    assert_deriv_matches(
        r"\prod_{k=1}^{n} (x + k)",
        &[0.7, 1.6],
        &[("n", 4.0)],
        1e-6,
        1e-7,
    );
    // Prod whose bounds depend on x must Err
    assert!(differentiate(&parse_expr(r"\prod_{k=1}^{x} k"), "x").is_err());

    // Leibniz integral rule:
    // 1. Variable upper bound
    assert_deriv_matches(r"\int_{0}^{x} \sin(t^2) \, \mathrm{d}t", &[0.6, 1.3], &[], 1e-5, 1e-5);
    // 2. Both bounds variable
    assert_deriv_matches(r"\int_{x}^{x^2} \exp(-t^2) \, \mathrm{d}t", &[0.5, 1.4], &[], 1e-5, 1e-5);
    // 3. Constant bounds, parameter inside integrand
    assert_deriv_matches(r"\int_{0}^{1} \sin(x t) \, \mathrm{d}t", &[0.7, 2.1], &[], 1e-5, 1e-5);
    // 4. Both variable bounds AND parameter inside integrand (full Leibniz rule)
    assert_deriv_matches(r"\int_{x}^{2x} \cos(x t) \, \mathrm{d}t", &[0.4, 0.9], &[], 1e-5, 1e-5);
    // 5. Shadowed dummy variable `x` inside integrand
    assert_deriv_matches(r"\int_{0}^{x} x^2 \, \mathrm{d}x", &[0.8, 2.3], &[], 1e-5, 1e-5);
}

#[test]
fn second_derivatives_higher_order_operator_and_steps_consistency() {
    // Second derivatives via differentiating twice AND via LaTeX round-trip
    for (src, points) in [
        ("asinh(x)", &[-1.2, 1.4][..]),
        ("cbrt(x)", &[-2.2, 2.5][..]),
        (r"\log_{2}(x)", &[1.5, 3.0][..]),
        ("gamma(x)", &[1.4, 2.6][..]),
        ("digamma(x)", &[1.3, 2.8][..]),
        ("bessel_j(0, x)", &[1.2, 2.9][..]),
        ("bessel_j(1, x)", &[1.2, 2.9][..]),
        ("airy_ai(x)", &[-1.8, 1.2][..]),
        ("airy_bi(x)", &[-1.8, 1.2][..]),
        ("lambertw(x)", &[0.6, 2.2][..]),
        ("elliptic_k(x)", &[-0.4, 0.45][..]),
        ("erf(x)", &[-0.7, 1.1][..]),
        ("normal_cdf(x)", &[-0.8, 0.9][..]),
        (r"\int_{0}^{x} \sin(x t) \, \mathrm{d}t", &[0.6, 1.2][..]),
    ] {
        let f = parse_expr(src);
        let d1 = differentiate(&f, "x").unwrap_or_else(|e| panic!("d1 failed for `{src}`: {e}"));
        let d1_latex = expr_to_latex(&d1);
        let d1_reparsed = parse_expr(&d1_latex);
        let d2 = differentiate(&d1_reparsed, "x")
            .unwrap_or_else(|e| panic!("d2 failed for `{src}` (d1=`{d1_latex}`): {e}"));

        let h = 1e-4;
        for &x in points {
            let analytic = eval_at(&d2, x, &[]);
            let numeric = central_diff(&d1, x, h, &[]);
            let tol = (1e-5 * numeric.abs().max(analytic.abs())).max(1e-6);
            assert!(
                (analytic - numeric).abs() <= tol,
                "2nd derivative mismatch for `{src}` at x={x}: analytic={analytic}, numeric={numeric}, d1=`{d1_latex}`, d2=`{}`",
                expr_to_latex(&d2)
            );
        }
    }

    // Higher-order `\frac{d^2}{dx^2}` and `\frac{\mathrm{d}^2}{\mathrm{d}x^2}` paths
    for src in [
        r"\frac{d^2}{dx^2}(x^4)",
        r"\frac{\mathrm{d}^2}{\mathrm{d}x^2}(x^4)",
    ] {
        let e = parse_expr(src);
        assert!((eval_at(&e, 2.0, &[]) - 48.0).abs() < 1e-12, "{src}");
    }
    let d2_ai = parse_expr(r"\frac{d^2}{dx^2}(\operatorname{Ai}(x))");
    for &x in &[-1.7, 0.8, 2.1] {
        // Airy ODE: Ai''(x) = x * Ai(x)
        let lhs = eval_at(&d2_ai, x, &[]);
        let rhs = x * special::airy_ai(x).unwrap();
        assert!((lhs - rhs).abs() < 1e-12 * rhs.abs().max(1.0));
    }

    // Step-by-step differentiation must stay consistent with `differentiate`
    for (src, x) in [
        ("asinh(2*x)", 0.9),
        (r"\log_{2}(x)", 2.5),
        ("gamma(x)", 2.3),
        ("bessel_j(1, x)", 1.7),
        ("atan2(x, 2)", 1.1),
        (r"\sum_{k=1}^{3} x^k", 1.4),
        (r"\int_{0}^{x} \sin(t^2) \, \mathrm{d}t", 0.9),
    ] {
        let e = parse_expr(src);
        let direct = eval_at(&differentiate(&e, "x").unwrap(), x, &[]);
        let sol = differentiate_steps(&e, "x").unwrap();
        assert!(!sol.steps.is_empty());
        let stepped = eval_at(&parse_expr(&sol.result_latex), x, &[]);
        assert!(
            (direct - stepped).abs() < 1e-11 * direct.abs().max(1.0),
            "steps mismatch for `{src}`: direct={direct}, stepped={stepped}, latex=`{}`",
            sol.result_latex
        );
    }
}
