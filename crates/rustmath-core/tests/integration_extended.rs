use rustmath_core::*;
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI};

fn parse_expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("Failed to parse `{src}`: {e}"))
}

fn eval_at(expr: &Expr, x: f64) -> f64 {
    let mut vars = HashMap::new();
    vars.insert("x".to_string(), x);
    eval(expr, &vars)
        .unwrap_or_else(|e| panic!("Failed to eval `{}` at x={x}: {e}", expr_to_latex(expr)))
}

/// Integrate `src` symbolically w.r.t. `x`, verify:
/// 1. `expr_to_latex(&anti)` parses back and evaluates to the same value at every probe point (round-trip!),
/// 2. `d/dx(anti)` (both symbolic derivative AND central finite difference) equals `integrand` at every probe point!
fn assert_integrates_and_matches(src: &str, points: &[f64]) {
    let integrand = parse_expr(src);
    let anti = symbolic_integrate(&integrand, "x")
        .unwrap_or_else(|e| panic!("symbolic_integrate failed for `{src}`: {e}"));
    let latex = expr_to_latex(&anti);
    assert!(!latex.is_empty(), "empty LaTeX for integral of `{src}`");
    let reparsed = parse_expr(&latex);

    let sym_deriv = differentiate(&anti, "x")
        .unwrap_or_else(|e| panic!("differentiate(anti) failed for `{src}` (anti=`{latex}`): {e}"));

    for &x in points {
        let target = eval_at(&integrand, x);
        let anti_v = eval_at(&anti, x);
        let rt_v = eval_at(&reparsed, x);
        let rt_tol = 1e-10 * anti_v.abs().max(1.0);
        assert!(
            (anti_v - rt_v).abs() <= rt_tol,
            "`{src}` LaTeX round-trip mismatch at x={x}: anti={anti_v}, roundtrip={rt_v}, latex=`{latex}`"
        );

        let d_sym = eval_at(&sym_deriv, x);
        let tol_sym = 1e-6 * (1.0 + target.abs().max(d_sym.abs()));
        assert!(
            (d_sym - target).abs() <= tol_sym,
            "`{src}` symbolic d/dx mismatch at x={x}: d/dx={d_sym}, integrand={target}, diff={:.3e}, anti=`{latex}`",
            (d_sym - target).abs()
        );

        // Also check numerical central difference of reparsed LaTeX!
        let h = 1e-6 * x.abs().max(1.0);
        let d_num = (eval_at(&reparsed, x + h) - eval_at(&reparsed, x - h)) / (2.0 * h);
        let tol_num = 1e-4 * (1.0 + target.abs().max(d_num.abs()));
        assert!(
            (d_num - target).abs() <= tol_num,
            "`{src}` numeric central-diff mismatch at x={x}: d_num={d_num}, integrand={target}, diff={:.3e}, anti=`{latex}`",
            (d_num - target).abs()
        );
    }
}

#[test]
fn stage1_elementary_and_linear_table_integrals() {
    // Reciprocal trig & basic trig with linear args (10 cases)
    assert_integrates_and_matches("cot(x)", &[0.5, 1.2, 2.3]);
    assert_integrates_and_matches("cot(2*x + 1)", &[0.3, 0.8]);
    assert_integrates_and_matches("sec(x)", &[-0.8, 0.4, 1.1]);
    assert_integrates_and_matches("csc(x)", &[0.5, 1.3, 2.2]);
    assert_integrates_and_matches("sec(3*x - 1)^2", &[0.2, 0.6]);
    assert_integrates_and_matches("csc(2*x)^2", &[0.3, 0.9]);
    assert_integrates_and_matches("sec(x)*tan(x)", &[-0.6, 0.7, 1.1]);
    assert_integrates_and_matches("csc(x)*cot(x)", &[0.6, 1.3, 2.4]);
    assert_integrates_and_matches("tan(3*x + 2)", &[-0.3, 0.1, 0.4]);
    assert_integrates_and_matches(r"\frac{1}{\cos(2x)^2}", &[-0.4, 0.3, 0.5]);

    // Hyperbolic & reciprocal hyperbolic with linear args (8 cases)
    assert_integrates_and_matches("tanh(x)", &[-1.5, 0.4, 2.1]);
    assert_integrates_and_matches("tanh(2*x - 1)", &[-0.5, 0.8, 1.6]);
    assert_integrates_and_matches("coth(x)", &[-1.8, 0.7, 2.2]);
    assert_integrates_and_matches("sech(x)", &[-1.3, 0.5, 1.9]);
    assert_integrates_and_matches("csch(x)", &[-1.6, 0.6, 2.1]);
    assert_integrates_and_matches("sech(2*x)^2", &[-0.8, 0.4, 1.2]);
    assert_integrates_and_matches("csch(x)^2", &[-1.5, 0.8, 2.0]);
    assert_integrates_and_matches("sech(x)*tanh(x)", &[-1.1, 0.6, 1.7]);

    // Inverse trig (6 cases — test negative domain for arcsec/arccsc too!)
    assert_integrates_and_matches("arcsin(x)", &[-0.6, 0.2, 0.75]);
    assert_integrates_and_matches("arccos(2*x - 0.5)", &[-0.1, 0.3, 0.6]);
    assert_integrates_and_matches("arctan(x)", &[-2.1, 0.5, 1.8]);
    assert_integrates_and_matches("arccot(x)", &[-1.7, 0.6, 2.4]);
    assert_integrates_and_matches("arcsec(x)", &[-3.2, -1.5, 1.6, 3.4]);
    assert_integrates_and_matches("arccsc(x)", &[-2.8, -1.4, 1.5, 2.9]);

    // Inverse hyperbolic (6 cases — test negative domain for acsch too!)
    assert_integrates_and_matches("asinh(x)", &[-1.8, 0.4, 2.3]);
    assert_integrates_and_matches("acosh(x)", &[1.4, 2.7, 4.1]);
    assert_integrates_and_matches("atanh(x)", &[-0.6, 0.2, 0.7]);
    assert_integrates_and_matches("acoth(x)", &[-2.5, 1.6, 3.1]);
    assert_integrates_and_matches("asech(x)", &[0.2, 0.55, 0.85]);
    assert_integrates_and_matches("acsch(x)", &[-2.3, -0.7, 0.8, 2.5]);

    // Logarithms (ln, log10, log2, arbitrary base), exponentials a^x, abs/|x|, sign, heaviside, erf (10 cases)
    assert_integrates_and_matches("ln(3*x + 2)", &[0.5, 1.7, 3.2]);
    assert_integrates_and_matches(r"\log_{2}(x)", &[0.7, 2.3, 5.1]);
    assert_integrates_and_matches(r"\log_{5}(2x + 1)", &[0.5, 1.8, 4.0]);
    assert_integrates_and_matches("2^x", &[-1.2, 0.5, 2.4]);
    assert_integrates_and_matches("3^(2*x - 1)", &[-0.7, 0.4, 1.5]);
    assert_integrates_and_matches("|x|", &[-2.3, -0.5, 0.7, 2.8]);
    assert_integrates_and_matches("|2*x - 3|", &[-1.1, 0.5, 2.4, 4.1]);
    assert_integrates_and_matches("sign(x)", &[-2.2, -0.4, 0.6, 3.1]);
    assert_integrates_and_matches("heaviside(2*x - 1)", &[-1.3, 0.1, 0.9, 2.5]);
    assert_integrates_and_matches("erf(x)", &[-1.2, 0.3, 1.4]);
}

#[test]
fn stage2_u_substitution_integrals() {
    // 10 diverse u-substitution integrands
    assert_integrates_and_matches("1/(x*ln(x))", &[1.5, 2.7, 5.4]);
    assert_integrates_and_matches("x*e^(x^2)", &[-1.1, 0.4, 1.3]);
    assert_integrates_and_matches("sin(x)*cos(x)", &[-1.2, 0.5, 1.9]);
    assert_integrates_and_matches("cos(x)/(1 + sin(x)^2)", &[-1.1, 0.4, 1.3]);
    assert_integrates_and_matches("e^x/(1 + e^(2*x))", &[-1.2, 0.3, 1.1]);
    assert_integrates_and_matches("ln(x)/x", &[0.5, 1.8, 4.2]);
    assert_integrates_and_matches("(2*x + 3)/(x^2 + 3*x + 5)", &[-2.1, 0.4, 1.9]);
    assert_integrates_and_matches("tan(x)*sec(x)^2", &[-0.7, 0.4, 0.9]);
    assert_integrates_and_matches("1/(1 + e^x)", &[-1.5, 0.3, 1.8]);
    assert_integrates_and_matches("cos(sqrt(x))/sqrt(x)", &[0.4, 1.7, 3.5]);
}

#[test]
fn stage3_integration_by_parts_liate_and_cyclic() {
    // 12 IBP integrands (including x*e^x which previously failed!)
    assert_integrates_and_matches("x*e^x", &[-1.3, 0.5, 1.8]);
    assert_integrates_and_matches("x^2*e^(2*x)", &[-0.8, 0.4, 1.1]);
    assert_integrates_and_matches("x^3*e^(-x)", &[-0.6, 0.7, 2.2]);
    assert_integrates_and_matches("x^2*sin(x)", &[-1.5, 0.6, 2.3]);
    assert_integrates_and_matches("x*cos(3*x)", &[-1.1, 0.5, 1.7]);
    assert_integrates_and_matches("x^2*ln(x)", &[0.4, 1.6, 3.5]);
    assert_integrates_and_matches("x*arctan(x)", &[-1.8, 0.5, 2.1]);
    assert_integrates_and_matches("x^2*arctan(x)", &[-1.4, 0.6, 1.9]);
    assert_integrates_and_matches("ln(x)^2", &[0.5, 1.7, 3.8]);
    assert_integrates_and_matches("ln(x)^3", &[0.6, 2.1, 4.0]);
    assert_integrates_and_matches("e^(2*x)*sin(3*x)", &[-0.7, 0.4, 1.2]);
    assert_integrates_and_matches("e^(-x)*cos(2*x)", &[-0.9, 0.5, 1.6]);
    assert_integrates_and_matches("sin(ln(x))", &[0.5, 1.8, 4.2]);
    assert_integrates_and_matches("cos(ln(x))", &[0.6, 2.3, 5.1]);
    assert_integrates_and_matches("x*arcsin(x)", &[-0.6, 0.25, 0.7]);
}

#[test]
fn stage4_trig_and_hyperbolic_powers_and_products() {
    // 11 trig/hyperbolic power and product-to-sum integrands
    assert_integrates_and_matches("sin(x)^3", &[-1.2, 0.5, 2.1]);
    assert_integrates_and_matches("sin(x)^2*cos(x)^2", &[-1.1, 0.6, 1.8]);
    assert_integrates_and_matches("sin(x)^3*cos(x)^2", &[-0.9, 0.7, 2.2]);
    assert_integrates_and_matches("cos(x)^4", &[-1.3, 0.5, 1.9]);
    assert_integrates_and_matches("tan(x)^3", &[-0.8, 0.4, 0.9]);
    assert_integrates_and_matches("tan(x)^4", &[-0.6, 0.35, 0.75]);
    assert_integrates_and_matches("sec(x)^3", &[-0.7, 0.4, 0.9]);
    assert_integrates_and_matches("sec(x)^4", &[-0.6, 0.35, 0.8]);
    assert_integrates_and_matches("sin(2*x)*cos(3*x)", &[-1.3, 0.5, 1.7]);
    assert_integrates_and_matches("sin(3*x)*sin(5*x)", &[-0.9, 0.4, 1.2]);
    assert_integrates_and_matches("cos(2*x)*cos(4*x)", &[-1.1, 0.6, 1.5]);
    assert_integrates_and_matches("sinh(x)^2*cosh(x)^3", &[-0.9, 0.4, 1.1]);
}

#[test]
fn stage5_rational_functions_partial_fractions() {
    // 10 rational integrands: long division, linear, repeated, irreducible quadratics, biquadratic, degree-4
    assert_integrates_and_matches("(x^3 + 2*x + 1)/(x^2 + 1)", &[-2.1, 0.4, 1.8]);
    assert_integrates_and_matches("1/(x^2 - 4)", &[-3.2, -0.5, 0.7, 3.5]);
    assert_integrates_and_matches("1/(x^2 - 2)", &[-2.5, 0.3, 2.4]);
    assert_integrates_and_matches("(2*x + 3)/(x^2 + 2*x + 5)", &[-2.2, 0.4, 1.9]);
    assert_integrates_and_matches("1/((x - 1)^2*(x + 2))", &[-3.1, -0.4, 0.4, 2.3]);
    assert_integrates_and_matches("1/((x^2 + 1)*(x^2 + 4))", &[-2.1, 0.5, 1.8]);
    assert_integrates_and_matches("1/(x^3 + 1)", &[-2.3, 0.2, 1.7]);
    assert_integrates_and_matches("1/(x^4 + 1)", &[-1.8, 0.4, 2.1]);
    assert_integrates_and_matches("(x^2 + 1)/((x - 1)*(x^2 + 2*x + 2))", &[-2.1, 0.2, 2.4]);
    assert_integrates_and_matches("1/(x^2 + 2*x + 2)^2", &[-2.3, 0.3, 1.7]);
}

#[test]
fn stage6_algebraic_radical_and_euler_substitutions() {
    // 12 radical integrands: quadratic closed forms, x*sqrt(...), completing the square, linear sqrt sub, Euler sub
    assert_integrates_and_matches("sqrt(9 - x^2)", &[-2.1, 0.4, 2.3]);
    assert_integrates_and_matches("sqrt(x^2 + 4)", &[-2.5, 0.6, 2.9]);
    assert_integrates_and_matches("sqrt(x^2 - 4)", &[-3.7, -2.5, 2.6, 4.1]);
    assert_integrates_and_matches("1/sqrt(4 - x^2)", &[-1.4, 0.3, 1.5]);
    assert_integrates_and_matches("1/sqrt(x^2 + 9)", &[-2.4, 0.7, 3.1]);
    assert_integrates_and_matches("1/sqrt(x^2 - 1)", &[-3.2, -1.5, 1.6, 3.4]);
    assert_integrates_and_matches("x*sqrt(x^2 + 4)", &[-1.8, 0.5, 2.2]);
    assert_integrates_and_matches("1/sqrt(x^2 + 2*x + 5)", &[-2.5, 0.4, 2.1]);
    assert_integrates_and_matches("sqrt(5 + 4*x - x^2)", &[-0.5, 1.3, 3.8]);
    assert_integrates_and_matches("x/sqrt(2*x + 1)", &[0.4, 1.7, 4.2]);
    assert_integrates_and_matches("1/(1 + sqrt(x))", &[0.4, 1.6, 4.5]);
    assert_integrates_and_matches("1/(x*sqrt(x^2 + 1))", &[-2.1, -0.6, 0.7, 2.4]);
    assert_integrates_and_matches("1/((x + 1)*sqrt(x^2 + 1))", &[-2.5, -0.3, 0.8, 2.2]);
}

#[test]
fn stage7_non_elementary_special_functions_and_roundtrip() {
    // Direct accuracy check for new erfi evaluator
    assert!((special::erfi(0.0).unwrap() - 0.0).abs() < 1e-15);
    assert!((special::erfi(1.0).unwrap() - 1.650_425_758_797_542_8).abs() < 1e-13);
    assert!((special::erfi(-1.0).unwrap() + 1.650_425_758_797_542_8).abs() < 1e-13);
    assert!((special::erfi(2.0).unwrap() - 18.564_802_414_575_552).abs() < 1e-12);
    // Continuity across x = 7 boundary (Taylor vs asymptotic)
    let below = special::erfi(6.999999).unwrap();
    let above = special::erfi(7.000001).unwrap();
    let mid_deriv = (2.0 / PI.sqrt()) * (49.0_f64).exp();
    assert!(((above - below) / 2e-6 - mid_deriv).abs() < 1e-5 * mid_deriv);

    // Special function integrals with full LaTeX round-trip & differentiation verification (9 cases)
    assert_integrates_and_matches("e^(-x^2)", &[-1.3, 0.4, 1.7]);
    assert_integrates_and_matches("e^(-(2*x + 1)^2)", &[-1.1, -0.2, 0.6]);
    assert_integrates_and_matches("e^(x^2)", &[-1.2, 0.3, 1.1]);
    assert_integrates_and_matches("e^(3*x^2)", &[-0.8, 0.25, 0.7]);
    assert_integrates_and_matches("sin(x)/x", &[-2.3, 0.7, 3.1]);
    assert_integrates_and_matches("cos(x)/x", &[-2.5, 0.8, 3.4]);
    assert_integrates_and_matches("e^x/x", &[-1.8, 0.6, 2.1]);
    assert_integrates_and_matches("1/ln(x)", &[0.4, 2.2, 4.8]);
    assert_integrates_and_matches("sin(x^2)", &[-1.4, 0.6, 1.9]);
    assert_integrates_and_matches("cos(x^2)", &[-1.4, 0.6, 1.9]);
}

#[test]
fn stage8_definite_and_improper_integrals_and_continuity() {
    let empty = HashMap::new();

    // Exact improper integrals via LaTeX eval AND definite_integrate API
    let int_exp = parse_expr(r"\int_0^{\infty} e^{-x} dx");
    let v_exp = eval(&int_exp, &empty).unwrap();
    assert!((v_exp - 1.0).abs() < 1e-10, "∫_0^∞ e^(-x) dx = {v_exp}");

    let int_gauss = parse_expr(r"\int_{-\infty}^{\infty} e^{-x^2} dx");
    let v_gauss = eval(&int_gauss, &empty).unwrap();
    assert!(
        (v_gauss - PI.sqrt()).abs() < 1e-10,
        "∫_-∞^∞ e^(-x^2) dx = {v_gauss}, expected {}",
        PI.sqrt()
    );

    let int_sing = parse_expr(r"\int_0^1 \frac{1}{\sqrt{x}} dx");
    let v_sing = eval(&int_sing, &empty).unwrap();
    assert!((v_sing - 2.0).abs() < 1e-10, "∫_0^1 1/sqrt(x) dx = {v_sing}");

    // Pure numeric improper integrals (no elementary antiderivative):
    // ∫_0^∞ e^(-x)/sqrt(x) dx = sqrt(pi) (endpoint singularity at 0 AND infinite upper bound!)
    let gamma_half = parse_expr("exp(-x)/sqrt(x)");
    let (v_gh, _) = definite_integrate(&gamma_half, "x", 0.0, f64::INFINITY, &empty).unwrap();
    assert!(
        (v_gh - PI.sqrt()).abs() < 1e-7,
        "∫_0^∞ e^(-x)/sqrt(x) dx = {v_gh}, expected {}",
        PI.sqrt()
    );

    // ∫_0^1 ln(x)/sqrt(x) dx = -4 (singularity at 0)
    let ln_sqrt = parse_expr("ln(x)/sqrt(x)");
    let (v_ls, _) = definite_integrate(&ln_sqrt, "x", 0.0, 1.0, &empty).unwrap();
    assert!((v_ls + 4.0).abs() < 1e-8, "∫_0^1 ln(x)/sqrt(x) dx = {v_ls}");

    // ∫_-∞^∞ 1/(1 + x^2) dx = pi
    let lorentz = parse_expr("1/(1 + x^2)");
    let (v_lor, _) = definite_integrate(&lorentz, "x", f64::NEG_INFINITY, f64::INFINITY, &empty).unwrap();
    assert!((v_lor - PI).abs() < 1e-10, "∫_-∞^∞ 1/(1+x^2) dx = {v_lor}");

    // ∫_0^1 1/sqrt(1 - x^2) dx = pi/2 (singularity at upper endpoint 1)
    let arcsin_def = parse_expr("1/sqrt(1 - x^2)");
    let (v_as, _) = definite_integrate(&arcsin_def, "x", 0.0, 1.0, &empty).unwrap();
    assert!((v_as - FRAC_PI_2).abs() < 1e-10, "∫_0^1 1/sqrt(1-x^2) dx = {v_as}");

    // Continuity guard: ∫_-1^1 1/x^2 dx MUST NOT return naive FTC (-2); it diverges -> Err!
    let pole_int = parse_expr("1/x^2");
    assert!(
        definite_integrate(&pole_int, "x", -1.0, 1.0, &empty).is_err(),
        "divergent integral ∫_-1^1 1/x^2 dx must return Err"
    );

    // Divergent improper integral ∫_1^∞ 1/x dx -> Err!
    let harmonic = parse_expr("1/x");
    assert!(
        definite_integrate(&harmonic, "x", 1.0, f64::INFINITY, &empty).is_err(),
        "divergent integral ∫_1^∞ 1/x dx must return Err"
    );

    // Branch-cut safety: ∫_0^{2*pi} 1/(2 + cos(x)) dx = 2*pi/sqrt(3)
    // (naive Weierstrass FTC gives 0 because tan(x/2) jumps at x = pi!)
    let periodic = parse_expr("1/(2 + cos(x))");
    let (v_per, _) = definite_integrate(&periodic, "x", 0.0, 2.0 * PI, &empty).unwrap();
    let expected_per = 2.0 * PI / 3.0_f64.sqrt();
    assert!(
        (v_per - expected_per).abs() < 1e-8,
        "∫_0^(2pi) 1/(2+cos x) dx = {v_per}, expected {expected_per}"
    );
}

#[test]
fn stage9_and_10_abs_parsing_non_integrable_and_steps() {
    // Plain |x| and LaTeX |x| parsing in both plain-text and LaTeX paths
    for src in ["|x|", "2*|x| + 1", r"|x| + \sin(x)", r"\frac{|x|}{x^2 + 1}"] {
        let e = parse_expr(src);
        let v = eval_at(&e, -2.0);
        assert!(v.is_finite(), "failed to eval `{src}`");
    }

    // Non-elementary / unsupported integrand must cleanly return Err (never wrong antiderivative!)
    assert!(symbolic_integrate(&parse_expr("sin(exp(x^2))"), "x").is_err());

    // Step-by-step integration records method used and produces valid LaTeX
    let sol_ibp = integrate_steps(&parse_expr("x*e^x"), "x").unwrap();
    assert!(sol_ibp.steps.len() >= 3);
    assert!(sol_ibp.result_latex.ends_with("+ C"));
    assert!(sol_ibp.steps.iter().any(|s| s.rule.contains("Kısmi integrasyon")));

    let sol_pf = integrate_steps(&parse_expr("1/(x^2 - 1)"), "x").unwrap();
    assert!(sol_pf.steps.iter().any(|s| s.rule.contains("Rasyonel") || s.rule.contains("basit kesirler")));

    let sol_usub = integrate_steps(&parse_expr("1/(x*ln(x))"), "x").unwrap();
    assert!(sol_usub.steps.iter().any(|s| s.rule.contains("Değişken değiştirme")));
}

#[test]
fn wp3_review_followups_ibp_parser_exact_limits_and_readability() {
    let empty = HashMap::new();

    // 0a: Extended IBP & u-sub integrands
    assert_integrates_and_matches(r"\frac{\ln x}{x^2}", &[0.4, 1.7, 3.8]);
    assert_integrates_and_matches(r"\frac{\ln x}{x^3}", &[0.5, 1.5, 3.2]);
    assert_integrates_and_matches(r"\frac{\ln x}{\sqrt{x}}", &[0.4, 1.8, 4.1]);
    assert_integrates_and_matches(r"x^{-3/2} \ln(x)", &[0.5, 1.9, 3.7]);
    assert_integrates_and_matches(r"\ln(x^2+1)", &[-2.1, 0.4, 1.8]);
    assert_integrates_and_matches(r"x^2 e^{-x^2}", &[-1.3, 0.4, 1.6]);
    assert_integrates_and_matches(r"x^4 e^{-2 x^2}", &[-1.1, 0.35, 1.2]);
    assert_integrates_and_matches(r"x 2^x", &[-1.1, 0.5, 2.3]);
    assert_integrates_and_matches(r"x^2 2^x", &[-0.9, 0.6, 1.9]);
    assert_integrates_and_matches(r"x^3 3^x", &[-0.7, 0.4, 1.3]);
    assert_integrates_and_matches(r"\ln(x)^2 / x", &[0.5, 1.8, 4.3]);
    assert_integrates_and_matches(r"\arctan(x)/x^2", &[-2.1, -0.6, 0.7, 2.4]);

    // Symbolic base `x^2 * a^x`
    let x2_ax = parse_expr("x^2 * a^x");
    let anti_ax = symbolic_integrate(&x2_ax, "x").unwrap();
    let d_ax = differentiate(&anti_ax, "x").unwrap();
    for (a_val, x_val) in [(2.0, 1.3), (3.5, -0.7), (5.0, 0.9)] {
        let env = HashMap::from([("a".into(), a_val), ("x".into(), x_val)]);
        let got = eval(&d_ax, &env).unwrap();
        let want = eval(&x2_ax, &env).unwrap();
        assert!((got - want).abs() < 1e-7 * (1.0 + want.abs()));
    }

    // 0b: Parser bug `x 2^x` and `y 2^x` in both plain and LaTeX parsers
    let env_xy = HashMap::from([("x".into(), 1.0), ("y".into(), 3.0)]);
    let plain_x = mathlist_to_expr(&parse_datenburg_formula("x 2^x")).unwrap();
    assert!((eval(&plain_x, &env_xy).unwrap() - 2.0).abs() < 1e-12);
    let latex_x = mathlist_to_expr(&parse_latex("x 2^x")).unwrap();
    assert!((eval(&latex_x, &env_xy).unwrap() - 2.0).abs() < 1e-12);
    let plain_y = mathlist_to_expr(&parse_datenburg_formula("y 2^x")).unwrap();
    assert!((eval(&plain_y, &env_xy).unwrap() - 6.0).abs() < 1e-12);
    let latex_y = mathlist_to_expr(&parse_latex("y 2^x")).unwrap();
    assert!((eval(&latex_y, &env_xy).unwrap() - 6.0).abs() < 1e-12);
    // LaTeX-style digit concatenation `3 2^x` -> `32^x`
    let latex_32 = mathlist_to_expr(&parse_latex("3 2^x")).unwrap();
    assert!((eval(&latex_32, &env_xy).unwrap() - 32.0).abs() < 1e-12);

    // 0c: Exact symbolic coefficients for 1/(x^4 + 1) — NO long float-derived rationals!
    let anti_x4 = symbolic_integrate(&parse_expr(r"\frac{1}{x^4+1}"), "x").unwrap();
    let latex_x4 = expr_to_latex(&anti_x4);
    assert!(
        latex_x4.contains(r"\frac{\sqrt{2}}{8}"),
        "Expected exact \\frac{{\\sqrt{{2}}}}{{8}} in integral of 1/(x^4+1), got: {latex_x4}"
    );
    assert!(
        !latex_x4.contains("4419417382415921") && !latex_x4.contains("25000000000000000"),
        "Must not emit long float-derived rationals: {latex_x4}"
    );
    assert_integrates_and_matches(r"\frac{1}{x^4+1}", &[-2.1, -0.5, 0.4, 1.9]);
    assert_integrates_and_matches(r"\frac{x^2}{x^4+1}", &[-1.7, 0.3, 1.5]);
    assert_integrates_and_matches(r"\frac{1}{x^4-2}", &[-2.3, -0.5, 0.4, 2.2]);

    // Also verify irreducible degree-5 (Aberth fallback) does not produce 17-digit rational fractions
    let anti_x5 = symbolic_integrate(&parse_expr("1/(x^5 + x + 1)"), "x").unwrap();
    let latex_x5 = expr_to_latex(&anti_x5);
    assert!(
        !latex_x5.contains("10000000000000000"),
        "Aberth fallback must not emit 17-digit decimal rationals: {latex_x5}"
    );

    // 0d: Exact one-sided endpoint limit for ∫_0^1 ln(x) dx = -1
    let int_ln = parse_expr(r"\int_0^1 \ln x \, dx");
    let v_ln = eval(&int_ln, &empty).unwrap();
    assert_eq!(v_ln, -1.0, "∫_0^1 ln(x) dx must be exact -1, got {v_ln}");

    // 0e: Readability checks
    let sin_neg2x = symbolic_integrate(&parse_expr(r"\sin(-2x)"), "x").unwrap();
    assert_eq!(expr_to_latex(&sin_neg2x), r"\frac{\cos\left(2x\right)}{2}");

    let rat_sqrt2 = simplify(&parse_expr(r"\frac{2}{2\sqrt{2}}"));
    assert_eq!(expr_to_latex(&rat_sqrt2), r"\frac{\sqrt{2}}{2}");

    // sqrt(x)^2 stays unchanged without x >= 0, simplifies to x with NonNegative(x)
    let sq_raw = parse_expr(r"\sqrt{x}^2");
    assert!(expr_to_latex(&simplify(&sq_raw)).contains(r"\sqrt{x}"));
    let mut nonneg_ctx = AssumptionContext::new();
    nonneg_ctx.assume("x", Assumption::NonNegative);
    assert_eq!(expr_to_latex(&simplify_with_assumptions(&sq_raw, &nonneg_ctx)), "x");

    let ln_ratio = simplify(&parse_expr(r"\ln|\frac{2x}{2x+2}|"));
    assert_eq!(expr_to_latex(&ln_ratio), r"\ln\left(\left|\frac{x}{x + 1}\right|\right)");

    let anti_2exp = symbolic_integrate(&parse_expr(r"2\exp(x) + 1 - 1"), "x").unwrap();
    assert_eq!(expr_to_latex(&anti_2exp), r"2e^{x}");
}

#[test]
fn affine_cardinal_sine_and_shifted_log() {
    for name in ["sinc", "log1p"] {
        assert_integrates_and_matches(&format!(r"\operatorname{{{name}}}(2x+1)"), &[0.1,0.4,1.0]);
    }
}
