use std::collections::HashMap;

use rustmath_core::ode::{dsolve, dsolve_latex, dsolve_linear_system, parse_ic, OdeSolution};
use rustmath_core::{
    differentiate, eval, mathlist_to_expr, parse_auto, parse_latex, simplify, Expr, Matrix,
};

fn eval_rhs(sol: &OdeSolution, var: &str, x: f64, consts: &[(&str, f64)]) -> f64 {
    let rhs = sol.rhs().expect("expected explicit ODE solution");
    let mut env = HashMap::new();
    env.insert(var.to_string(), x);
    for &(k, v) in consts {
        env.insert(k.to_string(), v);
    }
    eval(rhs, &env).unwrap_or_else(|e| panic!("eval failed at {var}={x} on {}: {e}", sol.to_latex()))
}

/// Independent verification by symbolic differentiation and direct ODE substitution.
fn verify_by_substitution(
    eq_latex: &str,
    sol: &OdeSolution,
    func: &str,
    var: &str,
    order: usize,
    sample_xs: &[f64],
) {
    let eq_expr = mathlist_to_expr(&parse_auto(eq_latex)).unwrap();
    let residual = match eq_expr {
        Expr::Equation(l, r) => Expr::Sub(l, r),
        other => other,
    };

    if sol.is_implicit {
        let Expr::Equation(pot, _) = &sol.solution else {
            panic!("implicit solution must be Equation");
        };
        let fx = differentiate(pot, var).unwrap();
        let fy = differentiate(pot, func).unwrap();
        let mut checked = 0usize;
        for &x in sample_xs {
            for &y in &[0.9, 1.7] {
                let mut env = HashMap::from([(var.to_string(), x), (func.to_string(), y)]);
                let (Ok(vx), Ok(vy)) = (eval(&fx, &env), eval(&fy, &env)) else {
                    continue;
                };
                if vy.abs() < 1e-6 {
                    continue;
                }
                let yp = -vx / vy;
                env.insert(format!("{func}'"), yp);
                let res = eval(&residual, &env).unwrap();
                let scale = 1.0 + x.abs() + y.abs() + yp.abs();
                assert!(
                    res.abs() < 1e-6 * scale,
                    "implicit residual {res} too large for `{eq_latex}` -> `{}` at ({x}, {y})",
                    sol.to_latex()
                );
                checked += 1;
            }
        }
        assert!(checked >= 2, "too few valid implicit check points for `{eq_latex}`");
        return;
    }

    let rhs = sol.rhs().expect("explicit solution should have rhs");
    let mut derivs = vec![rhs.clone()];
    for _ in 0..order {
        derivs.push(simplify(&differentiate(derivs.last().unwrap(), var).unwrap()));
    }

    let const_assignments: Vec<HashMap<String, f64>> = if sol.constants.is_empty() {
        vec![HashMap::new()]
    } else {
        vec![
            sol.constants
                .iter()
                .enumerate()
                .map(|(i, c)| (c.clone(), 5.0 + 0.31 * (i as f64)))
                .collect(),
            sol.constants
                .iter()
                .enumerate()
                .map(|(i, c)| (c.clone(), 12.0 - 0.27 * (i as f64)))
                .collect(),
        ]
    };

    let deriv_name = |k: usize| match k {
        0 => func.to_string(),
        1 => format!("{func}'"),
        2 => format!("{func}''"),
        3 => format!("{func}'''"),
        n => format!("{func}^{{({n})}}"),
    };

    for c_map in &const_assignments {
        for &x in sample_xs {
            let mut env = c_map.clone();
            env.insert(var.to_string(), x);

            let mut ode_env = HashMap::new();
            ode_env.insert(var.to_string(), x);
            let mut scale = 1.0_f64;
            for (k, d) in derivs.iter().enumerate() {
                let v = eval(d, &env).unwrap_or_else(|e| {
                    panic!(
                        "derivative {k} eval failed at {var}={x} for `{eq_latex}` -> `{}`: {e}",
                        sol.to_latex()
                    )
                });
                scale = scale.max(v.abs());
                ode_env.insert(deriv_name(k), v);
            }
            let res = eval(&residual, &ode_env).unwrap();
            assert!(
                res.abs() < 1e-6 * scale,
                "ODE residual {res} too large at {var}={x} for `{eq_latex}` -> `{}` (method: {})",
                sol.to_latex(),
                sol.method
            );
        }
    }
}

fn assert_close(got: f64, expected: f64, tol: f64, ctx: &str) {
    assert!(
        (got - expected).abs() <= tol * (1.0 + expected.abs()),
        "{ctx}: got {got}, expected {expected} (diff = {})",
        (got - expected).abs()
    );
}

// ============================================================================
// 1. First-Order Separable ODEs
// ============================================================================

#[test]
fn ode_01_separable_leibniz_gaussian() {
    let sol = dsolve_latex(r"\frac{dy}{dx} = x y", None, None, &[(0.0, 0, 2.0)]).unwrap();
    verify_by_substitution(r"\frac{dy}{dx} = x y", &sol, "y", "x", 1, &[-1.0, 0.0, 0.5, 1.2]);
    assert!(sol.constants.is_empty());
    for x in [-1.0_f64, 0.0, 0.7, 1.5] {
        assert_close(eval_rhs(&sol, "x", x, &[]), 2.0 * (0.5 * x * x).exp(), 1e-9, "gaussian");
    }
}

#[test]
fn ode_02_separable_riccati_square() {
    let sol = dsolve_latex("y' = y^2", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    verify_by_substitution("y' = y^2", &sol, "y", "x", 1, &[-1.5, -0.5, 0.0, 0.4, 0.8]);
    for x in [-1.0_f64, 0.0, 0.5] {
        assert_close(eval_rhs(&sol, "x", x, &[]), 1.0 / (1.0 - x), 1e-9, "y'=y^2");
    }
}

#[test]
fn ode_03_separable_arctan() {
    let sol = dsolve_latex("y' = 1 + y^2", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    verify_by_substitution("y' = 1 + y^2", &sol, "y", "x", 1, &[-0.5, 0.0, 0.3, 0.6]);
    for x in [-0.4_f64, 0.0, 0.5] {
        let expected = (x + std::f64::consts::FRAC_PI_4).tan();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "y'=1+y^2");
    }
}

#[test]
fn ode_04_separable_logistic() {
    let sol = dsolve_latex("y' = y (1 - y)", Some("y"), Some("x"), &[(0.0, 0, 0.5)]).unwrap();
    verify_by_substitution("y' = y * (1 - y)", &sol, "y", "x", 1, &[-1.0, 0.0, 0.8, 2.0]);
    for x in [-1.0_f64, 0.0, 1.0, 2.0] {
        let expected = 1.0 / (1.0 + (-x).exp());
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "logistic");
    }
}

#[test]
fn ode_05_separable_exp_sum() {
    let sol = dsolve_latex(r"y' = e^{x + y}", Some("y"), Some("x"), &[(0.0, 0, 0.0)]).unwrap();
    verify_by_substitution(r"y' = e^{x + y}", &sol, "y", "x", 1, &[-1.0, -0.3, 0.0, 0.4]);
    for x in [-1.0_f64, 0.0, 0.4] {
        let expected = -(2.0 - x.exp()).ln();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "y'=e^(x+y)");
    }
}

#[test]
fn ode_06_separable_rank1_sum() {
    let sol = dsolve_latex("y' = x y + x", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    verify_by_substitution("y' = x y + x", &sol, "y", "x", 1, &[-1.0, 0.0, 0.7, 1.4]);
    for x in [-1.0_f64, 0.0, 1.0] {
        let expected = 2.0 * (0.5 * x * x).exp() - 1.0;
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "y'=xy+x");
    }
}

#[test]
fn ode_07_separable_negative_sqrt_branch() {
    let sol = dsolve_latex(r"y' = \frac{x}{y}", Some("y"), Some("x"), &[(0.0, 0, -2.0)]).unwrap();
    verify_by_substitution(r"y' = \frac{x}{y}", &sol, "y", "x", 1, &[-1.5, 0.0, 1.0, 2.0]);
    for x in [-1.5_f64, 0.0, 1.5] {
        assert_close(eval_rhs(&sol, "x", x, &[]), -(x * x + 4.0).sqrt(), 1e-9, "neg sqrt");
    }
}

// ============================================================================
// 2. First-Order Linear ODEs (Integrating Factor)
// ============================================================================

#[test]
fn ode_08_linear_1st_exp_forcing() {
    let sol = dsolve_latex("y' + 2y = e^x", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    verify_by_substitution("y' + 2y = e^x", &sol, "y", "x", 1, &[-1.0, 0.0, 0.5, 1.3]);
    for x in [-0.5_f64, 0.0, 1.0, 2.0] {
        let expected = x.exp() / 3.0 + (2.0 / 3.0) * (-2.0 * x).exp();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "y'+2y=e^x");
    }
}

#[test]
fn ode_09_linear_1st_var_coeff_power() {
    let sol = dsolve_latex(r"y' + \frac{2}{x} y = x", Some("y"), Some("x"), &[(1.0, 0, 1.0)]).unwrap();
    verify_by_substitution(r"y' + \frac{2}{x} y = x", &sol, "y", "x", 1, &[0.5, 1.0, 2.0, -1.5]);
    for x in [0.5_f64, 1.0, 2.0, -1.5] {
        let expected = 0.25 * x * x + 0.75 / (x * x);
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "y'+(2/x)y=x");
    }
}

#[test]
fn ode_10_linear_1st_trig_var_coeff() {
    let half_pi = std::f64::consts::FRAC_PI_2;
    let sol = dsolve_latex(r"x y' + y = \cos(x)", Some("y"), Some("x"), &[(half_pi, 0, 0.0)]).unwrap();
    verify_by_substitution(r"x y' + y = \cos(x)", &sol, "y", "x", 1, &[0.5, 1.0, 2.0, -1.0]);
    for x in [0.5_f64, 1.0, 2.0, -1.0] {
        let expected = (x.sin() - 1.0) / x;
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "xy'+y=cos(x)");
    }
}

#[test]
fn ode_11_linear_1st_rational_integrating_factor() {
    let eq = r"y' + \frac{2x}{1 + x^2} y = \frac{1}{1 + x^2}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 2.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 1, &[-2.0, 0.0, 1.0, 3.0]);
    for x in [-2.0_f64, 0.0, 1.0, 3.0] {
        let expected = (x + 2.0) / (1.0 + x * x);
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "rational IF");
    }
}

// ============================================================================
// 3. Exact ODEs and Integrating Factors μ(x), μ(y)
// ============================================================================

#[test]
fn ode_12_exact_explicit() {
    let eq = "(2 x y + 3) + (x^2 - 1) y' = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 1, &[-0.5, 0.0, 0.5, 2.0]);
    for x in [-0.5_f64, 0.0, 0.5, 2.0] {
        // x^2 y + 3x - y = -1  => y = (-1 - 3x) / (x^2 - 1)
        let expected = (-1.0 - 3.0 * x) / (x * x - 1.0);
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "exact explicit");
    }
}

#[test]
fn ode_13_exact_nonlinear_y() {
    let eq = "(3 x^2 + y^2) + 2 x y y' = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 2.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.5, 1.0, 1.4]);
    for x in [0.5_f64, 1.0, 1.4] {
        // x^3 + x y^2 = 5 => y = sqrt((5 - x^3)/x)
        let expected = ((5.0 - x.powi(3)) / x).sqrt();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "exact nonlinear");
    }
}

#[test]
fn ode_14_exact_integrating_factor_mu_x() {
    // (x^2 + y^2 + x) dx + x y dy = 0  =>  μ(x) = x  =>  x^4/4 + x^2 y^2/2 + x^3/3 = C
    let eq = "(x^2 + y^2 + x) + x y y' = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("μ(x)"), "unexpected method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.6, 1.2, 1.8]);
}

#[test]
fn ode_15_exact_integrating_factor_mu_y() {
    // y dx + (2x - y) dy = 0  =>  μ(y) = y  =>  x y^2 - y^3/3 = C
    let eq = "y + (2 x - y) y' = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("μ(y)"), "unexpected method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.5, 1.1, 2.0]);
}

// ============================================================================
// 4. Bernoulli, Homogeneous, Riccati, Clairaut
// ============================================================================

#[test]
fn ode_16_bernoulli_n2() {
    let eq = "y' + y = x y^2";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    assert!(sol.method.contains("Bernoulli"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[-0.5, 0.0, 0.8, 2.0]);
    for x in [-0.5_f64, 0.0, 1.0, 2.0] {
        // u = 1/y satisfies u' - u = -x => u = x + 1 + C e^x, u(0)=1 => C=0 => y = 1/(x + 1)
        assert_close(eval_rhs(&sol, "x", x, &[]), 1.0 / (x + 1.0), 1e-9, "bernoulli n=2");
    }
}

#[test]
fn ode_17_bernoulli_n3() {
    let eq = r"y' + \frac{1}{x} y = x^2 y^3";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 1.0)]).unwrap();
    assert!(sol.method.contains("Bernoulli"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.4, 0.8, 1.0, 1.3]);
    for x in [0.5_f64, 1.0, 1.3] {
        let expected = 1.0 / (3.0 * x * x - 2.0 * x.powi(3)).sqrt();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "bernoulli n=3");
    }
}

#[test]
fn ode_18_homogeneous_1st_order_linear_ratio() {
    let eq = r"y' = \frac{x + y}{x}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 2.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.5, 1.0, 2.0, -1.5]);
    for x in [0.5_f64, 1.0, 2.0, -1.5] {
        let expected = x * (x.abs().ln() + 2.0);
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "homogeneous 1");
    }
}

#[test]
fn ode_19_homogeneous_1st_order_nonlinear_ratio() {
    // Strictly homogeneous (not Bernoulli): y' = (x + 2y)/(2x - y)
    let eq_hom = r"y' = \frac{x + 2y}{2x - y}";
    let sol_hom = dsolve_latex(eq_hom, Some("y"), Some("x"), &[]).unwrap();
    assert!(sol_hom.method.contains("Homojen"), "method: {}", sol_hom.method);
    verify_by_substitution(eq_hom, &sol_hom, "y", "x", 1, &[0.6, 1.1, 1.8]);

    // Also verify y' = (x^2 + y^2)/(x y) with y(1) = 2 (both Bernoulli & homogeneous)
    let eq = r"y' = \frac{x^2 + y^2}{x y}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 2.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.6, 1.0, 1.8, 2.5]);
    for x in [0.6_f64, 1.0, 2.0] {
        let expected = x * (2.0 * x.abs().ln() + 4.0).sqrt();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "homogeneous 2");
    }
}

#[test]
fn ode_20_riccati_guessable_particular() {
    let eq = r"y' = y^2 - \frac{2}{x^2}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 0.0)]).unwrap();
    assert!(sol.method.contains("Riccati"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[0.5, 1.0, 1.5, 2.5]);
    for x in [0.5_f64, 1.0, 2.0] {
        // y_p = -1/x, y(1)=0 => y = (2 - 2 x^3) / (x (x^3 + 2))
        let expected = (2.0 - 2.0 * x.powi(3)) / (x * (x.powi(3) + 2.0));
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-8, "riccati");
    }
}

#[test]
fn ode_21_clairaut() {
    let eq = "y = x y' + (y')^2";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("Clairaut"), "method: {}", sol.method);
    assert_eq!(sol.constants, vec!["C1".to_string()]);
    verify_by_substitution(eq, &sol, "y", "x", 1, &[-1.0, 0.0, 1.5, 3.0]);
}

// ============================================================================
// 5. Linear Constant-Coefficient ODEs (Any Order, Homogeneous & Non-Homogeneous)
// ============================================================================

#[test]
fn ode_22_const_coeff_2nd_distinct_real() {
    let eq = "y'' - 3y' + 2y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 2.0), (0.0, 1, 3.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-1.0, 0.0, 0.7, 1.5]);
    for x in [-1.0_f64, 0.0, 1.0, 2.0] {
        assert_close(eval_rhs(&sol, "x", x, &[]), x.exp() + (2.0 * x).exp(), 1e-9, "distinct real");
    }
}

#[test]
fn ode_23_const_coeff_2nd_repeated_real() {
    let eq = "y'' - 4y' + 4y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0), (0.0, 1, 5.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-0.5, 0.0, 0.8, 1.4]);
    for x in [-0.5_f64, 0.0, 1.0] {
        assert_close(
            eval_rhs(&sol, "x", x, &[]),
            (1.0 + 3.0 * x) * (2.0 * x).exp(),
            1e-9,
            "repeated real",
        );
    }
}

#[test]
fn ode_24_const_coeff_2nd_complex_conjugate() {
    let eq = "y'' + 2y' + 5y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0), (0.0, 1, 1.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-1.0, 0.0, 0.7, 1.5]);
    for x in [-0.5_f64, 0.0, 1.0, 2.0] {
        let expected = (-x).exp() * ((2.0 * x).cos() + (2.0 * x).sin());
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "complex conj");
    }
}

#[test]
fn ode_25_const_coeff_3rd_triple_root() {
    let eq = "y''' - 3y'' + 3y' - y = 0";
    let sol = dsolve_latex(
        eq,
        Some("y"),
        Some("x"),
        &[(0.0, 0, 1.0), (0.0, 1, 2.0), (0.0, 2, 5.0)],
    )
    .unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 3, &[-0.5, 0.0, 0.6, 1.2]);
    for x in [-0.5_f64, 0.0, 1.0] {
        let expected = (1.0 + x + x * x) * x.exp();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-8, "triple root");
    }
}

#[test]
fn ode_26_const_coeff_4th_order_parenthesized_deriv() {
    let eq = r"y^{(4)} - y = 0";
    let sol = dsolve_latex(
        eq,
        Some("y"),
        Some("x"),
        &[(0.0, 0, 1.0), (0.0, 1, 0.0), (0.0, 2, 1.0), (0.0, 3, 0.0)],
    )
    .unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 4, &[-1.0, 0.0, 0.8, 1.5]);
    for x in [-1.0_f64, 0.0, 0.8, 1.5] {
        assert_close(eval_rhs(&sol, "x", x, &[]), x.cosh(), 1e-8, "4th order cosh");
    }
}

#[test]
fn ode_27_undetermined_coeff_trig_resonance() {
    let eq = r"y'' + y = \sin x";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0), (0.0, 1, 0.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-1.0, 0.0, 0.7, 2.0]);
    for x in [-1.0_f64, 0.0, 1.0, 2.5] {
        let expected = x.cos() + 0.5 * x.sin() - 0.5 * x * x.cos();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "trig resonance");
    }
}

#[test]
fn ode_28_undetermined_coeff_exp_resonance() {
    let eq = "y'' - 3y' + 2y = e^x";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 0.0), (0.0, 1, 0.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-0.5, 0.0, 0.6, 1.2]);
    for x in [-0.5_f64, 0.0, 1.0] {
        let expected = (2.0 * x).exp() - (1.0 + x) * x.exp();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "exp resonance");
    }
}

#[test]
fn ode_29_undetermined_coeff_double_resonance() {
    let eq = "y'' - 2y' + y = e^x";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 0.0), (0.0, 1, 0.0)]).unwrap();
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-0.5, 0.0, 0.7, 1.4]);
    for x in [-0.5_f64, 0.0, 1.0, 1.5] {
        let expected = 0.5 * x * x * x.exp();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "double resonance");
    }
}

#[test]
fn ode_30_undetermined_coeff_poly_and_exp_trig() {
    let eq = r"y'' + 4y = x^2 + e^{2x} \cos(x)";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[]).unwrap();
    assert_eq!(sol.constants, vec!["C1".to_string(), "C2".to_string()]);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-0.5, 0.3, 1.1, 1.8]);
}

#[test]
fn ode_31_variation_of_parameters_sec() {
    let eq = r"y'' + y = \frac{1}{\cos(x)}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 0.0), (0.0, 1, 0.0)]).unwrap();
    assert!(sol.method.contains("parametrelerin değişimi"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-0.8, -0.3, 0.2, 0.9]);
    for x in [-0.8_f64, 0.0, 0.5, 1.0] {
        let expected = x.cos() * x.cos().abs().ln() + x * x.sin();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "vop sec(x)");
    }
}

#[test]
fn ode_32_variation_of_parameters_repeated_root() {
    let eq = r"y'' - 2y' + y = \frac{e^x}{x}";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[]).unwrap();
    assert!(sol.method.contains("parametrelerin değişimi"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[0.5, 1.0, 1.7, 2.5]);
}

// ============================================================================
// 6. Cauchy–Euler Equations
// ============================================================================

#[test]
fn ode_33_cauchy_euler_distinct_real() {
    let eq = "x^2 y'' - 2x y' + 2y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 3.0), (1.0, 1, 5.0)]).unwrap();
    assert!(sol.method.contains("Cauchy-Euler"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-2.0, 0.5, 1.0, 3.0]);
    for x in [-2.0_f64, 0.5, 1.0, 3.0] {
        assert_close(eval_rhs(&sol, "x", x, &[]), x + 2.0 * x * x, 1e-9, "euler distinct");
    }
}

#[test]
fn ode_34_cauchy_euler_repeated_root() {
    let eq = "x^2 y'' - x y' + y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 2.0), (1.0, 1, 3.0)]).unwrap();
    assert!(sol.method.contains("Cauchy-Euler"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[0.4, 1.0, 2.0, -1.5]);
    for x in [0.4_f64, 1.0, 2.0, -1.5] {
        let expected = x * (2.0 + x.abs().ln());
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "euler repeated");
    }
}

#[test]
fn ode_35_cauchy_euler_complex_roots_whole_domain() {
    let eq = "x^2 y'' + x y' + y = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 1.0), (1.0, 1, 0.0)]).unwrap();
    assert!(sol.method.contains("Cauchy-Euler"), "method: {}", sol.method);
    // Valid on BOTH positive and negative x!
    verify_by_substitution(eq, &sol, "y", "x", 2, &[-2.5, -0.7, 0.5, 1.0, 2.5]);
    for x in [-2.5_f64, -0.7, 0.5, 1.0, 2.5] {
        let expected = x.abs().ln().cos();
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "euler complex");
    }
}

#[test]
fn ode_36_cauchy_euler_nonhomogeneous() {
    let eq = "x^2 y'' - 2x y' + 2y = x^3";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(1.0, 0, 0.0), (1.0, 1, 0.0)]).unwrap();
    assert!(sol.method.contains("Cauchy-Euler"), "method: {}", sol.method);
    verify_by_substitution(eq, &sol, "y", "x", 2, &[0.5, 1.0, 2.0, -1.5]);
    for x in [0.5_f64, 1.0, 2.0, -1.5] {
        let expected = 0.5 * x.powi(3) - x * x + 0.5 * x;
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "euler nonhomog");
    }
}

#[test]
fn ode_37_cauchy_euler_singular_ic_returns_domain_err() {
    let eq = "x^2 y'' + x y' + y = 0";
    let err = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0), (0.0, 1, 0.0)])
        .expect_err("x0 = 0 is singular for Cauchy-Euler");
    assert!(!err.is_empty());
}

// ============================================================================
// 7. All Parser Notations, Systems X' = A X, IC Parser, and Fallback Error
// ============================================================================

#[test]
fn ode_38_all_derivative_notations() {
    // \frac{d^2y}{dx^2} + y = 0
    let s1 = dsolve_latex(r"\frac{d^2y}{dx^2} + y = 0", None, None, &[(0.0, 0, 1.0), (0.0, 1, 0.0)]).unwrap();
    assert_close(eval_rhs(&s1, "x", 1.2, &[]), 1.2_f64.cos(), 1e-9, "d2y/dx2");

    // \frac{\mathrm{d}^2 y}{\mathrm{d}x^2} - y = 0
    let s2 = dsolve_latex(
        r"\frac{\mathrm{d}^2 y}{\mathrm{d}x^2} - y = 0",
        None,
        None,
        &[(0.0, 0, 1.0), (0.0, 1, 0.0)],
    )
    .unwrap();
    assert_close(eval_rhs(&s2, "x", 0.9, &[]), 0.9_f64.cosh(), 1e-9, "mathrm d2y/dx2");

    // \dot y + 2y = 0 (Newton dot notation)
    let expr_dot = mathlist_to_expr(&parse_latex(r"\dot y + 2y = 0")).unwrap();
    let s3 = dsolve(&expr_dot, "y", "t", &[(0.0, 0, 3.0)]).unwrap();
    assert_close(eval_rhs(&s3, "t", 0.5, &[]), 3.0 * (-1.0_f64).exp(), 1e-9, "dot y");

    // \ddot y + 4y = 0 (Newton double-dot notation)
    let expr_ddot = mathlist_to_expr(&parse_latex(r"\ddot y + 4y = 0")).unwrap();
    let s4 = dsolve(&expr_ddot, "y", "t", &[(0.0, 0, 0.0), (0.0, 1, 2.0)]).unwrap();
    assert_close(eval_rhs(&s4, "t", 0.7, &[]), (1.4_f64).sin(), 1e-9, "ddot y");

    // IC parser checks
    assert_eq!(parse_ic("y(0)=1", Some("y")).unwrap(), ("y".into(), 0.0, 0, 1.0));
    assert_eq!(parse_ic("y'(0) = -2", Some("y")).unwrap(), ("y".into(), 0.0, 1, -2.0));
    assert_eq!(parse_ic("y''(1) = 3/2", Some("y")).unwrap(), ("y".into(), 1.0, 2, 1.5));
    assert_eq!(
        parse_ic(r"y^{(4)}(0) = 5", Some("y")).unwrap(),
        ("y".into(), 0.0, 4, 5.0)
    );
}

#[test]
fn ode_39_linear_systems_real_complex_and_defective() {
    // 1. Real distinct eigenvalues: A = [[1, 2], [2, 1]] (λ = 3, -1), x(0) = [3, 1]
    let a1 = Matrix::new(vec![vec![1.0, 2.0], vec![2.0, 1.0]]).unwrap();
    let s1 = dsolve_linear_system(&a1, "t", Some((0.0, &[3.0, 1.0]))).unwrap();
    for t in [-0.5_f64, 0.0, 0.7] {
        let env = HashMap::from([("t".to_string(), t)]);
        let x1 = eval(&s1.solutions[0], &env).unwrap();
        let x2 = eval(&s1.solutions[1], &env).unwrap();
        assert_close(x1, 2.0 * (3.0 * t).exp() + (-t).exp(), 1e-8, "sys real x1");
        assert_close(x2, 2.0 * (3.0 * t).exp() - (-t).exp(), 1e-8, "sys real x2");
    }

    // 2. Complex conjugate eigenvalues: A = [[0, -1], [1, 0]] (λ = ±i), x(0) = [1, 0]
    let a2 = Matrix::new(vec![vec![0.0, -1.0], vec![1.0, 0.0]]).unwrap();
    let s2 = dsolve_linear_system(&a2, "t", Some((0.0, &[1.0, 0.0]))).unwrap();
    for t in [-1.0_f64, 0.0, 0.8, 2.1] {
        let env = HashMap::from([("t".to_string(), t)]);
        assert_close(eval(&s2.solutions[0], &env).unwrap(), t.cos(), 1e-8, "sys rot x1");
        assert_close(eval(&s2.solutions[1], &env).unwrap(), t.sin(), 1e-8, "sys rot x2");
    }

    // 3. Damped spiral: A = [[-1, -2], [2, -1]] (λ = -1 ± 2i), x(0) = [1, 0]
    let a3 = Matrix::new(vec![vec![-1.0, -2.0], vec![2.0, -1.0]]).unwrap();
    let s3 = dsolve_linear_system(&a3, "t", Some((0.0, &[1.0, 0.0]))).unwrap();
    for t in [0.0_f64, 0.5, 1.3] {
        let env = HashMap::from([("t".to_string(), t)]);
        assert_close(
            eval(&s3.solutions[0], &env).unwrap(),
            (-t).exp() * (2.0 * t).cos(),
            1e-8,
            "sys spiral x1",
        );
        assert_close(
            eval(&s3.solutions[1], &env).unwrap(),
            (-t).exp() * (2.0 * t).sin(),
            1e-8,
            "sys spiral x2",
        );
    }

    // 4. Defective repeated eigenvalue: A = [[2, 1], [0, 2]], x(0) = [1, 3]
    let a4 = Matrix::new(vec![vec![2.0, 1.0], vec![0.0, 2.0]]).unwrap();
    let s4 = dsolve_linear_system(&a4, "t", Some((0.0, &[1.0, 3.0]))).unwrap();
    for t in [-0.4_f64, 0.0, 0.6] {
        let env = HashMap::from([("t".to_string(), t)]);
        assert_close(
            eval(&s4.solutions[0], &env).unwrap(),
            (1.0 + 3.0 * t) * (2.0 * t).exp(),
            1e-8,
            "sys defective x1",
        );
        assert_close(
            eval(&s4.solutions[1], &env).unwrap(),
            3.0 * (2.0 * t).exp(),
            1e-8,
            "sys defective x2",
        );
    }
}

#[test]
fn ode_40_unsolvable_returns_turkish_error_suggesting_numeric_solver() {
    // y' = y^2 + x is now solved with Airy functions; sin(xy) has no closed form.
    let err = dsolve_latex("y' = \\sin(x y)", Some("y"), Some("x"), &[])
        .expect_err("y' = sin(xy) has no closed form");
    assert!(
        err.contains("sayısal") || err.contains("rk45") || err.contains("solve_ode_rk45"),
        "error should suggest numeric solver in Turkish, got: {err}"
    );
}

fn contains_float_literal(expr: &Expr) -> bool {
    match expr {
        Expr::Num(v) => (v - v.round()).abs() > 1e-12,
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            contains_float_literal(a)
        }
        Expr::CallMulti(_, args) => args.iter().any(contains_float_literal),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b) => contains_float_literal(a) || contains_float_literal(b),
        _ => false,
    }
}

#[test]
fn ode_41_juxtaposed_2xy2_separable_and_no_y_in_solution() {
    // IVP: y' = 2xy^2, y(0) = 1 -> y = -1/(x^2 - 1)
    let sol = dsolve_latex("y' = 2xy^2", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    assert!(!sol.to_latex().contains("xy"), "{}", sol.to_latex());
    assert!(!contains_float_literal(&sol.solution), "{}", sol.to_latex());
    verify_by_substitution("y' = 2 * x * y^2", &sol, "y", "x", 1, &[-3.0, -0.5, 0.0, 0.5, 4.0]);
    for x in [-3.0_f64, -0.5, 0.0, 0.5, 4.0] {
        assert_close(eval_rhs(&sol, "x", x, &[]), -1.0 / (x * x - 1.0), 1e-9, "2xy^2 ivp");
    }

    // General solution must not contain y or xy
    let gen_sol = dsolve_latex("y' = 2xy^2", Some("y"), Some("x"), &[]).unwrap();
    assert!(!gen_sol.to_latex().contains("xy"), "{}", gen_sol.to_latex());
    assert_eq!(gen_sol.constants, vec!["C1".to_string()]);
    verify_by_substitution("y' = 2 * x * y^2", &gen_sol, "y", "x", 1, &[-3.0, 0.5, 4.0]);
}

#[test]
fn ode_42_linear_tan_cos_whole_domain_no_arctan_tan() {
    let eq = r"y' + y \tan x = \cos x";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 0.0)]).unwrap();
    let ltx = sol.to_latex();
    assert!(!ltx.contains("arctan"), "must not contain arctan(tan(...)): {ltx}");
    assert!(!contains_float_literal(&sol.solution), "{ltx}");
    // Verify across wide range including x = 4 (> pi) and x = -3!
    verify_by_substitution(eq, &sol, "y", "x", 1, &[-4.0, -3.0, -1.0, 0.0, 1.0, 4.0, 5.0]);
    for x in [-4.0_f64, -3.0, -1.0, 0.0, 1.0, 4.0, 5.0] {
        assert_close(eval_rhs(&sol, "x", x, &[]), x * x.cos(), 1e-9, "y'+y tan x = cos x");
    }
}

#[test]
fn ode_43_exact_juxtaposed_2xy_quadratic_branch() {
    let eq = "(2xy + 1) + (x^2 + 2y) y' = 0";
    let sol = dsolve_latex(eq, Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    assert!(!contains_float_literal(&sol.solution), "{}", sol.to_latex());
    verify_by_substitution("(2*x*y + 1) + (x^2 + 2*y) * y' = 0", &sol, "y", "x", 1, &[-3.0, -1.0, 0.0, 0.5, 4.0]);
    for x in [-3.0_f64, -1.0, 0.0, 0.5, 4.0] {
        let expected = (-x * x + (x.powi(4) - 4.0 * x + 4.0).sqrt()) / 2.0;
        assert_close(eval_rhs(&sol, "x", x, &[]), expected, 1e-9, "exact quadratic");
    }
}

#[test]
fn ode_44_compact_exact_simplification_suite() {
    // 1. y' = y/x + x, y(1) = 1 -> y = x^2
    let s1 = dsolve_latex(r"y' = \frac{y}{x} + x", Some("y"), Some("x"), &[(1.0, 0, 1.0)]).unwrap();
    assert_eq!(s1.to_latex(), "y = x^{2}");
    assert!(!contains_float_literal(&s1.solution));
    for x in [-3.0_f64, 1.0, 4.0] {
        assert_close(eval_rhs(&s1, "x", x, &[]), x * x, 1e-9, "y=x^2");
    }

    // 2. y' = (x^2 + y^2)/(x y), y(1) = 1 -> compact x * sqrt(2 ln|x| + 1)
    let s2 = dsolve_latex(r"y' = \frac{x^2 + y^2}{x y}", Some("y"), Some("x"), &[(1.0, 0, 1.0)]).unwrap();
    assert!(!contains_float_literal(&s2.solution), "{}", s2.to_latex());
    assert!(!s2.to_latex().contains("e^{"), "should be compact without exp: {}", s2.to_latex());
    verify_by_substitution(r"y' = \frac{x^2 + y^2}{x y}", &s2, "y", "x", 1, &[-3.0, 1.0, 4.0]);
    for x in [-3.0_f64, 1.0, 4.0] {
        assert_close(
            eval_rhs(&s2, "x", x, &[]),
            x * (2.0 * x.abs().ln() + 1.0).sqrt(),
            1e-9,
            "compact bernoulli/homog",
        );
    }

    // 3. y' = -y + x, y(0) = 1 -> x - 1 + 2 e^{-x} (no uncancelled e^x * e^{-x})
    let s3 = dsolve_latex("y' = -y + x", Some("y"), Some("x"), &[(0.0, 0, 1.0)]).unwrap();
    assert!(!contains_float_literal(&s3.solution), "{}", s3.to_latex());
    assert!(!s3.to_latex().contains("e^{x}"), "e^x * e^{{-x}} must cancel: {}", s3.to_latex());
    for x in [-3.0_f64, 0.0, 4.0] {
        assert_close(eval_rhs(&s3, "x", x, &[]), x - 1.0 + 2.0 * (-x).exp(), 1e-9, "y'=-y+x");
    }

    // 4. y'' + y = \sec x -> sec(x)*sin(x) - tan(x) must not appear
    let s4 = dsolve_latex(r"y'' + y = \sec x", Some("y"), Some("x"), &[]).unwrap();
    assert!(!s4.to_latex().contains("\\sec"), "sec*sin - tan must cancel: {}", s4.to_latex());
    assert!(!s4.to_latex().contains("\\tan"), "sec*sin - tan must cancel: {}", s4.to_latex());
    assert!(!contains_float_literal(&s4.solution), "{}", s4.to_latex());
    verify_by_substitution(r"y'' + y = \sec x", &s4, "y", "x", 2, &[-3.0, -0.5, 0.7, 4.0]);

    // 5. y' + y = y^2, y(0) = 2 -> exact rational constant, no decimal ln(2)
    let s5 = dsolve_latex("y' + y = y^2", Some("y"), Some("x"), &[(0.0, 0, 2.0)]).unwrap();
    assert!(!contains_float_literal(&s5.solution), "must be exact: {}", s5.to_latex());
    verify_by_substitution("y' + y = y^2", &s5, "y", "x", 1, &[-3.0, 0.0, 0.5, 4.0]);
    for x in [-3.0_f64, 0.0, 0.5, 4.0] {
        assert_close(eval_rhs(&s5, "x", x, &[]), 1.0 / (1.0 - 0.5 * x.exp()), 1e-9, "y'+y=y^2");
    }

    // 6. y^{(4)} + y = 0 -> exact \frac{\sqrt{2}}{2}, no 0.7071...
    let s6 = dsolve_latex(r"y^{(4)} + y = 0", Some("y"), Some("x"), &[]).unwrap();
    assert!(!contains_float_literal(&s6.solution), "must use exact sqrt(2)/2: {}", s6.to_latex());
    assert!(s6.to_latex().contains("\\sqrt{2}"), "expected \\sqrt{{2}} in {}", s6.to_latex());
    verify_by_substitution(r"y^{(4)} + y = 0", &s6, "y", "x", 4, &[-3.0, -0.5, 1.0, 4.0]);
}

#[test]
fn repeated_primitives_with_initial_conditions() {
    let eq = Expr::Sub(Box::new(Expr::Var("y'''".into())),
        Box::new(Expr::Call("sqrt".into(),Box::new(Expr::Var("x".into())))));
    let s = dsolve(&eq,"y","x",&[(1.,0,8./105.),(1.,1,4./15.),(1.,2,2./3.)]).unwrap();
    assert!((eval_rhs(&s,"x",4.,&[])-1024./105.).abs()<1e-7);
}
