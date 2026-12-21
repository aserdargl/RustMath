#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]
use std::collections::HashMap;
use std::f64::consts::PI;

use rustmath_core::{
    convolve_direct, convolve_fft, dft_expr, dsolve, dsolve_laplace, eval, eval_complex,
    expr_to_latex, fft, fourier, ifft, inverse_fourier, inverse_laplace, inverse_z_transform,
    laplace, mathlist_to_expr, parse_auto, z_transform, Complex, Expr,
};

fn parse(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("parse failed for `{s}`: {e}"))
}

fn eval_real_at(expr: &Expr, var: &str, val: f64, extra: &[(&str, f64)]) -> f64 {
    let mut env = HashMap::new();
    env.insert(var.to_string(), val);
    for &(k, v) in extra {
        env.insert(k.to_string(), v);
    }
    eval(expr, &env).unwrap_or_else(|e| {
        panic!(
            "eval failed for `{}` at {var}={val}: {e}",
            expr_to_latex(expr)
        )
    })
}

fn eval_complex_at(expr: &Expr, var: &str, val: f64, extra: &[(&str, f64)]) -> Complex {
    let mut env = HashMap::new();
    env.insert(var.to_string(), Complex::from_real(val));
    for &(k, v) in extra {
        env.insert(k.to_string(), Complex::from_real(v));
    }
    eval_complex(expr, &env).unwrap_or_else(|e| {
        panic!(
            "eval_complex failed for `{}` at {var}={val}: {e}",
            expr_to_latex(expr)
        )
    })
}

/// Composite Simpson quadrature of `f(t) * e^{-s*t}` on `[0, t_max]` to cross-check Laplace transforms.
fn numeric_laplace_integral(f: &Expr, t: &str, s_val: f64, t_max: f64, steps: usize) -> f64 {
    let n = if steps.is_multiple_of(2) { steps } else { steps + 1 };
    let h = t_max / (n as f64);
    let mut sum = 0.0;
    for i in 0..=n {
        let x = (i as f64) * h;
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let fx = eval_real_at(f, t, x, &[]);
        sum += w * fx * (-s_val * x).exp();
    }
    sum * h / 3.0
}

/// Composite Simpson quadrature of `f(t) * e^{-i*w*t}` on `[-l, l]` to cross-check Fourier transforms.
fn numeric_fourier_integral(f: &Expr, t: &str, w_val: f64, half_len: f64, steps: usize) -> Complex {
    let n = if steps.is_multiple_of(2) { steps } else { steps + 1 };
    let h = (2.0 * half_len) / (n as f64);
    let mut acc = Complex::ZERO;
    for i in 0..=n {
        let x = -half_len + (i as f64) * h;
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let fx = eval_complex_at(f, t, x, &[]);
        let phase = Complex::new((w_val * x).cos(), -(w_val * x).sin());
        let contrib = fx * phase;
        acc = acc + Complex::new(weight * contrib.re, weight * contrib.im);
    }
    Complex::new(acc.re * h / 3.0, acc.im * h / 3.0)
}

/// Truncated power series `sum_{n=0}^{N} f(n) * z^{-n}` for large `|z|` to cross-check Z-transforms.
fn numeric_z_series(f: &Expr, n_var: &str, z_val: f64, terms: usize) -> f64 {
    let mut sum = 0.0;
    let mut z_pow = 1.0;
    for k in 0..terms {
        let fk = eval_real_at(f, n_var, k as f64, &[]);
        sum += fk * z_pow;
        z_pow /= z_val;
    }
    sum
}

/// Naive `O(N^2)` DFT reference implementation.
fn naive_dft(x: &[Complex]) -> Vec<Complex> {
    let n = x.len();
    let mut out = vec![Complex::ZERO; n];
    for (k, slot) in out.iter_mut().enumerate() {
        let mut acc = Complex::ZERO;
        for (j, &xj) in x.iter().enumerate() {
            let angle = -2.0 * PI * (k as f64) * (j as f64) / (n as f64);
            acc = acc + xj * Complex::new(angle.cos(), angle.sin());
        }
        *slot = acc;
    }
    out
}

// ============================================================================
// 1 & 8. Laplace Transform Table & Numerical Round-Trip Verification
// ============================================================================

#[test]
fn laplace_table_forward_and_inverse_roundtrip_numerical() {
    // Every standard table entry: forward matches numerical integral, and
    // inverse_laplace(laplace(f, t, s), s, t) == f(t) numerically across t > 0.
    let cases: &[(&str, f64, &[f64])] = &[
        ("1", 3.5, &[0.2, 1.0, 2.7]),
        ("t", 3.5, &[0.2, 1.0, 2.7]),
        ("t^2", 3.5, &[0.2, 1.0, 2.7]),
        ("t^3", 4.0, &[0.2, 1.0, 2.5]),
        ("e^(2*t)", 5.0, &[0.1, 0.7, 1.4]),
        ("e^(-3*t)", 4.0, &[0.2, 1.0, 2.5]),
        ("sin(3*t)", 4.0, &[0.2, 1.1, 2.3]),
        ("cos(4*t)", 4.0, &[0.2, 1.1, 2.3]),
        ("sinh(2*t)", 5.0, &[0.1, 0.8, 1.5]),
        ("cosh(2*t)", 5.0, &[0.1, 0.8, 1.5]),
        ("t * e^(-2*t)", 4.0, &[0.2, 1.0, 2.5]),
        ("t^2 * e^(3*t)", 6.0, &[0.1, 0.5, 1.2]),
        ("e^(-2*t) * sin(3*t)", 4.0, &[0.2, 1.0, 2.2]),
        ("e^(-2*t) * cos(3*t)", 4.0, &[0.2, 1.0, 2.2]),
        ("t * sin(2*t)", 4.0, &[0.2, 1.0, 2.2]),
        ("t * cos(2*t)", 4.0, &[0.2, 1.0, 2.2]),
        ("3*t^2 - 2*e^(-t) + 5*sin(2*t) + cos(3*t)", 4.5, &[0.3, 1.2, 2.1]),
        ("heaviside(t - 2)", 3.5, &[0.5, 1.5, 2.5, 4.0]),
        ("(t - 1)^2 * heaviside(t - 1)", 4.0, &[0.3, 1.5, 3.0]),
        ("e^(-2*(t - 1)) * heaviside(t - 1)", 4.0, &[0.4, 1.5, 3.2]),
        ("sin(2*(t - 1)) * heaviside(t - 1)", 4.0, &[0.4, 1.5, 3.2]),
    ];

    for &(src, s_probe, t_probes) in cases {
        let f = parse(src);
        let big_f = laplace(&f, "t", "s")
            .unwrap_or_else(|e| panic!("laplace failed on `{src}`: {e}"));

        // Verify LaTeX round-trip of forward transform
        let big_f_reparsed = parse(&expr_to_latex(&big_f));
        let fwd_val = eval_real_at(&big_f_reparsed, "s", s_probe, &[]);
        // Numerical Laplace integral (skip sharp discontinuity at exact jump if needed; Simpson handles smooth/piecewise accurately enough for 1e-4)
        let num_val = numeric_laplace_integral(&f, "t", s_probe, 30.0, 4000);
        let tol_int = if src.contains("heaviside") { 1e-2 } else { 1e-5 };
        assert!(
            (fwd_val - num_val).abs() < tol_int * (1.0 + num_val.abs()),
            "forward mismatch for `{src}`: sym={fwd_val}, num={num_val}, F={}",
            expr_to_latex(&big_f)
        );

        // Verify inverse_laplace(laplace(f)) == f numerically
        let f_back = inverse_laplace(&big_f, "s", "t")
            .unwrap_or_else(|e| panic!("inverse_laplace failed on `{}` (from `{src}`): {e}", expr_to_latex(&big_f)));
        let f_back_reparsed = parse(&expr_to_latex(&f_back));
        for &tv in t_probes {
            let orig = eval_real_at(&f, "t", tv, &[]);
            let back = eval_real_at(&f_back_reparsed, "t", tv, &[]);
            assert!(
                (orig - back).abs() < 1e-9 * (1.0 + orig.abs()),
                "roundtrip mismatch for `{src}` at t={tv}: orig={orig}, back={back}, F={}, f_back={}",
                expr_to_latex(&big_f),
                expr_to_latex(&f_back)
            );
        }
    }
}

#[test]
fn laplace_symbolic_parameters_delta_and_unknown_derivatives() {
    // Symbolic parameters: e^{a*t}, sin(w*t), cos(w*t), e^{a*t}*sin(w*t), t^2*e^{a*t}
    for &(src, params) in &[
        ("e^(a*t)", &[("a", 2.0), ("t", 0.7)][..]),
        ("sin(w*t)", &[("w", 3.0), ("t", 0.7)][..]),
        ("cos(w*t)", &[("w", 3.0), ("t", 0.7)][..]),
        ("sinh(a*t)", &[("a", 1.5), ("t", 0.7)][..]),
        ("cosh(a*t)", &[("a", 1.5), ("t", 0.7)][..]),
        ("e^(a*t)*sin(w*t)", &[("a", -1.5), ("w", 2.5), ("t", 0.8)][..]),
        ("e^(a*t)*cos(w*t)", &[("a", -1.5), ("w", 2.5), ("t", 0.8)][..]),
        ("t^2 * e^(a*t)", &[("a", -2.0), ("t", 0.9)][..]),
    ] {
        let f = parse(src);
        let big_f = laplace(&f, "t", "s").unwrap();
        let f_back = inverse_laplace(&big_f, "s", "t").unwrap();
        let mut env = HashMap::new();
        for &(k, v) in params {
            env.insert(k.to_string(), v);
        }
        let orig = eval(&f, &env).unwrap();
        let back = eval(&f_back, &env).unwrap();
        assert!(
            (orig - back).abs() < 1e-9 * (1.0 + orig.abs()),
            "symbolic roundtrip mismatch for `{src}`: orig={orig}, back={back}, F={}, back={}",
            expr_to_latex(&big_f),
            expr_to_latex(&f_back)
        );
    }

    // Dirac delta: L{delta(t)} = 1, L{delta(t - 3)} = e^{-3s}, L{t^2 * delta(t - 3)} = 9 e^{-3s}
    let d0 = laplace(&parse("delta(t)"), "t", "s").unwrap();
    assert!((eval_real_at(&d0, "s", 2.0, &[]) - 1.0).abs() < 1e-12);
    let d0_back = inverse_laplace(&d0, "s", "t").unwrap();
    assert_eq!(d0_back, Expr::Call("delta".into(), Box::new(Expr::Var("t".into()))));

    let d3 = laplace(&parse(r"\delta(t - 3)"), "t", "s").unwrap();
    assert!((eval_real_at(&d3, "s", 2.0, &[]) - (-6.0_f64).exp()).abs() < 1e-12);
    let d3_back = inverse_laplace(&d3, "s", "t").unwrap();
    assert!(expr_to_latex(&d3_back).contains("\\delta"));
    assert!(expr_to_latex(&d3_back).contains("t - 3"));

    let sift = laplace(&parse("t^2 * delta(t - 3)"), "t", "s").unwrap();
    assert!((eval_real_at(&sift, "s", 1.5, &[]) - 9.0 * (-4.5_f64).exp()).abs() < 1e-12);

    // Derivatives of unknown function f(t): L{f'(t)} = s*F(s) - f(0), L{f''(t)} = s^2*F(s) - s*f(0) - f'(0)
    let df1 = laplace(&parse("f'(t)"), "t", "s").unwrap();
    let df1_ltx = expr_to_latex(&df1);
    assert!(df1_ltx.contains("F") && df1_ltx.contains("f") && df1_ltx.contains('0'), "{df1_ltx}");

    let df2 = laplace(&parse("f''(t) + 3*f'(t) + 2*f(t)"), "t", "s").unwrap();
    let df2_ltx = expr_to_latex(&df2);
    assert!(
        df2_ltx.contains("s^{2}") && df2_ltx.contains("F") && df2_ltx.contains("f'"),
        "{df2_ltx}"
    );

    // Leibniz notation: \frac{df}{dt} -> s*F(s) - f(0)
    let df_leib = laplace(&parse(r"\frac{df}{dt}"), "t", "s").unwrap();
    assert_eq!(df_leib, df1);
}

// ============================================================================
// 2. Inverse Laplace: Partial Fractions, Complex Poles, Repeated Poles, Delays
// ============================================================================

#[test]
fn inverse_laplace_partial_fractions_poles_and_delays() {
    // Distinct real poles: 1 / (s^2 - 1) = (1/2) e^t - (1/2) e^{-t}
    let f1 = inverse_laplace(&parse("1 / (s^2 - 1)"), "s", "t").unwrap();
    for t in [0.2, 0.8, 1.5] {
        let got = eval_real_at(&f1, "t", t, &[]);
        let exp = t.sinh();
        assert!((got - exp).abs() < 1e-9, "t={t}: got={got}, exp={exp}");
    }

    // Complex conjugate poles: (2*s + 5) / (s^2 + 4*s + 13) = e^{-2t} (2 cos(3t) + (1/3) sin(3t))
    let f2 = inverse_laplace(&parse("(2*s + 5) / (s^2 + 4*s + 13)"), "s", "t").unwrap();
    for t in [0.1, 0.7, 2.0] {
        let got = eval_real_at(&f2, "t", t, &[]);
        let exp = (-2.0 * t).exp() * (2.0 * (3.0 * t).cos() + (3.0 * t).sin() / 3.0);
        assert!((got - exp).abs() < 1e-9, "t={t}: got={got}, exp={exp}");
    }

    // Repeated real pole + complex conjugate pair: (s + 2) / ((s - 1)^2 * (s^2 + 4))
    // Verify by numerical Laplace integral of result equals original F(s)!
    let f3_s = parse("(s + 2) / ((s - 1)^2 * (s^2 + 4))");
    let f3_t = inverse_laplace(&f3_s, "s", "t").unwrap();
    for s_val in [3.0, 4.5, 6.0] {
        let expected = eval_real_at(&f3_s, "s", s_val, &[]);
        let got = numeric_laplace_integral(&f3_t, "t", s_val, 35.0, 4000);
        assert!(
            (got - expected).abs() < 1e-5 * (1.0 + expected.abs()),
            "s={s_val}: got={got}, exp={expected}, f(t)={}",
            expr_to_latex(&f3_t)
        );
    }

    // Repeated complex conjugate poles: 1 / (s^2 + 4)^2 -> (sin(2t) - 2t cos(2t)) / 16
    let f4 = inverse_laplace(&parse("1 / (s^2 + 4)^2"), "s", "t").unwrap();
    for t in [0.3, 1.1, 2.4] {
        let got = eval_real_at(&f4, "t", t, &[]);
        let exp = ((2.0 * t).sin() - 2.0 * t * (2.0 * t).cos()) / 16.0;
        assert!((got - exp).abs() < 1e-9, "t={t}: got={got}, exp={exp}");
    }

    // Triple repeated complex poles: 1 / (s^2 + 1)^3 -> checked via numerical Laplace integral
    let f5_s = parse("1 / (s^2 + 1)^3");
    let f5_t = inverse_laplace(&f5_s, "s", "t").unwrap();
    for s_val in [2.5, 4.0] {
        let expected = eval_real_at(&f5_s, "s", s_val, &[]);
        let got = numeric_laplace_integral(&f5_t, "t", s_val, 30.0, 4000);
        assert!(
            (got - expected).abs() < 1e-5,
            "s={s_val}: got={got}, exp={expected}"
        );
    }

    // Irrational real poles: 1 / (s^2 - 2) -> sinh(sqrt(2)*t) / sqrt(2)
    let f6 = inverse_laplace(&parse("1 / (s^2 - 2)"), "s", "t").unwrap();
    for t in [0.2, 0.9, 1.5] {
        let got = eval_real_at(&f6, "t", t, &[]);
        let exp = (2.0_f64.sqrt() * t).sinh() / 2.0_f64.sqrt();
        assert!((got - exp).abs() < 1e-9, "t={t}: got={got}, exp={exp}");
    }

    // Delayed rational function: (e^{-2s} - e^{-4s}) / (s * (s + 1))
    let f7 = inverse_laplace(&parse("(e^(-2*s) - e^(-4*s)) / (s * (s + 1))"), "s", "t").unwrap();
    let expected_f7 = |t: f64| {
        let u2 = if t >= 2.0 { 1.0 - (-(t - 2.0)).exp() } else { 0.0 };
        let u4 = if t >= 4.0 { 1.0 - (-(t - 4.0)).exp() } else { 0.0 };
        u2 - u4
    };
    for t in [0.5, 1.5, 2.5, 3.5, 4.5, 6.0] {
        let got = eval_real_at(&f7, "t", t, &[]);
        assert!(
            (got - expected_f7(t)).abs() < 1e-9,
            "t={t}: got={got}, exp={}",
            expected_f7(t)
        );
    }

    // Error cases: improper rational and negative delay
    assert!(inverse_laplace(&parse("s^2 / (s + 1)"), "s", "t").is_err());
    assert!(inverse_laplace(&parse("e^(2*s) / s"), "s", "t").is_err());
}

// ============================================================================
// 3 & 8. Fourier Transform Table, Rules & Numerical Round-Trip Verification
// ============================================================================

#[test]
fn fourier_table_forward_and_inverse_roundtrip_numerical() {
    let cases: &[(&str, f64, f64, f64)] = &[
        // (expr, omega_probe, quad_half_len, quad_tol)
        ("e^(-2*abs(t))", 1.7, 25.0, 1e-5),
        ("e^(-3*abs(t - 1))", 1.3, 25.0, 1e-5),
        ("e^(-2*t^2)", 1.5, 10.0, 1e-8),
        ("e^(-0.5*(t + 1)^2)", 1.2, 15.0, 1e-7),
        ("rect(t)", 2.3, 1.0, 1e-2),
        ("rect(2*t - 1)", 1.9, 2.0, 1e-2),
        ("sinc(t)", 0.4, 200.0, 5e-2),
        ("sinc(3*t)", 1.5, 150.0, 5e-2),
        ("1 / (4 + t^2)", 1.4, 200.0, 2e-2),
        ("1 / (9 + (t - 2)^2)", 1.1, 200.0, 2e-2),
        ("2*e^(-abs(t)) + 3*e^(-t^2)", 1.1, 25.0, 1e-5),
        ("e^(-2*t) * heaviside(t)", 1.5, 25.0, 1e-2),
    ];

    for &(src, w_probe, half_len, quad_tol) in cases {
        let f = parse(src);
        let big_f = fourier(&f, "t", "ω")
            .unwrap_or_else(|e| panic!("fourier failed on `{src}`: {e}"));

        // Verify LaTeX round-trip & compare forward transform to numerical integral
        let big_f_reparsed = parse(&expr_to_latex(&big_f));
        let sym_w = eval_complex_at(&big_f_reparsed, "ω", w_probe, &[]);
        let num_w = numeric_fourier_integral(&f, "t", w_probe, half_len, 4000);
        assert!(
            (sym_w - num_w).abs() < quad_tol * (1.0 + num_w.abs()),
            "Fourier forward mismatch for `{src}` at ω={w_probe}: sym={sym_w}, num={num_w}, F={}",
            expr_to_latex(&big_f)
        );

        // Verify inverse_fourier(fourier(f)) == f numerically across multiple t points
        let f_back = inverse_fourier(&big_f, "ω", "t")
            .unwrap_or_else(|e| panic!("inverse_fourier failed on `{}` (from `{src}`): {e}", expr_to_latex(&big_f)));
        let f_back_reparsed = parse(&expr_to_latex(&f_back));
        let t_probes = if src.contains("rect") {
            vec![-1.3, -0.2, 0.1, 0.35, 0.65, 1.4]
        } else if src.contains("heaviside") {
            vec![-1.5, -0.3, 0.3, 1.2, 2.5]
        } else {
            vec![-2.1, -0.7, 0.0, 0.6, 1.9]
        };
        for tv in t_probes {
            let orig = eval_complex_at(&f, "t", tv, &[]);
            let back = eval_complex_at(&f_back_reparsed, "t", tv, &[]);
            assert!(
                (orig - back).abs() < 1e-9 * (1.0 + orig.abs()),
                "Fourier roundtrip mismatch for `{src}` at t={tv}: orig={orig}, back={back}, F={}, back={}",
                expr_to_latex(&big_f),
                expr_to_latex(&f_back)
            );
        }
    }

    // Distributional pairs: delta(t), delta(t - 2), 1, cos(3*t), sin(3*t)
    let fd0 = fourier(&parse("delta(t)"), "t", "ω").unwrap();
    assert!((eval_real_at(&fd0, "ω", 5.0, &[]) - 1.0).abs() < 1e-12);
    let fd0_back = inverse_fourier(&fd0, "ω", "t").unwrap();
    assert_eq!(fd0_back, Expr::Call("delta".into(), Box::new(Expr::Var("t".into()))));

    let fd2 = fourier(&parse("delta(t - 2)"), "t", "ω").unwrap();
    let v_fd2 = eval_complex_at(&fd2, "ω", 1.5, &[]);
    let exp_fd2 = Complex::new((-3.0_f64).cos(), (-3.0_f64).sin());
    assert!((v_fd2 - exp_fd2).abs() < 1e-12);
    let fd2_back = inverse_fourier(&fd2, "ω", "t").unwrap();
    assert!(expr_to_latex(&fd2_back).contains("\\delta"));

    // cos(3*t) and sin(3*t) roundtrip via delta pairs
    for src in ["cos(3*t)", "sin(3*t)", "1"] {
        let f = parse(src);
        let big_f = fourier(&f, "t", "ω").unwrap();
        let f_back = inverse_fourier(&big_f, "ω", "t").unwrap();
        for tv in [-1.2, 0.0, 0.7, 2.1] {
            let orig = eval_complex_at(&f, "t", tv, &[]);
            let back = eval_complex_at(&f_back, "ω", 0.0, &[("t", tv)]);
            assert!(
                (orig - back).abs() < 1e-9,
                "Fourier trig/const roundtrip mismatch for `{src}` at t={tv}: orig={orig}, back={back}"
            );
        }
    }

    // Domain errors for non-convergent Fourier transforms
    assert!(fourier(&parse("e^(2*abs(t))"), "t", "ω").is_err());
    assert!(fourier(&parse("e^(t^2)"), "t", "ω").is_err());
    assert!(fourier(&parse("1 / t^2"), "t", "ω").is_err());
}

// ============================================================================
// 4 & 8. Z-Transform & Inverse Z-Transform Table + Round-Trip Verification
// ============================================================================

#[test]
fn z_transform_table_forward_and_inverse_roundtrip_numerical() {
    let cases: &[(&str, f64)] = &[
        ("1", 5.0),
        ("heaviside(n)", 5.0),
        ("(1/2)^n", 5.0),
        ("2^n", 8.0),
        ("(-3/4)^n", 5.0),
        ("n", 5.0),
        ("n * (1/2)^n", 5.0),
        ("n * 2^n", 8.0),
        ("n^2 * (1/3)^n", 5.0),
        ("sin(pi/4 * n)", 5.0),
        ("cos(pi/3 * n)", 5.0),
        ("sin(n)", 5.0),
        ("cos(n)", 5.0),
        ("(1/2)^n * sin(pi/4 * n)", 5.0),
        ("(1/2)^n * cos(pi/3 * n)", 5.0),
        ("3 * (1/2)^n - 2 * (-1/3)^n + 5", 5.0),
    ];

    for &(src, z_probe) in cases {
        let f = parse(src);
        let big_z = z_transform(&f, "n", "z")
            .unwrap_or_else(|e| panic!("z_transform failed on `{src}`: {e}"));

        // Verify LaTeX round-trip & compare forward Z-transform to truncated sum
        let big_z_reparsed = parse(&expr_to_latex(&big_z));
        let sym_val = eval_real_at(&big_z_reparsed, "z", z_probe, &[]);
        let num_val = numeric_z_series(&f, "n", z_probe, 120);
        assert!(
            (sym_val - num_val).abs() < 1e-8 * (1.0 + num_val.abs()),
            "Z forward mismatch for `{src}` at z={z_probe}: sym={sym_val}, num={num_val}, X(z)={}",
            expr_to_latex(&big_z)
        );

        // Verify inverse_z_transform(z_transform(f, n, z), z, n) == f(n) for n = 0..=8
        let f_back = inverse_z_transform(&big_z, "z", "n").unwrap_or_else(|e| {
            panic!(
                "inverse_z_transform failed on `{}` (from `{src}`): {e}",
                expr_to_latex(&big_z)
            )
        });
        let f_back_reparsed = parse(&expr_to_latex(&f_back));
        for k in 0..=8 {
            let orig = eval_real_at(&f, "n", k as f64, &[]);
            let back = eval_real_at(&f_back_reparsed, "n", k as f64, &[]);
            assert!(
                (orig - back).abs() < 1e-8 * (1.0 + orig.abs()),
                "Z roundtrip mismatch for `{src}` at n={k}: orig={orig}, back={back}, X(z)={}, x[n]={}",
                expr_to_latex(&big_z),
                expr_to_latex(&f_back)
            );
        }
    }

    // Symbolic parameters in Z-transform: a^n, n*a^n, sin(w*n), cos(w*n)
    for &(src, params) in &[
        ("a^n", &[("a", 0.7)][..]),
        ("n * a^n", &[("a", 0.6)][..]),
        ("sin(w * n)", &[("w", 0.8)][..]),
        ("cos(w * n)", &[("w", 0.8)][..]),
    ] {
        let f = parse(src);
        let big_z = z_transform(&f, "n", "z").unwrap();
        let f_back = inverse_z_transform(&big_z, "z", "n").unwrap();
        for k in 0..=6 {
            let orig = eval_real_at(&f, "n", k as f64, params);
            let back = eval_real_at(&f_back, "n", k as f64, params);
            assert!(
                (orig - back).abs() < 1e-9 * (1.0 + orig.abs()),
                "symbolic Z roundtrip mismatch for `{src}` at n={k}: orig={orig}, back={back}"
            );
        }
    }

    // Unit impulse delta(n - 3) -> z^{-3} -> delta(n - 3)
    let zd = z_transform(&parse("delta(n - 3)"), "n", "z").unwrap();
    assert!((eval_real_at(&zd, "z", 2.0, &[]) - 0.125).abs() < 1e-12);
    let zd_back = inverse_z_transform(&zd, "z", "n").unwrap();
    assert!(expr_to_latex(&zd_back).contains("\\delta"));

    // Rational partial fractions in inverse Z: z / ((z - 1) * (z - 1/2)) = 2*(1 - (1/2)^n)
    let rz = inverse_z_transform(&parse("z / ((z - 1) * (z - 1/2))"), "z", "n").unwrap();
    for k in 0..=8 {
        let got = eval_real_at(&rz, "n", k as f64, &[]);
        let exp = 2.0 * (1.0 - 0.5_f64.powi(k));
        assert!((got - exp).abs() < 1e-9, "n={k}: got={got}, exp={exp}");
    }

    // Non-causal improper Z-transform must return Err
    assert!(inverse_z_transform(&parse("z^2 / (z - 1)"), "z", "n").is_err());
}

// ============================================================================
// 5. Numeric Signal Tools: FFT / IFFT (Radix-2 + Bluestein), Convolution, DFT
// ============================================================================

#[test]
fn fft_ifft_radix2_and_bluestein_arbitrary_lengths() {
    // Empty and length-1 edge cases
    assert!(fft(&[]).is_empty());
    assert!(ifft(&[]).is_empty());
    let single = vec![Complex::new(3.5, -1.25)];
    assert_eq!(fft(&single), single);
    assert_eq!(ifft(&single), single);

    // Test both power-of-2 (radix-2) and prime/composite non-power-of-2 (Bluestein) lengths
    for &n in &[2usize, 3, 4, 5, 7, 8, 12, 13, 16, 17, 30, 64, 100, 101] {
        let x: Vec<Complex> = (0..n)
            .map(|k| {
                let t = k as f64;
                Complex::new((0.37 * t).sin() + 0.5 * (1.13 * t).cos(), (0.71 * t).cos() - 0.2 * t / (n as f64))
            })
            .collect();

        let big_x = fft(&x);
        let reference = naive_dft(&x);
        assert_eq!(big_x.len(), n);

        // Compare against naive DFT
        for k in 0..n {
            assert!(
                (big_x[k] - reference[k]).abs() < 1e-10 * (1.0 + reference[k].abs()),
                "FFT mismatch for N={n} at k={k}: got={}, ref={}",
                big_x[k],
                reference[k]
            );
        }

        // Verify IFFT(FFT(x)) == x
        let x_rec = ifft(&big_x);
        for k in 0..n {
            assert!(
                (x_rec[k] - x[k]).abs() < 1e-11,
                "IFFT(FFT(x)) mismatch for N={n} at k={k}: got={}, orig={}",
                x_rec[k],
                x[k]
            );
        }

        // Verify Parseval's theorem: sum |x[k]|^2 == (1/N) sum |X[k]|^2
        let energy_time: f64 = x.iter().map(|c| c.norm_sqr()).sum();
        let energy_freq: f64 = big_x.iter().map(|c| c.norm_sqr()).sum::<f64>() / (n as f64);
        assert!(
            (energy_time - energy_freq).abs() < 1e-9 * (1.0 + energy_time),
            "Parseval failed for N={n}: time={energy_time}, freq={energy_freq}"
        );
    }
}

#[test]
fn convolution_direct_vs_fft_and_dft_of_sampled_expr() {
    assert!(convolve_direct(&[], &[Complex::ONE]).is_empty());
    assert!(convolve_fft(&[], &[Complex::ONE]).is_empty());

    for &(na, nb) in &[(1, 1), (3, 5), (13, 19), (37, 41), (64, 50)] {
        let a: Vec<Complex> = (0..na)
            .map(|k| Complex::new((k as f64 * 0.4).sin(), (k as f64 * 0.2).cos()))
            .collect();
        let b: Vec<Complex> = (0..nb)
            .map(|k| Complex::new((k as f64 * 0.7).cos(), -(k as f64 * 0.3).sin()))
            .collect();

        let direct = convolve_direct(&a, &b);
        let via_fft = convolve_fft(&a, &b);
        assert_eq!(direct.len(), na + nb - 1);
        assert_eq!(via_fft.len(), na + nb - 1);
        for k in 0..direct.len() {
            assert!(
                (direct[k] - via_fft[k]).abs() < 1e-10 * (1.0 + direct[k].abs()),
                "convolution mismatch for ({na}, {nb}) at k={k}: direct={}, fft={}",
                direct[k],
                via_fft[k]
            );
        }
    }

    // DFT of sampled expression: cos(2*pi*3*t) + 0.5*sin(2*pi*7*t) with N=32, dt=1/32
    let sig = parse("cos(2*pi*3*t) + 0.5*sin(2*pi*7*t)");
    let n = 32usize;
    let spec = dft_expr(&sig, "t", 0.0, 1.0 / (n as f64), n, &HashMap::new()).unwrap();
    assert_eq!(spec.len(), n);
    // Bin 3 and Bin 29 should have magnitude N/2 = 16; Bin 7 and Bin 25 magnitude N/4 = 8; others ~0
    for (k, &val) in spec.iter().enumerate() {
        let expected_mag = match k {
            3 | 29 => 16.0,
            7 | 25 => 8.0,
            _ => 0.0,
        };
        assert!(
            (val.abs() - expected_mag).abs() < 1e-10,
            "DFT bin {k}: got |X[k]|={}, expected {expected_mag}",
            val.abs()
        );
    }

    // Prime-length DFT of sampled pure complex tone e^{i*2*pi*4*t} for N=17
    let tone = parse("e^(i*2*pi*4*t)");
    let spec17 = dft_expr(&tone, "t", 0.0, 1.0 / 17.0, 17, &HashMap::new()).unwrap();
    for (k, &val) in spec17.iter().enumerate() {
        let expected = if k == 4 { 17.0 } else { 0.0 };
        assert!((val.abs() - expected).abs() < 1e-10, "bin {k}: got {}", val.abs());
    }

    // Invalid n == 0 must return Err
    assert!(dft_expr(&sig, "t", 0.0, 0.1, 0, &HashMap::new()).is_err());
}

// ============================================================================
// 6. ODE Solver Integration: Constant-Coefficient IVPs via Laplace Transform
// ============================================================================

#[test]
fn ode_solver_laplace_ivp_and_discontinuous_forcing() {
    // 1. Compare dsolve_laplace against dsolve on standard constant-coefficient IVPs
    let ivp_cases: &[(&str, &[(f64, usize, f64)], &[f64])] = &[
        // First order: y' + 2y = e^(-t), y(0) = 3 -> e^(-t) + 2 e^(-2t)
        ("y' + 2*y = e^(-t)", &[(0.0, 0, 3.0)], &[0.0, 0.5, 1.5, 3.0]),
        // Underdamped 2nd order: y'' + 2y' + 5y = 0, y(0)=1, y'(0)=1 -> e^{-t}(cos(2t) + sin(2t))
        ("y'' + 2*y' + 5*y = 0", &[(0.0, 0, 1.0), (0.0, 1, 1.0)], &[0.0, 0.4, 1.2, 2.5]),
        // Resonance: y'' + y = cos(t), y(0)=0, y'(0)=0 -> (1/2) t sin(t)
        ("y'' + y = cos(t)", &[(0.0, 0, 0.0), (0.0, 1, 0.0)], &[0.0, 0.7, 1.8, 3.1]),
        // Repeated real root: y'' - 2y' + y = e^t, y(0)=1, y'(0)=2
        ("y'' - 2*y' + y = e^t", &[(0.0, 0, 1.0), (0.0, 1, 2.0)], &[0.0, 0.5, 1.2, 2.0]),
        // Nonzero initial point t0 = 1: y' + y = 0, y(1) = 2 -> 2 e^{-(t - 1)}
        ("y' + y = 0", &[(1.0, 0, 2.0)], &[1.0, 1.5, 2.5]),
    ];

    for &(eq_str, ics, t_probes) in ivp_cases {
        let eq = parse(eq_str);
        let sol_lap = dsolve_laplace(&eq, "y", "t", ics)
            .unwrap_or_else(|e| panic!("dsolve_laplace failed on `{eq_str}`: {e}"));
        let sol_std = dsolve(&eq, "y", "t", ics)
            .unwrap_or_else(|e| panic!("dsolve failed on `{eq_str}`: {e}"));
        let rhs_lap = sol_lap.rhs().unwrap();
        let rhs_std = sol_std.rhs().unwrap();

        for &tv in t_probes {
            let v_lap = eval_real_at(rhs_lap, "t", tv, &[]);
            let v_std = eval_real_at(rhs_std, "t", tv, &[]);
            assert!(
                (v_lap - v_std).abs() < 1e-8 * (1.0 + v_std.abs()),
                "Laplace vs standard ODE mismatch on `{eq_str}` at t={tv}: lap={v_lap}, std={v_std}"
            );
        }
    }

    // 2. Discontinuous Heaviside forcing (solved by both dsolve_laplace and dsolve fallback!):
    // y'' + y = heaviside(t - 1), y(0) = 0, y'(0) = 0 -> (1 - cos(t - 1)) * heaviside(t - 1)
    let eq_step = parse("y'' + y = heaviside(t - 1)");
    let ics_zero = &[(0.0, 0, 0.0), (0.0, 1, 0.0)];
    let sol_step = dsolve(&eq_step, "y", "t", ics_zero).unwrap();
    let rhs_step = sol_step.rhs().unwrap();
    for tv in [0.2, 0.8, 1.5, 2.7, 4.0] {
        let got = eval_real_at(rhs_step, "t", tv, &[]);
        let exp = if tv >= 1.0 { 1.0 - (tv - 1.0).cos() } else { 0.0 };
        assert!(
            (got - exp).abs() < 1e-9,
            "Heaviside IVP mismatch at t={tv}: got={got}, exp={exp}"
        );
    }

    // 3. Dirac delta impulse forcing (solved by both dsolve_laplace and dsolve fallback!):
    // y'' + 4y = delta(t - 1), y(0) = 0, y'(0) = 0 -> (1/2) sin(2*(t - 1)) * heaviside(t - 1)
    let eq_imp = parse("y'' + 4*y = delta(t - 1)");
    let sol_imp = dsolve(&eq_imp, "y", "t", ics_zero).unwrap();
    let rhs_imp = sol_imp.rhs().unwrap();
    for tv in [0.3, 0.9, 1.4, 2.2, 3.5] {
        let got = eval_real_at(rhs_imp, "t", tv, &[]);
        let exp = if tv >= 1.0 {
            0.5 * (2.0 * (tv - 1.0)).sin()
        } else {
            0.0
        };
        assert!(
            (got - exp).abs() < 1e-9,
            "Dirac impulse IVP mismatch at t={tv}: got={got}, exp={exp}"
        );
    }
}

// ============================================================================
// Reviewer Findings: Hyperbolic*Trig, Trig/Hyp Powers, Pow-Base LaTeX, Output Simplification
// ============================================================================

#[test]
fn laplace_hyperbolic_trig_products_and_trig_hyp_powers_numeric_and_roundtrip() {
    let cases: &[(&str, f64, &[f64])] = &[
        (r"\sinh(t)\cos(t)", 4.0, &[0.2, 0.9, 1.7]),
        (r"\cosh(t)\sin(2t)", 4.0, &[0.2, 0.9, 1.7]),
        (r"\sinh(2t)\sin(3t)", 5.0, &[0.2, 0.8, 1.5]),
        (r"\cosh(2t)\cos(t)", 5.0, &[0.2, 0.8, 1.5]),
        (r"\sinh(t)\cosh(2t)", 6.0, &[0.1, 0.7, 1.3]),
        (r"e^{-t}\sinh(t)\cos(t)", 4.0, &[0.2, 0.9, 1.7]),
        (r"t\sinh(t)\cos(t)", 4.5, &[0.2, 0.9, 1.6]),
        (r"\sin^{2}(t)", 4.0, &[0.2, 1.0, 2.3]),
        (r"\cos^{2}(3t)", 4.0, &[0.2, 1.0, 2.3]),
        (r"\sin^{3}(t)", 4.0, &[0.2, 1.0, 2.3]),
        (r"\cos^{3}(t)", 4.0, &[0.2, 1.0, 2.3]),
        (r"\sinh^{2}(t)", 5.0, &[0.1, 0.7, 1.4]),
        (r"\cosh^{2}(t)", 5.0, &[0.1, 0.7, 1.4]),
        (r"t\sin^{2}(t)", 4.0, &[0.2, 1.0, 2.1]),
        (r"t^{2}\cos^{2}(t)", 4.5, &[0.2, 1.0, 2.0]),
        (r"\sin(2t)\cos(3t)", 4.0, &[0.2, 1.0, 2.2]),
    ];

    for &(src, s_probe, t_probes) in cases {
        let f = parse(src);
        let big_f = laplace(&f, "t", "s")
            .unwrap_or_else(|e| panic!("laplace failed on `{src}`: {e}"));
        let big_f_ltx = expr_to_latex(&big_f);
        let big_f_reparsed = parse(&big_f_ltx);

        // Verify forward transform against numerical Laplace integral
        let sym_val = eval_real_at(&big_f_reparsed, "s", s_probe, &[]);
        let num_val = numeric_laplace_integral(&f, "t", s_probe, 30.0, 4000);
        assert!(
            (sym_val - num_val).abs() < 1e-5 * (1.0 + num_val.abs()),
            "forward mismatch for `{src}` at s={s_probe}: sym={sym_val}, num={num_val}, F={big_f_ltx}"
        );

        // Verify inverse_laplace(laplace(f)) == f numerically
        let f_back = inverse_laplace(&big_f, "s", "t")
            .unwrap_or_else(|e| panic!("inverse_laplace failed on `{big_f_ltx}` (from `{src}`): {e}"));
        let f_back_reparsed = parse(&expr_to_latex(&f_back));
        for &tv in t_probes {
            let orig = eval_real_at(&f, "t", tv, &[]);
            let back = eval_real_at(&f_back_reparsed, "t", tv, &[]);
            assert!(
                (orig - back).abs() < 1e-8 * (1.0 + orig.abs()),
                "roundtrip mismatch for `{src}` at t={tv}: orig={orig}, back={back}, F={big_f_ltx}"
            );
        }
    }
}

#[test]
fn latex_formatter_parenthesizes_fraction_negative_compound_pow_bases_and_roundtrips() {
    // 1. iztrans of z^2 / (z - 0.5)^2 must parenthesize (1/2)^n
    let iz = inverse_z_transform(&parse(r"\frac{z^{2}}{(z-0.5)^{2}}"), "z", "n").unwrap();
    let iz_ltx = expr_to_latex(&iz);
    assert!(
        iz_ltx.contains(r"\left(\frac{1}{2}\right)^{n}"),
        "expected parenthesized fraction base in `{iz_ltx}`"
    );
    assert!(
        !iz_ltx.contains(r"\frac{1}{2}^{n}"),
        "unparenthesized fraction base found in `{iz_ltx}`"
    );
    let iz_reparsed = parse(&iz_ltx);
    for k in 0..=6 {
        let got = eval_real_at(&iz_reparsed, "n", k as f64, &[]);
        let exp = (1.0 + k as f64) * 0.5_f64.powi(k);
        assert!((got - exp).abs() < 1e-12, "n={k}: got={got}, exp={exp}");
    }

    // 2. General formatter: fraction, negative, compound, and radical bases in Pow
    let cases: &[(&str, &str, f64, f64)] = &[
        ("(1/3)^n", r"\left(\frac{1}{3}\right)^{n}", 3.0, 1.0 / 27.0),
        ("(-2)^n", r"\left(-2\right)^{n}", 3.0, -8.0),
        ("(x + 1)^2", r"\left(x + 1\right)^{2}", 4.0, 25.0),
        ("sqrt(x)^3", r"\left(\sqrt{x}\right)^{3}", 4.0, 8.0),
    ];
    for &(src, expected_sub, val, expected_num) in cases {
        let var = if src.contains('n') { "n" } else { "x" };
        let e = parse(src);
        let ltx = expr_to_latex(&e);
        assert!(
            ltx.contains(expected_sub),
            "for `{src}`, expected `{expected_sub}` in `{ltx}`"
        );
        let reparsed = parse(&ltx);
        let got = eval_real_at(&reparsed, var, val, &[]);
        assert!((got - expected_num).abs() < 1e-12, "roundtrip `{ltx}`: got={got}, exp={expected_num}");
    }
}

#[test]
fn laplace_simplified_output_heaviside_shift_and_t_cos() {
    // heaviside(t-1)*(t-1)^2 -> 2 e^{-s} / s^3 (compact single fraction, not 4 expanded terms)
    let h1 = laplace(&parse("heaviside(t-1)*(t-1)^2"), "t", "s").unwrap();
    let h1_ltx = expr_to_latex(&h1);
    assert_eq!(h1_ltx, r"\frac{2e^{-s}}{s^{3}}", "got `{h1_ltx}`");
    assert!(
        (eval_real_at(&parse(&h1_ltx), "s", 2.0, &[]) - 2.0 * (-2.0_f64).exp() / 8.0).abs() < 1e-12
    );

    // Also when user passes expanded (t^2 - 2t + 1)*heaviside(t-1)
    let h2 = laplace(&parse("(t^2 - 2*t + 1)*heaviside(t-1)"), "t", "s").unwrap();
    assert_eq!(expr_to_latex(&h2), r"\frac{2e^{-s}}{s^{3}}");

    // t*cos(2t) -> (s^2 - 4) / (s^2 + 4)^2 (no leading double negation `-\frac{-s^2+4}{...}`)
    let tc = laplace(&parse(r"t\cos(2t)"), "t", "s").unwrap();
    let tc_ltx = expr_to_latex(&tc);
    assert_eq!(tc_ltx, r"\frac{s^{2} - 4}{\left(s^{2} + 4\right)^{2}}", "got `{tc_ltx}`");
    let num_val = numeric_laplace_integral(&parse("t*cos(2*t)"), "t", 3.0, 30.0, 4000);
    let sym_val = eval_real_at(&parse(&tc_ltx), "s", 3.0, &[]);
    assert!((sym_val - num_val).abs() < 1e-6);

    // sin^2(t) -> 2 / (s * (s^2 + 4))
    let s2 = laplace(&parse(r"\sin^{2}(t)"), "t", "s").unwrap();
    let s2_ltx = expr_to_latex(&s2);
    assert_eq!(s2_ltx, r"\frac{2}{s \cdot \left(s^{2} + 4\right)}", "got `{s2_ltx}`");
    let num_s2 = numeric_laplace_integral(&parse("sin(t)^2"), "t", 3.0, 30.0, 4000);
    let sym_s2 = eval_real_at(&parse(&s2_ltx), "s", 3.0, &[]);
    assert!((sym_s2 - num_s2).abs() < 1e-6);
}

