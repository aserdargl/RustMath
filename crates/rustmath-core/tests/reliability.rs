use rustmath_core::*;
use std::collections::HashMap;

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}
fn at(e: &Expr, x: f64) -> Result<f64, String> {
    eval(e, &HashMap::from([("x".into(), x)]))
}
#[test]
fn exact_calculus_coefficients() {
    let expansion = taylor_series(&expr("exp(x)"), "x", 0., 35).unwrap();
    let text = expr_to_latex(&expansion);
    assert!(text.contains(r"\frac{1}{120}"), "{text}");
    assert!(text.contains(&BigInt::factorial(35).to_string()), "{text}");
    let shifted = taylor_series(&expr("exp(x)"), "x", 1., 2).unwrap();
    assert!(expr_to_latex(&shifted).contains("exp"));
    let integral = symbolic_integrate(&expr("1/(x^3-1)"), "x").unwrap();
    let text = expr_to_latex(&integral);
    assert!(text.contains(r"- \frac{1}{6}") && text.contains(r"\sqrt"), "{text}");
    assert!(!text.contains("+ -"), "{text}");
    for x in [-2., -0.5, 0.25, 2.] {
        let h = 1e-5;
        let slope = (at(&integral, x+h).unwrap() - at(&integral, x-h).unwrap()) / (2.*h);
        assert!((slope - 1./(x*x*x-1.)).abs() < 1e-8);
    }
}

#[test]
fn symbolic_powers_and_families() {
    for point in [LimitPoint::PosInfinity, LimitPoint::NegInfinity] {
        assert_eq!(symbolic_limit(&expr("(1+1/x)^x"), "x", point).to_latex(), "e");
        assert_eq!(symbolic_limit(&expr("(1+2/x)^x"), "x", point).to_latex(), "e^{2}");
    }
    let solve = |s| solve_equation_steps(&expr(s), "x").unwrap().result_latex;
    assert_eq!(solve("2^x=8"), "x = 3");
    assert_eq!(solve("1/8=2^x"), "x = -3");
    assert!(solve("2^x=3").contains(r"\ln"));
    assert_eq!(solve("sin(x)=2"), r"\emptyset");
    let sine = solve("sin(x)=1/2");
    assert!(sine.contains(r"\frac{\pi}{6}") && sine.contains(r"\frac{5\pi}{6}"));
    assert_eq!(sine.matches(r"2k\pi").count(), 2);
    assert_eq!(solve("x^2+1=0"), r"x_{1,2} = \pm i");
}

#[test]
fn calculus_preserves_values_and_domains() {
    for source in ["log(x)", "log(2*x+1)", "x*sin(x)", "1/(x^2+2)", "exp(x)"] {
        let f = expr(source);
        let primitive = symbolic_integrate(&f, "x").unwrap();
        let derivative = differentiate(&primitive, "x").unwrap();
        for i in 1..=12 {
            let x = i as f64 / 4.;
            assert!((at(&derivative, x).unwrap()-at(&f, x).unwrap()).abs() < 1e-10, "{source}");
        }
    }
    let mut ctx = AssumptionContext::new();
    ctx.assume("x", Assumption::Positive);
    assert_eq!(simplify_with_assumptions(&expr("exp(ln(x))"), &ctx), expr("x"));
    assert_ne!(simplify_with_assumptions(&expr("exp(log(x))"), &ctx), expr("x"));
    for i in -4..=4 {
        let f = expr(&format!("({i}*x+1)^2+1*ln(x)"));
        let reduced = simplify(&f);
        for j in 1..=10 {
            let x = j as f64 / 3.;
            assert!((at(&reduced, x).unwrap()-at(&f, x).unwrap()).abs() < 1e-10);
        }
        assert!(at(&reduced, 0.).is_err());
    }
}

#[test]
fn generated_parser_inputs_do_not_panic() {
    let fragments = ["x", "π", "^", "{", "}", "(", ")", "1.", "-", "/", r"\sqrt", r"\frac", "😊"];
    let mut seed = 42u32;
    for _ in 0..512 {
        let mut input = String::new();
        for _ in 0..16 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            input.push_str(fragments[seed as usize % fragments.len()]);
        }
        let _ = mathlist_to_expr(&parse_auto(&input));
    }
}

#[test]
fn function_powers() {
    for s in [r"\sin^2(x)", r"\sin(x)^2", "sin(x)^2"] {
        assert_eq!(at(&expr(s), 2.).unwrap(), 2f64.sin().powi(2), "{s}");
    }
}
#[test]
fn invalid_real_values() {
    for s in ["0/0", "0^{-1}", r"\sqrt{-1}", r"\ln(-1)"] {
        assert!(at(&expr(s), 0.).is_err(), "{s}");
        assert!(at(&simplify(&expr(s)), 0.).is_err(), "{s}");
    }
}
#[test]
fn small_coefficients() {
    let f = expr("1e-13*x+1");
    assert_eq!(at(&simplify(&f), 1e13), Ok(2.));
    let d = differentiate(&f, "x").unwrap();
    assert_eq!(at(&d, 1.), Ok(1e-13));
    assert_ne!(expr_to_latex(&d), "0");
}
#[test]
fn poles() {
    for s in ["1/x^2", "1/x^4"] {
        assert!(matches!(
            symbolic_limit(&expr(s), "x", LimitPoint::Finite(0.)),
            LimitResult::PosInfinity
        ));
    }
}

#[test]
fn notation_roundtrip() {
    for s in [
        r"\sin(x)/x",
        r"(1-\cos(x))/x^2",
        r"\sin^2(x)+\cos^2(x)",
        "(x^2)^3",
        "(-2)^2",
    ] {
        let e = expr(s);
        let text = expr_to_latex(&e);
        assert_eq!(at(&e, 2.), at(&expr(&text), 2.), "{s} -> {text}");
    }
    assert_eq!(at(&expr(r"\sin(x)/x"), 2.), Ok(2f64.sin() / 2.));
    for s in ["1e999", "1e-999"] {
        assert!(mathlist_to_expr(&parse_auto(s)).is_err(), "{s}");
    }
}

#[test]
fn decimal_precision() {
    assert_eq!(
        Rational::from_decimal("1e-13"),
        Rational::new(1, 10_000_000_000_000)
    );
    assert_eq!(
        evaluate_latex("1.0000000000000001-1", &HashMap::new()).unwrap(),
        Number::fraction(1, 10_000_000_000_000_000).unwrap()
    );
    assert_eq!(Rational::new(1, i128::MIN), None);
    assert!(Rational::from_decimal("1e-999").is_none());
    assert_eq!(at(&simplify(&expr("sin(1e-13)")), 0.), Ok(1e-13));
}

#[test]
fn domain_guards() {
    for (s, x) in [
        ("x/x", 0.),
        ("0/x", 0.),
        ("(x^2-1)/(x-1)", 1.),
        ("0*(1/x)", 0.),
        ("exp(ln(x))", -1.),
        ("sqrt(x)-sqrt(x)", -1.),
    ] {
        assert!(at(&simplify(&expr(s)), x).is_err(), "{s}");
    }
    let mut ctx = AssumptionContext::new();
    ctx.assume("x", Assumption::NonZero);
    assert_eq!(simplify_with_assumptions(&expr("x/x"), &ctx), Expr::Num(1.));
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-10 * expected.abs().max(1.),
        "{actual} vs {expected}"
    );
}
#[test]
fn generated_polynomial_calculus() {
    for a in 1..=25 {
        for b in 1..=40 {
            let s = format!("{a}*x^2+{b}*x");
            let e = expr(&s);
            let x = (b - 20) as f64 / 7.;
            let (a, b) = (a as f64, b as f64);
            let y = a * x * x + b * x;
            close(at(&expr(&expr_to_latex(&e)), x).unwrap(), y);
            close(at(&simplify(&e), x).unwrap(), y);
            close(
                at(&differentiate(&e, "x").unwrap(), x).unwrap(),
                2. * a * x + b,
            );
            let integral = symbolic_integrate(&e, "x").unwrap();
            close(
                at(&integral, x).unwrap() - at(&integral, 0.).unwrap(),
                a * x.powi(3) / 3. + b * x * x / 2.,
            );
            let LimitResult::Finite(l) = symbolic_limit(&e, "x", LimitPoint::Finite(x)) else {
                panic!("{s}")
            };
            close(l, y);
        }
    }
}
#[test]
fn generated_numeric_and_conversion_checks() {
    for i in 1..=1000 {
        let a = i as f64;
        let m = Matrix::new(vec![vec![a, 2.], vec![3., a + 1.]]).unwrap();
        close(m.determinant().unwrap(), a * (a + 1.) - 6.);
        let q = eval_quantity(&expr(&format!("{i} [m]")), &HashMap::new()).unwrap();
        close(q.convert_to("mm").unwrap(), a * 1000.);
        let roots = find_roots(&expr(&format!("3*x-{i}")), "x", &HashMap::new());
        assert_eq!(roots.len(), 1);
        close(roots[0], a / 3.);
        let source = format!("{i}e-14");
        assert_eq!(
            Rational::from_decimal(&source),
            Rational::new(i, 100_000_000_000_000)
        );
        assert_eq!(
            generate_code(
                &parse_auto(&format!(r"\sin({i})^2")),
                TargetLang::PythonNumpy
            ),
            format!("np.sin({i})**2")
        );
    }
}

#[test]
fn symbolic_rules() {
    for name in ["arccos", "cot", "sec", "csc"] {
        let f = expr(&format!("{name}(2*x)"));
        let d = differentiate(&f, "x").unwrap();
        let h = 1e-6;
        let reference = (at(&f, 0.3 + h).unwrap() - at(&f, 0.3 - h).unwrap()) / (2. * h);
        assert!((at(&d, 0.3).unwrap() - reference).abs() < 1e-7, "{name}");
    }
    assert!(matches!(
        symbolic_limit(&expr("1e-20/x^2"), "x", LimitPoint::Finite(0.)),
        LimitResult::PosInfinity
    ));
    assert!(matches!(
        symbolic_limit(&expr("x^3/x^2"), "x", LimitPoint::Finite(0.)),
        LimitResult::Finite(0.)
    ));
    assert!(at(&expr(&simplify_steps(&expr("x/x")).result_latex), 0.).is_err());
}

#[test]
fn solver_failure_modes() {
    for solve in [
        solve_ode_rk45::<fn(f64, &[f64]) -> Vec<f64>>,
        solve_ode_stiff_bdf,
    ] {
        assert!(solve(|_, _| vec![], 0., 1., &[1.], 1e-6, 1e-9, 10).is_err());
        assert!(solve(|_, _| vec![1.], 0., 1., &[1.], 1e-6, 1e-9, 1).is_err());
        assert!(solve(|_, _| vec![f64::NAN], 0., 1., &[1.], 1e-6, 1e-9, 100).is_err());
        let result = solve(|_, _| vec![1.], 1., 0., &[1.], 1e-6, 1e-9, 100).unwrap();
        close(result.ys.last().unwrap()[0], 0.);
    }
    assert!(solve_ode_scalar_formula("1/y", "t", "y", 0., 1., 0.).is_err());
    assert!(
        solve_nonlinear_system(
            |x| if x[0] == 1. { vec![1.] } else { vec![] },
            &[1.],
            1e-9,
            10
        )
        .is_err()
    );
    assert_eq!(
        find_roots(&expr("x-1e-13"), "x", &HashMap::new()),
        vec![1e-13]
    );
    assert!(find_roots(&expr("1/(x-0.123)"), "x", &HashMap::new()).is_empty());
}

#[test]
fn batch_isolation() {
    let vars = HashMap::from([("x".into(), 3.), ("a".into(), 2.)]);
    let batch = eval_batch(&expr("a/x"), "x", &[-1., 0., 1.], &vars);
    assert_eq!(batch[0], Ok(-2.));
    assert!(batch[1].is_err());
    assert_eq!(batch[2], Ok(2.));
    assert_eq!(vars["x"], 3.);
}

#[test]
fn interval_and_expansion_limits() {
    let point = Interval::point(f64::MAX).unwrap();
    assert_eq!(point.midpoint(), f64::MAX);
    assert!(point.powi(i32::MIN).is_none());
    let f = expr("(a+b+c+d+e+f+g+h)^16");
    assert!(matches!(simplify(&f), Expr::Pow(..)));
}

#[test]
fn tiny_taylor_and_limit() {
    let f = expr("1e-13*x");
    let expansion = taylor_series(&f, "x", 0., 1).unwrap();
    assert_eq!(at(&expansion, 1.), Ok(1e-13));
    assert_ne!(
        symbolic_limit(&f, "x", LimitPoint::Finite(1.)).to_latex(),
        "0"
    );
}

#[test]
fn lean_powers_follow_cas() {
    for source in [r"\sin(x)^2", r"\sin^2(x)"] {
        let lean = to_lean4(&parse_auto(source));
        assert!(
            lean.starts_with("(Real.sin ") && lean.ends_with(") ^ (2)"),
            "{lean}"
        );
    }
}
