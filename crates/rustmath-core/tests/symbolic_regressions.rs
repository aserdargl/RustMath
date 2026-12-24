//! Reference values from elementary identities, direct substitution and mpmath.
use rustmath_core::{
    Expr,
    LimitPoint::{self, *},
    algebra::factor_full,
    calculus::{closed_form::closed_form, primitive_latex, taylor_series},
    eval, eval_quantity, expr_to_latex, mathlist_to_expr, parse_auto,
    parser::parse_algebra,
    poly::{MultiPoly, UniPoly},
    series::symbolic_sum_latex,
    sets::evaluate_set_latex,
    solve_equation_steps, symbolic_integrate, symbolic_limit_exact,
    transforms::laplace,
    units::{Quantity, parse_unit},
};
fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}
fn number(s: &str) -> Result<f64, String> {
    eval(&expr(s), &Default::default())
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 2e-11 * (1. + b.abs()), "{a} != {b}");
}
fn limit(s: &str, p: LimitPoint) -> String {
    symbolic_limit_exact(&expr(s), "x", p).to_latex()
}
fn factor(s: &str) -> Expr {
    factor_full(&mathlist_to_expr(&parse_algebra(s)).unwrap()).unwrap()
}

#[test]
fn difference_of_squares() {
    // Two successive applications of (a-b)(a+b)=a²-b².
    assert_eq!(
        expr_to_latex(&factor("x^2-y^2")),
        r"\left(x - y\right) \cdot \left(x + y\right)"
    );
    assert_eq!(
        expr_to_latex(&factor("x^4-y^4")),
        r"\left(x - y\right) \cdot \left(x + y\right) \cdot \left(x^{2} + y^{2}\right)"
    );
    assert!(!matches!(factor("x^2+y^2"), Expr::Mul(..)));
    assert!(factor_full(&expr("sin(x)+y")).is_none());
}

#[test]
fn divergence_proofs() {
    // Power integral test on one side, without principal values.
    for s in [
        r"\int_{-1}^1\frac1x dx",
        r"\int_{-1}^1\frac1{x^2}dx",
        r"\int_0^1 x^{-1.5}dx",
        r"\int_0^\infty\frac1x dx",
        r"\int_{-\infty}^\infty x dx",
        r"\int_0^1\frac1{x-1/2}dx",
        r"\int_0^2\frac1{(x-1)^2}dx",
        r"\int_1^\infty\frac{1}{x}dx",
        r"\sum_{n=1}^\infty\sin n",
    ] {
        let reason = number(s).unwrap_err();
        assert!(
            reason.contains("ıraksak") && reason.contains('('),
            "{s}: {reason}"
        );
    }
    assert!(
        number(r"\sum_{n=1}^\infty\sin(n^2)")
            .unwrap_err()
            .contains("karar verilemedi")
    );
}

#[test]
fn oscillation_requires_proof() {
    for (s, p) in [
        ("sin(1/x)", Finite(0.)),
        ("x*sin(x)", PosInfinity),
        ("cos(1/(x-2))", Left(2.)),
        ("3*cos(x^2)", NegInfinity),
        ("sin(e^x)", PosInfinity),
        ("sqrt(x)*cos(ln(x))", PosInfinity),
    ] {
        assert!(limit(s, p).contains("mevcut değil"), "{s}");
    }
    assert_eq!(limit("(x+sin(x))/x", PosInfinity), "1");
    assert_eq!(limit("x*sin(1/x)", Finite(0.)), "0");
    assert!(limit("a*sin(x)", PosInfinity).contains("karar verilemedi"));
}

#[test]
fn guard_is_a_condition() {
    let f = symbolic_integrate(&expr(r"\frac{1}{\sqrt{x}+\sqrt[3]{x}}"), "x").unwrap();
    let display = primitive_latex(&f);
    assert!(
        !display.contains(r"\frac{0}") && display.contains(r"\ne 0"),
        "{display}"
    );
    let at = |t| eval(&f, &[("x".into(), t)].into());
    assert!(at(0.).is_err());
    // x=t^6, primitive is 2t³-3t²+6t-6 ln(t+1).
    close(at(64.).unwrap() - at(1.).unwrap(), 11. - 6. * 1.5_f64.ln());
}

#[test]
fn distant_poles_block_endpoint_subtraction() {
    for s in [
        r"\int_0^\infty\frac1{(x-20)^2}dx",
        r"\int_{-\infty}^\infty\frac1{(x-50)^2}dx",
        r"\int_{-\infty}^0\frac1{x^2+140x+4900}dx",
        r"\int_0^\infty\frac1{x^2-2000}dx",
    ] {
        assert!(number(s).unwrap_err().contains("kutup"), "{s}");
        assert!(closed_form(&expr(s)).is_none());
    }
    assert!(
        number(r"\int_0^\infty\frac{1}{\sin x+2}dx")
            .unwrap_err()
            .contains("karar verilemedi")
    );
    close(number(r"\int_0^\infty\frac1{(x+20)^2}dx").unwrap(), 0.05);
    close(
        number(r"\int_0^{2\pi}\frac{1}{2+\cos x}dx").unwrap(),
        2. * std::f64::consts::PI / 3_f64.sqrt(),
    );
}

#[test]
fn charge_grouping_and_temperature_scales() {
    let q = |s| eval_quantity(&expr(s), &Default::default());
    close(q("1 [A*s]").unwrap().convert_to("C").unwrap(), 1.);
    close(
        Quantity::with_unit(1., "W/(m*K)")
            .unwrap()
            .convert_to("kg*m/s^3/K")
            .unwrap(),
        1.,
    );
    close(
        Quantity::with_unit(9., "degF^2")
            .unwrap()
            .convert_to("K^2")
            .unwrap(),
        25. / 9.,
    );
    close(
        Quantity::with_unit(0., "degC")
            .unwrap()
            .convert_to("K")
            .unwrap(),
        273.15,
    );
    assert!(q("sqrt(-4 [m^2])").is_err());
    assert!(q("(20 [degC])^2").is_err());
    assert!(q("(20 [degC])*2").is_err());
    assert!(parse_unit("W/(m*K").is_err());
    assert!(parse_unit("K^-2147483648").is_err());
}

#[test]
fn inverse_function_superscript() {
    use std::f64::consts::*;
    for (s, w) in [
        (r"\sin^{-1}(1)", FRAC_PI_2),
        (r"\cos^{-1}(0)", FRAC_PI_2),
        (r"\tan^{-1}(1)", FRAC_PI_4),
        (r"\sin^{2}(1)", 1_f64.sin().powi(2)),
        (r"(\sin(1))^{-1}", 1. / 1_f64.sin()),
    ] {
        close(number(s).unwrap(), w);
    }
    assert!(!number(r"\sin^{-1}(2)").is_ok_and(f64::is_finite));
}

#[test]
fn competing_rates_and_parameters() {
    for (s, w) in [
        ("2^x/3^x", "0"),
        ("e^(x^2)/e^x", r"\infty"),
        ("2^(2*x)/4^x", "1"),
        ("(1+a/x)^x", "e^{a}"),
        ("sqrt(4*x^2+x)-2*x", r"\frac{1}{4}"),
    ] {
        assert_eq!(limit(s, PosInfinity), w, "{s}");
    }
    assert_eq!(
        limit("(a^x-b^x)/x", Finite(0.)),
        r"\ln\left(a\right) - \ln\left(b\right)"
    );
    assert_eq!(limit("x*floor(1/x)", Finite(0.)), "1");
    assert!(limit("a^x/b^x", PosInfinity).contains("karar verilemedi"));
    let mut e = expr("x");
    for _ in 0..50 {
        e = Expr::Call("sin".into(), Box::new(e));
    }
    assert!(
        symbolic_limit_exact(&e, "x", Finite(0.))
            .to_latex()
            .contains("karar verilemedi")
    );
}

#[test]
fn split_by_local_order() {
    // Power primitives on either side, then mpmath.quad at 45 digits.
    for (s, w) in [
        (r"\int_0^3\frac1{(x-1)^{2/3}}dx", 3. * (1. + 2_f64.cbrt())),
        (r"\int_0^2\frac1{\sqrt{|x-1|}}dx", 4.),
        (r"\int_0^1\frac{\sin x}{\sqrt x}dx", 0.6205366034467622),
        (r"\int_0^1\frac{\sin(11x)}{\sqrt x}dx", 0.3815058347209965),
        (r"\int_0^3\frac{x-1}{x-1}dx", 3.),
        (r"\int_0^1 e^{0.5}dx", std::f64::consts::E.sqrt()),
        (r"\int_0^1\frac{1}{x^{0.99}}dx", 100.),
        (
            r"\int_0^1\frac{1}{\sqrt{x}+\sqrt[3]{x}}dx",
            5. - 6. * 2_f64.ln(),
        ),
        (
            r"\int_0^2\frac{1}{\sqrt{|x^2-2|}}dx",
            std::f64::consts::FRAC_PI_2 + 2_f64.sqrt().acosh(),
        ),
    ] {
        close(number(s).unwrap(), w);
    }
    assert!(
        number(r"\int_0^2\frac1{\sqrt{x-1}}dx")
            .unwrap_err()
            .contains("karar verilemedi")
    );
}

#[test]
fn sum_formulas() {
    let f = expr(r"\sum_{n=1}^\infty\frac{\cos n}{n}");
    let closed = closed_form(&f).unwrap();
    close(closed.value, 0.04201950582536896);
    assert!(!closed.recognised && closed.latex.contains(r"\sin"));
    for p in 0..=8 {
        let s = format!(r"\sum_{{k=1}}^n k^{p}");
        let result = symbolic_sum_latex(&expr(&s)).unwrap();
        let poly = expr(result.split(',').next().unwrap());
        for n in [0, 1, 4, 9] {
            let expected = (1_i64..=n).map(|i| i.pow(p)).sum::<i64>();
            close(
                eval(&poly, &[("n".into(), n as f64)].into()).unwrap(),
                expected as f64,
            );
        }
    }
    let geo = symbolic_sum_latex(&expr(r"\sum_{k=0}^n r^k")).unwrap();
    assert!(geo.contains(r"n+1&r=1") && geo.contains(r"\frac{1-r^{n+1}}{1-r}"));
    assert!(symbolic_sum_latex(&expr(r"\sum_{k=0}^n k^k")).is_none());
}

#[test]
fn analytic_division() {
    // Coefficients from alternating factorials and the integrated geometric series.
    for (s, w) in [
        ("sin(x)/x", "1-x^2/6+x^4/120-x^6/5040"),
        ("(1-cos(x))/x^2", "1/2-x^2/24+x^4/720-x^6/40320"),
        ("ln(1+x)/x", "1-x/2+x^2/3-x^3/4+x^4/5-x^5/6+x^6/7"),
        ("sin(x)/sin(2*x)", "1/2+x^2/4+5*x^4/48+61*x^6/1440"),
    ] {
        let got = taylor_series(&expr(s), "x", 0., 6).unwrap();
        assert_eq!(
            UniPoly::from_expr(&got, "x").unwrap(),
            UniPoly::from_expr(&expr(w), "x").unwrap(),
            "{s}"
        );
    }
    assert!(taylor_series(&expr("cos(x)/x"), "x", 0., 4).is_err());
}

#[test]
fn multivariate_splitting() {
    for (s, a, b) in [
        ("x^2y+xy^2+x+y", "x+y", "x*y+1"),
        ("x^2+2xy+y^2-z^2", "x+y-z", "x+y+z"),
    ] {
        let Expr::Mul(u, v) = factor(s) else {
            panic!("{s}")
        };
        let poly = |e: &Expr| MultiPoly::from_expr(e).unwrap();
        let (u, v, a, b) = (poly(&u), poly(&v), poly(&expr(a)), poly(&expr(b)));
        assert!((u == a && v == b) || (u == b && v == a));
    }
    assert!(!matches!(factor("x^2+y^2+1"), Expr::Mul(..)));
}

#[test]
fn sign_conditions_and_transform() {
    assert_eq!(
        evaluate_set_latex(r"\{x \mid \sqrt x<x\}").unwrap(),
        r"\left(1, \infty\right)"
    );
    assert!(evaluate_set_latex(r"\{x \mid \sqrt x<\sin x\}").is_err());
    let f = laplace(&expr("ln(2*t)"), "t", "s").unwrap();
    close(
        eval(&f, &[("s".into(), 2.)].into()).unwrap(),
        -0.28860783245076643,
    );
    assert!(laplace(&expr("ln(-2*t)"), "t", "s").is_err());
    for (s, w) in [
        ("sqrt(x+1)+sqrt(x)=1", "x = 0"),
        ("|x-1|=|x+3|", "x = -1"),
        ("ln x+ln(x+1)=0", r"x = -\frac{1}{2} + \frac{\sqrt{5}}{2}"),
        ("sqrt(x+1)+sqrt(x)=-1", r"\emptyset"),
    ] {
        assert_eq!(
            solve_equation_steps(&expr(s), "x").unwrap().result_latex,
            w,
            "{s}"
        );
    }
}

#[test]
fn split_factors_keep_no_stray_constants() {
    // xy-3x-2y+6 = (x-2)(y-3), not 3(x-2)(1/3)(y-3).
    for (s, want) in [
        ("x y-3x-2y+6", r"\left(x - 2\right) \cdot \left(y - 3\right)"),
        ("-x y+3x+2y-6", r"-\left(x - 2\right) \cdot \left(y - 3\right)"),
        (
            "2x y-6x-4y+12",
            r"2 \cdot \left(x - 2\right) \cdot \left(y - 3\right)",
        ),
    ] {
        assert_eq!(expr_to_latex(&factor(s)), want);
    }
}
