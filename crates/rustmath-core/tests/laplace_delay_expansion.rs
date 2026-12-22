//! Independent pairs from the second shifting theorem. Decimal constants
//! evaluated with mpmath at 70 digits, never from the Rust inverse.
use rustmath_core::{
    Expr, eval, inverse_laplace, inverse_laplace_at, inverse_laplace_numeric, mathlist_to_expr,
    parse_auto,
};

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap()
}

fn check(src: &str, t: f64, y: f64, symbolic: bool) {
    let f = expr(src);
    let params = Default::default();
    let result = inverse_laplace_numeric(&f, "s", "t", t, &params)
        .unwrap_or_else(|e| panic!("{src} at {t}: {e}"));
    let tol = 2e-12 * y.abs().max(1.);
    assert!(result.error_estimate >= 0. && result.error_estimate <= 2e-8 * y.abs().max(1.));
    assert!(
        (result.value - y).abs() <= tol,
        "{src} at {t}: {result:?}, want {y}"
    );
    let at = inverse_laplace_at(&f, "s", "t", t, &params).unwrap();
    assert!((at - y).abs() <= tol, "{src} at {t}: {at}, want {y}");
    if symbolic {
        let form = inverse_laplace(&f, "s", "t").unwrap_or_else(|e| panic!("{src}: {e}"));
        let value =
            eval(&form, &[("t".into(), t)].into()).unwrap_or_else(|e| panic!("{src} at {t}: {e}"));
        assert!((value - y).abs() <= tol, "{src} at {t}: {value}, want {y}");
    }
}

#[test]
fn hyperbolic_and_laurent_images() {
    // Odd translates of the step function, alternating for cosh.
    for (t, a, b) in [(0.2, 0., 0.), (1.1, 2., 2.), (3.4, 4., 0.), (30., 30., 2.)] {
        check("1/(s sinh s)", t, a, true);
        check("1/(s*cosh(s))", t, b, true);
        check("sech(s)/s", t, b, true);
        check("2/(s*(exp(s)-exp(-s)))", t, a, true);
    }
    check("csch(0.5*s)/s", 2.6, 6., true);
    check("exp(-s)*cosh(s)/s", 1.2, 0.5, true);
    check("1/(s*(sinh(s)+cosh(s)))", 1.2, 1., true);
    check("coth(0.4*s)/s", 2.1, 5., true);
    check("tanh(s)/s", 2.1, -1., true);
    check("tanh(s)/s^2", 2., 2., true);
    check("tanh(s)/s^2", 30., 2., true);
    check("1/(s*cosh(s)^2)", 4.1, -4., true);
    check("1/(s*(1-exp(s)))", 3.1, -3., true);
    check("(1-exp(-s))/(s*(1-exp(-s)))", 2., 1., true);
}

#[test]
fn feedback_and_repeated_poles() {
    // For exp(-a*s)/((s-c)^d-b*exp(-h*s))^m use the negative
    // binomial coefficients C(m+k-1,k)*b^k and u^(d*(m+k)-1) exp(c*u)/(d*(m+k)-1)!.
    for (src, t, y) in [
        ("1/(s-e^{-s})", 0.2, 1.),
        ("1/(s-e^{-s})", 3., 3.5),
        ("1/(s-exp(-s))", 30., 15635340.248168204),
        ("1/(s^2+exp(-s))", 30., -16513.78128481091),
        ("1/(s+1+exp(-2*s))", 30., 0.0017314958065239175),
        (
            "2*exp(-0.3*s)/(s+0.25+0.4*exp(-0.65*s))^3",
            7.25,
            0.2323859011713065,
        ),
        ("(s+0.4)/((s+0.4)^2-1.5*exp(-0.7*s))", 5.2, 8.16784116448797),
        ("1/(s-1.2+0.75*exp(-1.25*s))", 6.125, 556.763188922097),
        ("1/(s^3+0.5*exp(-0.6*s))", 9.3, -62.367_648_922_153_14),
        (
            "exp(-1.2*s)/(s+0.4-1.2*exp(-1.3*s))^2",
            22.3,
            10058.374667523353,
        ),
        (
            "(exp(-0.35*s)-2*exp(-1.15*s))/(s+0.2+0.5*exp(-0.8*s))",
            6.7,
            0.004795291874967124,
        ),
    ] {
        check(src, t, y, true);
    }
}

#[test]
fn factorial_overflow_and_cancellation() {
    for (src, y) in [
        ("1/(s+exp(-0.2*s))", 1.7652051131068697e-17),
        ("1/(s+exp(-0.1*s))", 3.027095689346209e-15),
    ] {
        let f = expr(src);
        let form = inverse_laplace(&f, "s", "t").unwrap();
        assert!(matches!(form, Expr::Sum { .. }));
        let y1 = eval(&form, &[("t".into(), 30.)].into()).unwrap();
        let y2 = inverse_laplace_at(&f, "s", "t", 30., &Default::default()).unwrap();
        let y3 = inverse_laplace_numeric(&f, "s", "t", 30., &Default::default()).unwrap();
        for v in [y1, y2, y3.value] {
            assert!((v - y).abs() < 1e-28, "{src}: {v}");
        }
    }
}

#[test]
fn mixed_delays_and_neutral_feedback() {
    // Double sum a^k b^j (t-k*h-j*g)^(k+j)/(k! j!) over the positive triangle.
    check(
        "1/(s-0.2*exp(-s)-0.5*exp(-2*s))",
        30.,
        46536.453068087234,
        false,
    );
    check(
        "1/(s-exp(-s)+0.5*exp(-sqrt(2)*s))",
        8.75,
        23.734637086862773,
        false,
    );
    check(
        "1/(s+1+s*exp(-s))",
        1.5,
        (-1.5f64).exp() - 0.5 * (-0.5f64).exp(),
        true,
    );
    let f = expr("1/(s-exp(-s)-exp(-2*s))");
    assert!(inverse_laplace(&f, "s", "t").unwrap_err().contains("--at"));
    let params = [("h".into(), 0.5)].into();
    let v = inverse_laplace_numeric(&expr("1/(p-exp(-h*p))"), "p", "u", 1.5, &params).unwrap();
    assert_eq!(v.value, 2.125);
    let f = inverse_laplace(&expr("1/(p-exp(-p))"), "p", "k").unwrap();
    assert_eq!(eval(&f, &[("k".into(), 2.)].into()).unwrap(), 2.);
}

#[test]
fn irrational_delay_roundoff() {
    // 75-digit multinomial sum, h=1.21, g=0.82 sqrt(3). Rounding
    // the delays to doubles before inversion understates the error.
    let f = expr("1/(s+0.23+0.88*exp(-1.21*s)+0.48*exp(-0.82*sqrt(3)*s))");
    let got = inverse_laplace_numeric(&f, "s", "t", 18.63, &Default::default()).unwrap();
    assert!((got.value - 0.4503489845986503).abs() <= got.error_estimate);
    assert!(got.error_estimate < 1e-12);
}

#[test]
fn repeated_quadratic_factors() {
    // (s²+1)^(-k-1): sqrt(pi)*(u/2)^(k+1/2)*J_(k+1/2)(u)/k!.
    // ((s+1)(s+2))^(-k-1): exp(-u)*u^(2k+1)*1F1(k+1;2k+2;-u)/(2k+1)!.
    for (t, y, z) in [
        (3.5, 1.003609371544057, 0.107591497638854),
        (10., 0.9999973798799243, 0.02014750027945075),
        (30., 1., 0.00011677275574320838),
    ] {
        check("1/(s^2+1-exp(-s))", t, y, false);
        check("1/((s+1)*(s+2)-exp(-s))", t, z, false);
    }
    check(
        "1/(s*(s+1)*(1-exp(-s)))",
        1.5,
        2. - (-1.5f64).exp() - (-0.5f64).exp(),
        true,
    );
    check(
        "s/((s^2+1)*(1+exp(-s)))",
        1.5,
        1.5f64.cos() - 0.5f64.cos(),
        true,
    );
}

#[test]
fn higher_degree_residues_and_resource_limit() {
    // Translates of 1-(1+t)exp(-t).
    let value = (0..5)
        .map(|k| {
            let u = 4.1 - k as f64;
            1. - (1. + u) * (-u).exp()
        })
        .sum();
    check("1/(s*(s+1)^2*(1-exp(-s)))", 4.1, value, true);
    // For 1<t<2, D^-2 + exp(-s) D^-4 with D=s²+1.
    let u = 0.5_f64;
    let first = (1.5_f64.sin() - 1.5 * 1.5_f64.cos()) / 2.;
    let next = ((15. - 6. * u * u) * u.sin() + (u.powi(3) - 15. * u) * u.cos()) / 48.;
    check("1/((s^2+1)^2-exp(-s))", 1.5, first + next, false);
    let f = expr("1/(s+exp(-0.0001*s))");
    assert!(
        inverse_laplace_numeric(&f, "s", "t", 30., &Default::default())
            .unwrap_err()
            .contains("sınır")
    );
}

#[test]
fn jumps_impulses_and_advanced_images() {
    for (src, t) in [
        ("1/(s*sinh(s))", 3.),
        ("1/(s*cosh(s))", 1.),
        ("tanh(s)/s", 2.),
        ("1/(s-s*exp(-0.1*s))", 0.3),
        ("exp(-0.5*s)/(s+exp(-s))", 0.5),
    ] {
        let f = expr(src);
        assert!(
            inverse_laplace_numeric(&f, "s", "t", t, &Default::default())
                .unwrap_err()
                .contains("sıçrama")
        );
        assert!(inverse_laplace_at(&f, "s", "t", t, &Default::default()).is_err());
        let form = inverse_laplace(&f, "s", "t").unwrap();
        assert!(
            eval(&form, &[("t".into(), t)].into()).is_err(),
            "{src} at {t}"
        );
    }
    // A delayed impulse is not active until after the earlier regular part.
    check("(1+s*exp(-2*s))/(s-exp(-s))", 1.5, 1.5, false);
    for src in [
        "1/sinh(s)",
        "coth(s)",
        "s/cosh(s)",
        "exp(s)",
        "exp(2*s)/(s*cosh(s))",
        "1/(s+s^2*exp(-s))",
        "1/(s*(1+s*exp(-s)))",
        "(1+s*exp(-2*s))/(s-exp(-s))",
        "1/(s*(1-exp(-s)-1+exp(-s)))",
    ] {
        let f = expr(src);
        assert!(
            inverse_laplace_numeric(&f, "s", "t", 2.5, &Default::default()).is_err(),
            "{src}"
        );
        assert!(
            inverse_laplace_at(&f, "s", "t", 2.5, &Default::default()).is_err(),
            "{src}"
        );
        assert!(inverse_laplace(&f, "s", "t").is_err(), "{src}");
    }
}
