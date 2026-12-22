//! Standard unilateral transform pairs. Non-table constants independently
//! evaluated with mpmath 1.3, mp.dps=50, invertlaplace(method='dehoog').
use rustmath_core::{
    Expr, inverse_laplace_at, inverse_laplace_numeric, mathlist_to_expr, parse_auto,
};
use std::f64::consts::PI;

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap()
}
fn check(src: &str, t: f64, expected: f64) {
    let result = inverse_laplace_numeric(&expr(src), "s", "t", t, &Default::default())
        .unwrap_or_else(|e| panic!("{src} at {t}: {e}"));
    assert!(
        result.error_estimate >= 0. && result.error_estimate <= 2e-8 * result.value.abs().max(1.)
    );
    assert!(
        (result.value - expected).abs() < 2e-8 * expected.abs().max(1.),
        "{src}, {expected}, {result:?}"
    );
}

#[test]
fn rational_compositions_and_diffusion_poles() {
    // Columns: t, mpmath J0(2 sqrt(t)), de Hoog inversions for the two
    // hyperbolic examples (mp.dps=60). No table lookup in check().
    for (t, bessel, slab, profile) in [
        (
            0.025_f64,
            0.975155816649713,
            1.5488432862088168e-5,
            0.0017451125916425453,
        ),
        (
            0.1,
            0.902472395140814,
            0.05069463731552964,
            0.11387443525836916,
        ),
        (
            0.5,
            0.5591341444189799,
            0.6292225702004761,
            0.29629592042902037,
        ),
        (
            1.,
            0.22389077914123567,
            0.892022955555891,
            0.29997336068596014,
        ),
        (
            2.75,
            -0.3479078675937543,
            0.9985609736651978,
            0.2999999999991596,
        ),
        (10., 0.22884381861489356, 0.9999999999755024, 0.3),
        (35., 0.009424886401661182, 1., 0.3),
    ] {
        check("exp(-1/s)/s", t, bessel);
        check("e^(-1/s)/s", t, bessel);
        check("ln(1+1/s^2)", t, 2. * (1. - t.cos()) / t);
        check("arctan(1/s)", t, t.sin() / t);
        check("1/(s*cosh(sqrt(s)))", t, slab);
        let v = inverse_laplace_numeric(
            &expr("sinh(x*sqrt(s))/(s*sinh(sqrt(s)))"),
            "s",
            "t",
            t,
            &[("x".into(), 0.3)].into(),
        )
        .unwrap();
        assert!((v.value - profile).abs() < 2e-8, "{t}: {v:?}");
    }
    // Image expansion: erfc((1-x)/(2 sqrt(t))) plus terms smaller
    // than erfc(99) here. The individual sinh factors overflow.
    check(
        "sinh(0.99*sqrt(s))/(s*sinh(sqrt(s)))",
        0.0001,
        0.4795001221869535,
    );
    check("1/(s*cosh(sqrt(s)))", 0.0001, 0.);
}

#[test]
fn geometric_delay_trains() {
    for (t, y) in [
        (0.1, 1.),
        (1.1, 0.),
        (2.25, 1.),
        (3.75, 0.),
        (8.5, 1.),
        (9.99, 0.),
    ] {
        check("1/(s*(1+exp(-s)))", t, y);
        check("1/(s*(1+e^(-s)))", t, y);
        check("1/(s(1+exp(-s)))", t, y);
        check("1/(s+s*exp(-s))", t, y);
    }
    // Scale, sign, initial delay and a nonconstant residual response.
    check(
        "exp(-0.1*s)/(s^2*(2-exp(-0.5*s)))",
        1.4,
        0.5 * (1.3 + 0.5 * 0.8 + 0.25 * 0.3),
    );
    check(
        "1/((s+2)*(1-2*exp(-s)))",
        1.5,
        (-3f64).exp() + 2. * (-1f64).exp(),
    );
    for t in [1., 2., 3., 10.] {
        let e = expr("1/(s*(1+exp(-s)))");
        assert!(
            inverse_laplace_numeric(&e, "s", "t", t, &Default::default())
                .unwrap_err()
                .contains("sıçrama")
        );
        assert!(inverse_laplace_at(&e, "s", "t", t, &Default::default()).is_err());
    }
}

#[test]
fn far_right_and_high_frequency_singularities() {
    // Both quadratures would miss these if shifted by a fixed c/t.
    check("1/(s-80)", 1., 80f64.exp());
    check("1/((s-100)^1+1)", 1., 99f64.exp());
    check("1/(1+(s-100)^(2/2))", 1., 99f64.exp());
    // The order-one power has no branch point. Its negative offset
    // invalidates the right-half-plane argument for this mixed sum.
    assert!(
        inverse_laplace_numeric(
            &expr("1/((s-100)^1+sqrt(s))"),
            "s",
            "t",
            1.,
            &Default::default()
        )
        .is_err()
    );
    check(
        "exp(-1/(s-30))/(s-30)",
        1.,
        30f64.exp() * 0.22389077914123567,
    );
    check("arctan(1/(s-40))", 1., 40f64.exp() * 1f64.sin());
    check("arctan(840/(s-36))", 1.283, -1.367_681_610_121_898_7e19);
    // Near a zero of the shifted sine, large contour contributions cancel.
    check("arctan(874/(s-26))", 1.445, 139_868_080_985_931.39);
    check(
        "arctan(1000/(s-30))",
        1.5,
        45f64.exp() * 1500f64.sin() / 1.5,
    );
    check(
        "ln(1+1000000/(s-30)^2)",
        1.5,
        45f64.exp() * 2. * (1. - 1500f64.cos()) / 1.5,
    );
    check("ln(1+1/(s-35)^2)", 1., 35f64.exp() * 2. * (1. - 1f64.cos()));
    check("(s-25)/((s-25)^2+1000000)", 1., 25f64.exp() * 1000f64.cos());
    check(
        "1/(s^2-60*s+1000900)",
        1.,
        30f64.exp() * 1000f64.sin() / 1000.,
    );
    check(
        "ln((s+3)/(s+1))",
        0.5,
        2. * ((-0.5f64).exp() - (-1.5f64).exp()),
    );
    for src in [
        "1/(s*(1-exp(s)))",
        "sinh(2*sqrt(s))/(s*sinh(sqrt(s)))",
        "1/(s*ln(1+1/s))",
        "1/(s-1000)",
    ] {
        assert!(
            inverse_laplace_numeric(&expr(src), "s", "t", 1., &Default::default()).is_err(),
            "{src}"
        );
    }
}

#[test]
fn poles_and_cuts() {
    for (src, t, expected) in [
        ("1/(s-7)", 2., 14f64.exp()),
        (
            "1/((s-2)^2+40000)",
            1.25,
            2.5f64.exp() * 250f64.sin() / 200.,
        ),
        ("s/(s^2+1000000)", 1., 1000f64.cos()),
        ("1/sqrt(s)", 2., (2. * PI).sqrt().recip()),
        ("1/sqrt(s+2)", 0.5, (-1f64).exp() / (PI * 0.5).sqrt()),
        ("ln(s)/s", 0.25, 0.809_078_696_218_357_7),
        ("1/(sqrt(s)+1)", 1., 0.13660600739194928),
        ("1/(sqrt(s)+1)^2", 0.75, 0.19069816831980317),
        ("1/(s^(3/4)+2)", 0.6, 0.17774097360430576),
        ("1/(s^1.5+1)", 1., 0.7065280370641758),
        // t^(p-1) exp(a*t)/Gamma(p), p=0.31, a=1.63
        ("1/(s-1.63)^0.31", 2.39, 9.329_065_046_596_348),
        ("1/sqrt(s^2+2*s+4)", 1., 0.13958796364319237),
        ("1/(s^2+4)^0.75", 1., 0.406_867_500_591_892),
        ("exp(-sqrt(s))", 1., (-0.25f64).exp() / (2. * PI.sqrt())),
    ] {
        check(src, t, expected)
    }
}

#[test]
fn shifts_and_parameters() {
    for src in ["exp(-2*s)/(sqrt(s)+1)", "e^(-2*s)/(sqrt(s)+1)"] {
        check(src, 1.99, 0.);
        check(src, 3., 0.13660600739194928);
    }
    let params = [("a".to_string(), 3.)].into();
    let v = inverse_laplace_numeric(&expr("1/(p+a)"), "p", "u", 0.25, &params).unwrap();
    assert!((v.value - (-0.75f64).exp()).abs() < 1e-9);
    assert_eq!(
        inverse_laplace_at(&expr("1/s"), "s", "t", 2., &Default::default()).unwrap(),
        1.
    );
    assert_eq!(
        inverse_laplace_at(&expr("exp(-s)/s"), "s", "t", 0.1, &Default::default()).unwrap(),
        0.
    );
}

#[test]
fn disagreeing_inversions_are_not_averaged() {
    // The first vertical-line alias scales as 5^19 exp(-26).
    let err =
        inverse_laplace_numeric(&expr("1/s^20"), "s", "t", 10., &Default::default()).unwrap_err();
    assert!(err.contains("uyuşmadı"), "{err}");
}

#[test]
fn refuse_impulses_unresolved_contours_and_invalid_data() {
    for (src, t) in [
        ("1", 1.),
        ("s", 1.),
        ("s/(s+1)", 1.),
        ("exp(-s)", 0.2),
        ("exp(s)/s", 2.),
        ("1/s", 0.),
        ("1/s", -0.1),
        ("1/s", f64::NAN),
        ("1/(s+a)", 1.),
        ("1/(s^2+100000000)", 1.),
        ("abs(s)/s^2", 1.),
    ] {
        assert!(
            inverse_laplace_numeric(&expr(src), "s", "t", t, &Default::default()).is_err(),
            "{src}"
        );
        if !src.contains("100000000") {
            assert!(
                inverse_laplace_at(&expr(src), "s", "t", t, &Default::default()).is_err(),
                "{src}"
            )
        }
    }
}
