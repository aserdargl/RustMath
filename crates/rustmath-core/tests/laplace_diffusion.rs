//! mpmath 1.3, 70 decimal digits, invertlaplace(method="dehoog", degree=90).
use rustmath_core::{inverse_laplace_at, inverse_laplace_numeric, mathlist_to_expr, parse_auto};

#[test]
fn residue_families_and_odd_branch() {
    let sources = [
        "1/(s sinh sqrt s)",
        "1/(sqrt(s)*sinh(L*sqrt(s)))",
        "cosh(x*sqrt(s))/(s*cosh(L*sqrt(s)))",
        "sinh(x*sqrt(s))/(s*sinh(L*sqrt(s)))",
    ];
    let params = [("x".into(), 0.45), ("L".into(), 1.25)].into();
    for (t, expected) in [
        (
            0.2,
            [
                0.22769679888523345,
                0.3578563455911371,
                0.213_092_546_849_302_6,
                0.19871387455242984,
            ],
        ),
        (
            1.25,
            [
                1.172887579438213,
                0.7994042443103768,
                0.8506661268816345,
                0.35978551648634665,
            ],
        ),
        (7.7, [3.096976306885892, 0.8, 0.9999943677551732, 0.36]),
        (30., [6.163185930825497, 0.8, 1., 0.36]),
    ] {
        for (src, y) in sources.into_iter().zip(expected) {
            let f = mathlist_to_expr(&parse_auto(src)).unwrap();
            let v = inverse_laplace_numeric(&f, "s", "t", t, &params)
                .unwrap_or_else(|err| panic!("{src} at {t}: {err}"));
            assert!((v.value - y).abs() < 2e-10, "{src} at {t}: {v:?}, want {y}");
            assert!(v.error_estimate <= 2e-8 * y.abs().max(1.));
            if t == 0.2 {
                let at = inverse_laplace_at(&f, "s", "t", t, &params).unwrap();
                assert!((at - y).abs() < 2e-10);
            }
        }
    }
}

#[test]
fn diffusion_growth_refused() {
    for src in [
        "cosh(1.01*sqrt(s))/(s*cosh(sqrt(s)))",
        "sinh(2*sqrt(s))/(s*sinh(sqrt(s)))",
    ] {
        let f = mathlist_to_expr(&parse_auto(src)).unwrap();
        assert!(inverse_laplace_numeric(&f, "s", "t", 1., &Default::default()).is_err());
    }
}
