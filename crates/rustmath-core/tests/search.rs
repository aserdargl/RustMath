use rustmath_core::{OptimizeOptions, search::*};
#[test]
fn repeatable() {
    let opts = OptimizeOptions {
        bounds: vec![(-5., 5.)],
        ..Default::default()
    };
    let points = sample(&opts.bounds, 12, 123).unwrap();
    let run = |workers| {
        multi_start(
            "(x^2-4)^2",
            &["x".into()],
            &points,
            &[],
            &opts,
            true,
            workers,
        )
        .unwrap()
    };
    let a = run(1);
    let b = run(4);
    assert_eq!(a.best, b.best);
    assert!(a.minimum().value() < 1e-10);
    let de =
        differential_evolution(|x| (x[0] * x[0] - 4.).powi(2), &opts.bounds, 24, 70, 42).unwrap();
    assert!(de.value < 1e-12);
    assert!(de.history.windows(2).all(|v| v[1] <= v[0]));
    assert!(sample(&[(0., f64::INFINITY)], 1, 42).is_err());
}
#[test]
fn scaled() {
    for c in ["1000000*x=2000000", "0.000001*x=0.000002"] {
        let m = rustmath_core::constrained::minimize_scaled(
            "x^2",
            &["x".into()],
            &[0.],
            &[c.into()],
            &Default::default(),
        )
        .unwrap();
        assert!(m.converged() && (m.x[0] - 2.).abs() < 1e-7, "{m:?}");
    }
}
