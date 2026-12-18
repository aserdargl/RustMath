use rustmath_core::{Method::*, OptimizeOptions, StopReason, minimize, minimize_formula};
fn names() -> Vec<String> {
    vec!["x".into(), "y".into()]
}
#[test]
fn rosenbrock() {
    for method in [Bfgs, Lbfgs(8)] {
        let opts = OptimizeOptions {
            method,
            ..Default::default()
        };
        let r = minimize_formula("(1-x)^2+100*(y-x^2)^2", &names(), &[-1.2, 1.], &opts).unwrap();
        assert!(r.converged() && r.value < 1e-14, "{r:?}");
        for a in r.x {
            assert!((a - 1.).abs() < 1e-6);
        }
    }
}
#[test]
fn bounds_and_fixed_variables() {
    for method in [Bfgs, Lbfgs(3)] {
        let opts = OptimizeOptions {
            method,
            bounds: vec![(0., 2.), (-1., -1.)],
            ..Default::default()
        };
        let r = minimize_formula("(x-4)^2+y^2", &names(), &[-5., 9.], &opts).unwrap();
        assert_eq!(r.x, vec![2., -1.]);
        assert!(r.converged());
    }
}
#[test]
fn limits_and_invalid_values() {
    let mut opts = OptimizeOptions {
        max_iterations: 0,
        ..Default::default()
    };
    let r = minimize(|_| Ok((2., vec![3.])), &[1.], &opts).unwrap();
    assert_eq!(r.reason, StopReason::IterationLimit);
    assert!(minimize(|_| Ok((0., vec![f64::NAN])), &[0.], &opts).is_err());
    opts.bounds = vec![(1., 0.)];
    assert!(minimize(|_| Ok((0., vec![0.])), &[0.], &opts).is_err());
}
#[test]
fn high_dimensional() {
    let r = minimize(
        |x| {
            Ok((
                x.iter().map(|a| a * a).sum(),
                x.iter().map(|a| 2. * a).collect(),
            ))
        },
        &vec![2.; 5000],
        &Default::default(),
    )
    .unwrap();
    assert!(r.converged() && r.value == 0.);
}
