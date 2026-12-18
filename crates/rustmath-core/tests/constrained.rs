use rustmath_core::*;
fn solve(
    source: &str,
    initial: &[f64],
    constraints: &[&str],
    opts: OptimizeOptions,
) -> ConstrainedMinimum {
    minimize_constrained(
        source,
        &["x".into(), "y".into()],
        initial,
        &constraints
            .iter()
            .map(|s| s.to_string())
            .collect::<Vec<_>>(),
        &opts,
    )
    .unwrap()
}
#[test]
fn active_disk() {
    for method in [Method::Bfgs, Method::Lbfgs(8)] {
        let r = solve(
            "(x-3)^2+(y-4)^2",
            &[2., 2.],
            &["x^2+y^2 <= 1"],
            OptimizeOptions {
                method,
                ..Default::default()
            },
        );
        assert!(r.converged(), "{r:?}");
        assert!((r.x[0] - 0.6).abs() < 1e-7 && (r.x[1] - 0.8).abs() < 1e-7);
        assert!((r.multipliers[0] - 4.).abs() < 1e-6);
    }
}
#[test]
fn mixed_with_bounds() {
    let r = solve(
        "x^2+y^2",
        &[1.2, 0.9],
        &["x*y=1", "x^2+y^2>=1", "x+y<=3"],
        OptimizeOptions {
            bounds: vec![(0.1, 2.), (0.1, 2.)],
            ..Default::default()
        },
    );
    assert!(r.converged(), "{r:?}");
    assert!((r.value - 2.).abs() < 1e-7);
    assert_eq!(&r.multipliers[1..], &[0., 0.]);
}
#[test]
fn infeasible_and_budget() {
    let r = solve("x^2+y^2", &[1., 1.], &["x^2+y^2<=-1"], Default::default());
    assert!(!r.converged() && r.max_violation >= 1.);
    let r = solve(
        "x^2+y^2",
        &[1., 1.],
        &["x*y=2"],
        OptimizeOptions {
            max_iterations: 0,
            ..Default::default()
        },
    );
    assert_eq!(r.reason, ConstraintStatus::InnerLimit);
}
#[test]
fn reject_bad_constraints() {
    for c in ["x<1", "x<=y<=1", "x!=1", "x=0=1", "x+1", "x>=", "z*x<=1"] {
        assert!(
            minimize_constrained(
                "x^2",
                &["x".into()],
                &[1.],
                &[c.into()],
                &Default::default()
            )
            .is_err(),
            "{c}"
        );
    }
}
