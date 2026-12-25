use rustmath_core::solvers::{solve_nonlinear_system, solve_trust_region};
#[test]
fn discriminant_before_rounding() {
    use rustmath_core::{find_roots, mathlist_to_expr, parse_auto};
    let roots = |s| {
        find_roots(
            &mathlist_to_expr(&parse_auto(s)).unwrap(),
            "x",
            &Default::default(),
        )
    };
    let r = roots("(x-1)*(x-1.00000001)");
    assert_eq!(r.len(), 2);
    assert!((r[0] - 1.).abs() < 1e-15 && (r[1] - 1.00000001).abs() < 1e-15);
    assert!(roots("(x-1)^2+1e-20").is_empty());
    let r = roots("sin(x-0.0000000001)");
    assert!(r.iter().any(|x| (x - 1e-10).abs() < 1e-14));
}

#[test]
fn singular_newton_rescue() {
    let a = solve_nonlinear_system(
        |x| vec![x[0] + x[1] - 3., 2. * (x[0] + x[1] - 3.)],
        &[0., 0.],
        1e-10,
        50,
    )
    .unwrap();
    assert!(a.converged && a.residual_norm < 1e-10, "{a:?}");
}
#[test]
fn rectangular_and_scaled() {
    let a = solve_trust_region(
        |x| vec![1e-18 * (x[0] - 3.), 1e15 * (x[1] + 2.), x[0] + x[1] - 1.],
        |_| None,
        &[0., 0.],
        1e-12,
        1e-12,
        80,
    )
    .unwrap();
    assert!(
        a.converged && (a.x[0] - 3.).abs() < 1e-10 && (a.x[1] + 2.).abs() < 1e-10,
        "{a:?}"
    );
    let a = solve_trust_region(
        |x| vec![x[0] + x[1] - 2.],
        |_| Some(vec![vec![1., 1.]]),
        &[0., 0.],
        1e-12,
        0.,
        40,
    )
    .unwrap();
    assert!(a.converged && a.residual_norm < 1e-11);
}
#[test]
fn stationary_is_not_a_root() {
    let a = solve_trust_region(
        |x| vec![x[0] - 1., x[0] + 1.],
        |_| None,
        &[0.],
        1e-10,
        0.,
        40,
    )
    .unwrap();
    assert!(!a.converged);
    assert!(solve_trust_region(|_| vec![1.], |_| Some(vec![]), &[0.], 1e-10, 0., 1).is_err());
}
