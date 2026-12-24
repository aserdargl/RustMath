use rustmath_core::{
    Expr,
    calculus::{LimitPoint, LimitResult},
    fem::Rectangle,
    hypothesis, mathlist_to_expr, parse_auto,
    uncertainty::{Measured, propagate},
    verify::{self, Certainty},
};
use std::collections::HashMap;
fn e(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

#[test]
fn fem_rejects_invalid_preconditioners_and_checks_the_actual_residual() {
    let one = Expr::Num(1.);
    let zero = Expr::Num(0.);
    let negative = Expr::Num(-100.);
    let mut m = Rectangle {
        p: &one,
        q: &negative,
        f: &one,
        boundary: &zero,
        x: (0., 1.),
        y: (0., 1.),
    };
    assert!(m.solve(2).is_err());
    m.q = &zero;
    let u = m.solve(2).unwrap();
    assert!((4. * u[4] - 0.25).abs() < 1e-12);
    let tiny = Expr::Num(1e-200);
    m.f = &tiny;
    assert!(m.solve(2).is_err());
    m.f = &zero;
    assert_eq!(m.solve(2).unwrap(), vec![0.; 9]);
    m.boundary = &one;
    assert!(m.solve(16).unwrap().iter().all(|u| (u - 1.).abs() < 1e-10));
}

#[test]
fn approaching_a_nonzero_error_does_not_check_a_limit() {
    use LimitResult::{Finite, PosInfinity};
    let check =
        |s: &str, candidate| verify::limit(&e(s), "x", LimitPoint::Finite(0.), &candidate).unwrap();
    assert_eq!(check("(exp(25*x)-1)/x", Finite(25.)), Certainty::Checked);
    assert_eq!(check("(exp(25*x)-1)/x", Finite(24.)), Certainty::Unchecked);
    assert_eq!(check("x^2", Finite(-1.)), Certainty::Unchecked);
    assert_eq!(check("x^2+1", Finite(0.)), Certainty::Unchecked);
    assert_eq!(check("x^2", Finite(0.)), Certainty::Checked);
    assert_eq!(check("1/x^2", PosInfinity), Certainty::Checked);
    assert_eq!(check("1/x", PosInfinity), Certainty::Unchecked);
    assert_eq!(check("1000000", PosInfinity), Certainty::Unchecked);
    assert_eq!(check("1000000-x^2", PosInfinity), Certainty::Unchecked);
}

#[test]
fn laplace_includes_the_infinite_tail() {
    let check = |f: &str, image: &str| verify::laplace(&e(f), &e(image), "t", "s");
    assert_eq!(check("exp(6*t)", "1/(s-6)").unwrap(), Certainty::Checked);
    assert_eq!(check("exp(-t)", "1/(s+1)").unwrap(), Certainty::Checked);
    assert!(check("exp(-t)", "0").is_err());
    assert_eq!(
        check("exp(10*t)", "1/(s-10)").unwrap(),
        Certainty::Unchecked
    );
}

#[test]
fn each_correlation_is_a_single_unordered_pair() {
    let inputs = ["x", "y", "z"]
        .map(|k| (k.to_string(), Measured::parse("1±1").unwrap()))
        .into_iter()
        .collect::<HashMap<_, _>>();
    let pair = |i: &str, j: &str, r| (i.to_string(), j.to_string(), r);
    let xy = pair("x", "y", 0.5);
    let std_dev = |pairs: &[_]| propagate(&e("x+y"), &inputs, pairs).map(|p| p.deviation);
    assert!((std_dev(std::slice::from_ref(&xy)).unwrap() - 3_f64.sqrt()).abs() < 1e-12);
    assert!(std_dev(&[xy.clone(), xy.clone()]).is_err());
    assert!(std_dev(&[xy, pair("y", "x", 0.5)]).is_err());
    assert!(std_dev(&[pair("x", "x", 1.)]).is_err());
    assert!(std_dev(&[pair("x", "typo", 1.)]).is_err());
    assert_eq!(std_dev(&[pair("x", "y", -1.)]).unwrap(), 0.);
    assert_eq!(
        std_dev(&[pair("x", "y", 1.), pair("y", "z", 1.), pair("x", "z", 1.)]).unwrap(),
        2.
    );
    assert!(
        std_dev(&[
            pair("x", "y", 0.9),
            pair("y", "z", 0.9),
            pair("x", "z", -0.9)
        ])
        .is_err()
    );
}

#[test]
fn f_test_tails_remain_nonzero_when_swapping_samples() {
    let a = [-1e-6, 0., 1e-6, 0., 0.];
    let b = [-1., 0., 1., 0., 0.];
    let p = hypothesis::f_test(&a, &b).unwrap().p_value;
    let q = hypothesis::f_test(&b, &a).unwrap().p_value;
    // F(4,4) has CDF 3z²−2z³ at z=f/(1+f).
    let z = 1e-12 / (1. + 1e-12);
    let reference = 2. * z * z * (3. - 2. * z);
    assert!((p / reference - 1.).abs() < 1e-12);
    assert!((q / reference - 1.).abs() < 1e-12);
    let c = [1., 2., 4.];
    assert!(
        (hypothesis::f_test(&c, &b).unwrap().p_value - hypothesis::f_test(&b, &c).unwrap().p_value)
            .abs()
            < 1e-12
    );
}
