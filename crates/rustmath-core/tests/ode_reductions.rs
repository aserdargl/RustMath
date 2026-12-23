use rustmath_core::{eval, ode::dsolve_latex};
fn check(s: &str, x: f64, w: f64, order: usize) {
    let sol = dsolve_latex(s, None, None, &[]).unwrap_or_else(|e| panic!("{s} {e}"));
    assert_eq!(sol.constants.len(), order, "{sol:?}");
    let mut env = std::collections::HashMap::from([("x".into(), x)]);
    for c in &sol.constants {
        env.insert(c.clone(), 0.);
    }
    let got = eval(sol.rhs().unwrap(), &env).unwrap();
    assert!((got - w).abs() < 1e-9, "{s} {got} {w} {sol:?}");
}
#[test]
fn first_order() {
    // Differentiate sqrt(1+x²)y and arctan(x+y) respectively.
    check("(x^2+1)y'+xy=1", 1., 1_f64.asinh() / 2_f64.sqrt(), 1);
    // u=2x+3y+1, u'=2+3u².
    let x = 0.2;
    check(
        "y'=(2x+3y+1)^2",
        x,
        ((2_f64 / 3.).sqrt() * (6_f64.sqrt() * x).tan() - 2. * x - 1.) / 3.,
        1,
    );
    check("y'=(x+y)^2", 0.4, 0.4_f64.tan() - 0.4, 1);
}
#[test]
fn differential_form() {
    // d((x²-1)y+3x)=0.
    let sol = dsolve_latex("(2xy+3) dx + (x^2-1) dy=0", None, None, &[(0., 0, 1.)]).unwrap();
    let got = eval(sol.rhs().unwrap(), &[("x".into(), 2.)].into()).unwrap();
    assert!((got + 7. / 3.).abs() < 1e-10);
}
#[test]
fn delayed_responses() {
    // Unit velocity jump for delta, continuous velocity for the step.
    for f in ["delta", "δ", r"\delta"] {
        let s = format!("y''+4y={f}(x-1)");
        check(&s, 0.5, 0., 2);
        check(&s, 2., 2_f64.sin() / 2., 2);
    }
    check("y''+4y=heaviside(x-1)", 2., (1. - 2_f64.cos()) / 4., 2);
}
