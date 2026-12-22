use super::*;

#[test]
fn independent_spatial_discretizations() {
    // scipy.solve_ivp(BDF) with tridiagonal centered MOL, 400 and 800
    // intervals, rtol=1e-11, atol=1e-13, Richardson extrapolated at x=.3.
    for (eq, want) in [
        ("u_t=((1+x)*u_x)_x", 0.21296913644320778),
        ("(2+x)*u_t=((1+x^2)*u_x)_x-x*u", 0.5010515627215167),
        ("u_t=(1+x^2)*u_xx-x*u_x-2*x*u", 0.22596258813989376),
        ("u_t=((2+sin(x))*u_x)_x-u", 0.07055173229128923),
        ("u_t=(1+x/3)*u_xx+1.5*x*u_x+(1-x)*u", 0.271773703568874),
    ] {
        let cs = ["u(x,0)=sin(pi*x)", "u(0,t)=0", "u(1,t)=0"];
        let s = pdsolve_at(eq, &cs, &[("t", 0.1), ("x", 0.3)]).unwrap_or_else(|e| panic!("{eq} {e}"));
        assert!(s.method.contains("SAYISAL") && s.error_estimate > 0.);
        assert!(
            (s.value - want).abs() < 1e-5 && (s.value - want).abs() < s.error_estimate,
            "{eq} {s:?}"
        );
    }
}

#[test]
fn manufactured_robin_neumann_and_wave() {
    // u=exp(t-x) solves both evolutions, since (1+x)-x=1.
    for lead in ["u_t", "u_tt"] {
        let eq = format!("{lead}=(1+x)*u_xx+x*u_x");
        let mut cs = vec!["u(x,0)=exp(-x)", "u_x(0,t)+u(0,t)=0", "u_x(1,t)+u(1,t)=0"];
        if lead == "u_tt" {
            cs.push("u_t(x,0)=exp(-x)")
        }
        let s = pdsolve_at(&eq, &cs, &[("x", 0.24), ("t", 0.08)]).unwrap();
        assert!((s.value - (-0.16_f64).exp()).abs() < 1e-5)
    }
    let s = pdsolve_at(
        "u_t=(1+x)*u_xx-2*u",
        &["u(x,0)=1", "u_x(0,t)=0", "u_x(1,t)=0"],
        &[("x", 0.), ("t", 0.3)],
    )
    .unwrap();
    assert!((s.value - (-0.6_f64).exp()).abs() < 1e-5)
}

#[test]
fn invalid_point_or_operator() {
    let cs = ["u(x,0)=sin(pi*x)", "u(0,t)=0", "u(1,t)=0"];
    for eq in [
        "u_t=-(1+x)*u_xx",
        "u_t=u_xx/(x-0.4321)",
        "x*u_t=u_xx",
        "u_t=u*u_xx",
        "u_tt=(1+x)*u_xx",
    ] {
        assert!(pdsolve_at(eq, &cs, &[("x", 0.3), ("t", 0.1)]).is_err());
    }
    for pt in [[("x", -0.1), ("t", 0.1)], [("x", 0.1), ("t", -0.1)], [("x", 0.1), ("x", 0.2)]] {
        assert!(pdsolve_at("u_t=(1+x)*u_xx", &cs, &pt).is_err());
    }
}

#[test]
fn time_factor_from_zero_and_aliased_data() {
    // At t=.1, integrating k=20t gives .1. Same solve_ivp reference.
    let cs = ["u(x,0)=sin(pi*x)", "u(0,t)=0", "u(1,t)=0"];
    let s = pdsolve_at("u_t=20*t*((1+x)*u_x)_x", &cs, &[("x", 0.3), ("t", 0.1)]).unwrap();
    assert!((s.value - 0.21296913644320778).abs() < 1e-5);
    // sin(192πx) vanishes at every point of both coarsest meshes.
    let fast = ["u(x,0)=sin(192*pi*x)", "u_t(x,0)=0", "u(0,t)=0", "u(1,t)=0"];
    let x = 0.3128;
    let t = 0.0002;
    if let Ok(s) = pdsolve_at("u_tt=u_xx", &fast, &[("x", x), ("t", t)]) {
        assert!((s.value - (192. * PI * x).sin() * (192. * PI * t).cos()).abs() < 0.00005)
    }
}
