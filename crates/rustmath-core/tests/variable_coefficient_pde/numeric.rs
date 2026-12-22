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

#[test]
fn exact_solutions_are_evaluated_inside_their_domain() {
    // Independent values: SciPy jn_zeros/quad, Black-Scholes formula, 15-digit mpmath series.
    let at = |eq: &str, cs: &[&str], pt: &[(&str, f64)]| pdsolve_at(eq, cs, pt);
    let disc = ["u(2,t)=0", "u(r,0)=4-r^2"];
    let call = ["V(S,1)=\\max(S-100,0)"];
    let bs = "V_t+0.02S^2V_{SS}+0.05S V_S-0.05V=0";
    let euler = ["u(1,t)=0", "u(2,t)=0", "u(x,0)=(x-1)(2-x)"];
    for (eq, cs, pt, want) in [
        ("u_t=u_{rr}+\\frac{1}{r}u_r", &disc[..], [("r", 0.7), ("t", 0.3)], 2.3705679331275884),
        (bs, &call[..], [("S", 105.), ("t", 0.4)], 11.00269883994197),
        ("u_t=x^2 u_{xx}", &euler[..], [("x", 1.4), ("t", 0.02)], 0.164241534785815),
        ("u_t+x u_x=0", &["u(x,0)=\\cos(x)"], [("x", 0.9), ("t", 0.5)], (0.9 * (-0.5_f64).exp()).cos()),
    ] {
        let s = at(eq, cs, &pt).unwrap_or_else(|e| panic!("{eq}: {e}"));
        assert!((s.value - want).abs() < 1e-8 * (1. + want), "{eq}: {} != {want}", s.value);
        assert!(s.method.starts_with("Doğrulanmış çözüm"), "{}", s.method);
    }
    let radial = "u_t=u_{rr}+\\frac{1}{r}u_r";
    for pt in [[("r", 2.5), ("t", 0.3)], [("r", -0.1), ("t", 0.3)], [("r", 0.7), ("t", -0.3)], [("r", 0.7), ("r", 0.3)]] {
        assert!(at(radial, &disc, &pt).is_err(), "{pt:?}");
    }
    let wave = ["u(1,t)=0", "u(r,0)=1-r^2", "u_t(r,0)=0"];
    let e = at("u_{tt}=u_{rr}+\\frac{1}{r}u_r", &wave, &[("r", 0.3), ("t", 0.4)]).unwrap_err();
    assert!(e.starts_with("Kesin çözüm bulundu"), "{e}");
    assert!(at(bs, &call, &[("S", 105.), ("t", 1.4)]).is_err());
    assert!(at(bs, &call, &[("S", 105.)]).is_err());
    assert!(at(bs, &call, &[("S", 105.), ("t", 0.4), ("x", 1.)]).is_err());
}

#[test]
fn printed_bessel_series_reads_back() {
    let s = pdsolve("u_t=u_{rr}+\\frac{1}{r}u_r", &["u(2,t)=0", "u(r,0)=4-r^2"]).unwrap();
    let text = rustmath_core::expr_to_latex(s.rhs());
    let back = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(&text)).unwrap();
    let v = eval(&back, &[("r".to_string(), 0.7), ("t".to_string(), 0.3)].into()).unwrap();
    assert!((v - 2.3705679331275884).abs() < 1e-8, "{v}");
}
