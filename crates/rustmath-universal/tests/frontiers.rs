use rustmath_universal::{Evidence, Status, solve};
#[test]
fn exact_phase_and_algebraic_power() {
    let affine = solve("integrate(cos(2048*x),x,0,1)");
    assert!(affine.rounding.unwrap().certified);
    let a = solve("integrate(x*cos(1000*x^2),x,0,1)");
    assert_eq!(a.evidence, Evidence::Certified, "{a:?}");
    assert!((a.value.unwrap() - 1000f64.sin() / 2000.).abs() < 1e-16);
    let a = solve("integrate((13*x^5+3)/(x^5+1)^(1/3),x)");
    assert_eq!(a.status, Status::Solved, "{a:?}");
    assert!(a.trace.iter().any(|t| t.contains("Rasyonel üs")), "{a:?}");
    let c = solve("integrate(x^3*cos(200*x^2),x,0,1)");
    assert_eq!(c.evidence, Evidence::Certified, "{c:?}");
    let expected = 200f64.sin() / 400. + (200f64.cos() - 1.) / 80000.;
    assert!((c.value.unwrap() - expected).abs() < 1e-16);
    let b = solve("integrate(x*cos(1000*x^3),x,0,1)");
    assert_eq!(b.evidence, Evidence::Numeric);
}
#[test]
fn moving_wave_faces() {
    let s = "pde(u_tt=u_xx+u_yy,u(0,y,t)=sin(y+t),u(1,y,t)=sin(y+t),u(x,0,t)=sin(t),u(x,1,t)=sin(1+t),u(x,y,0)=sin(y),u_t(x,y,0)=cos(y))";
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{a:?}");
    assert_ne!(
        solve(&s.replace("sin(1+t)", "sin(2+t)")).status,
        Status::Solved
    );
}
#[test]
fn more_enclosures() {
    for (f, x, s) in [
        ("softplus", "0", "0.693147180560"),
        ("logit", "1/4", "-1.098612288668"),
        ("normalpdf", "0", "0.398942280401"),
        ("erfcx", "1", "0.427583576156"),
    ] {
        let a = solve(&format!(r"certified(\operatorname{{{f}}}({x}),12)"));
        assert_eq!(a.result, s, "{a:?}");
        assert_eq!(a.evidence, Evidence::Certified);
    }
    assert_ne!(
        solve(r"certified(\operatorname{logit}(1),12)").status,
        Status::Solved
    );
}

#[test]
fn global_polynomial_minima() {
    let check = |s: &str| {
        serde_json::to_value(solve(s)).unwrap()["optimization"]["global_certificate"].clone()
    };
    let multi = check("optimize(x^4-2*x^2+y^4-8*y^2+5,x=1,y=2)");
    assert_eq!(multi["method"], "separable_sturm", "{multi}");
    assert_eq!(multi["minimum"], "-12");
    assert!(check("optimize(x^4-2*x^2+y^4-8*y^2,x=0,y=0)").is_null());
    let a = check("optimize(x^4-2*x^2,x=1)");
    assert_eq!(a["method"], "sturm_sign", "{a}");
    assert_eq!(a["minimum"], "-1");
    let b = check("optimize((x*y-1)^2+(x-y)^2,x=1,y=1)");
    assert_eq!(b["method"], "nonnegative_powers", "{b}");
    assert!(check("optimize(x^4-2*x^2,x=0)").is_null());
    assert!(check("optimize(x^4-3*x^3+x^2,x=0)").is_null());
    assert!(check("optimize(-x^4,x=0)").is_null());
    for k in 1..=7 {
        let good = check(&format!("optimize((x-1)^4*(x^2+{k})+3,x=1)"));
        assert_eq!(good["minimum"], "3", "{good}");
        let bad = check(&format!("optimize((x-1)^4*(x^2-{k})+3,x=1)"));
        assert!(bad.is_null(), "{bad}");
    }
}
