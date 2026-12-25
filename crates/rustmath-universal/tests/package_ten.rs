use rustmath_universal::{Answer, Evidence, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s}: {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}
fn last(a: &Answer, i: usize) -> f64 {
    a.components.last().unwrap()[i].parse().unwrap()
}
fn near(v: f64, w: f64, d: f64) {
    assert!((v - w).abs() < d, "{v} != {w}")
}
#[test]
fn invariant_line() {
    let a = ok("flow_exact(x*y,y^2,2,1)");
    assert_eq!(a.evidence, Evidence::Exact);
    assert!(a.components[0][0].contains("1-(1)*t"));
    bad("flow_exact(x*y,-y^2,2,1)");
    for (s, expected) in [
        ("flow_exact(-x*y,x*y,1,1)", 2. / (1. + 1f64.exp())),
        ("flow_exact(1+x^2,0,0,1)", 0.5f64.tan()),
        ("flow_exact((1+x)^2,0,0,1)", 1.),
    ] {
        let a = ok(s);
        let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(&a.components[0][0]))
            .unwrap();
        near(
            rustmath_core::eval(&e, &std::collections::HashMap::from([("t".into(), 0.5)])).unwrap(),
            expected,
            1e-10,
        );
    }
}
#[test]
fn implicit_methods() {
    for s in ["bdf(-1000*x,1,1/100,4096)", "radau(-1000*x,1,1/100,80)"] {
        near(last(&ok(s), 1), (-10f64).exp(), 2e-6);
    }
    let a = ok("radau(-1000*(x-y);-y,1;1,1,32)");
    near(last(&a, 2), (-1f64).exp(), 1e-6);
    near(last(&a, 1), 1000. / 999. * (-1f64).exp(), 1e-6);
    bad("radau(y,1,1,10)");
}
#[test]
fn index_one() {
    let a = ok("dae_index1(-y,y-x^2,1,1,1,64)");
    near(last(&a, 1), 0.5, 0.0001);
    near(last(&a, 2), last(&a, 1).powi(2), 1e-9);
    bad("dae_index1(-y,y-x^2,1,0,1,8)");
    bad("dae_index1(-y,y^2-x,0,0,1,8)");
}

#[test]
fn history() {
    near(last(&ok("dde(z,1,1,2,64)"), 1), 3.5, 1e-10);
    near(last(&ok("dde(z,t,1,1,32)"), 1), -0.5, 1e-10);
    bad("dde(z,1,0.01,1,8)");
}
#[test]
fn ito() {
    let s = "sde(milstein,0,1,0,1,8,2048,42)";
    let a = ok(s);
    assert_eq!(a.components, ok(s).components);
    near(last(&a, 1), 0., 0.08);
    near(last(&a, 2), 1., 0.13);
    near(last(&ok("sde(euler,2,0,1,1,8,10,7)"), 1), 3., 1e-10);
    let b = ok("sde(milstein,0,x,1,1,1,2,42)");
    let w = last(&ok("sde(euler,0,1,0,1,1,2,42)"), 3);
    near(last(&b, 3), 1. + w + (w * w - 1.) / 2., 1e-10);
}

#[test]
fn transport() {
    // u=x+t, k=1+x, b=-2, c=1.
    let a = ok("parabolic(1+x,-2,1,2-x-t,x,t,1:1:2+t,1,1,16,20)");
    near(a.components[8][1].parse().unwrap(), 1.5, 1e-10);
    let a = ok("parabolic(1,0,0,0,sin(pi*x),0,0,1,0.1,32,128)");
    near(
        a.components[16][1].parse().unwrap(),
        (-0.1 * std::f64::consts::PI.powi(2)).exp(),
        0.003,
    );
    bad("parabolic(-1,0,0,0,0,0,0,1,1,4,4)");
}

#[test]
fn spectral_and_mesh() {
    let a = ok("chebyshev_bvp(1,2+x*(1-x),0,0,16)");
    near(a.components[8][1].parse().unwrap(), 0.25, 1e-10);
    let a = ok("adaptive_fem(0,2,0,0,3)");
    assert!(a.components.len() > 9);
    for r in a.components {
        let x = r[0].parse::<f64>().unwrap();
        near(r[1].parse().unwrap(), x * (1. - x), 1e-10)
    }
    let a = ok("adaptive_fem(0,exp(-100*x),0,0,4)");
    assert!(a.components[1][0].parse::<f64>().unwrap() < 0.05);
    bad("chebyshev_bvp(-1,2,0,0,8)");
}

#[test]
fn dynamics() {
    let a = ok("phase(-x-y,x-y,0,0,1,0,1)");
    assert!(a.result.starts_with("stable focus"));
    near(last(&a, 1), (-1f64).exp() * 1f64.cos(), 1e-6);
    assert!(
        ok("phase(y,-x,0,0,1,0,1)")
            .result
            .starts_with("nonhyperbolic")
    );
    bad("phase(x,y,0,1,1,1,1)");
    for (f, k) in [
        ("p-x^2", "saddle-node"),
        ("p*x-x^2", "transcritical"),
        ("p*x-x^3", "supercritical pitchfork"),
        ("p*x+x^3", "subcritical pitchfork"),
    ] {
        assert_eq!(ok(&format!("bifurcation({f},0,0)")).result, k);
    }
    assert_eq!(ok("bifurcation((p-2)-(x-1)^2,1,2)").result, "saddle-node");
    bad("bifurcation(x^4+p,0,0)");
}

#[test]
fn rectangle() {
    // u=x²+t*y², with nonuniform time-dependent data on every side.
    let a = ok("parabolic2d(2,3,y^2-4-6*t,x^2,x^2+t*y^2,2,1,1,12,8,20)");
    assert_eq!(a.components.len(), 117);
    for row in a.components {
        let v = row
            .iter()
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        near(v[2], v[0] * v[0] + v[1] * v[1], 1e-9);
    }
    bad("parabolic2d(1,1,0,1,0,1,1,1,8,8,8)");
}
