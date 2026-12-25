use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn last(a: &Answer, i: usize) -> f64 {
    a.components.last().unwrap()[i].parse().unwrap()
}
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8, "{x} != {y}")
}
#[test]
fn radial() {
    let a = ok("dynamics(flow,x,2*y+3*x^2,1,0)");
    assert!(a.components[1][0].contains("(3)*t"));
    ok("dynamics(flow,x-y-x*(x^2+y^2),y+x-y*(x^2+y^2),1,0)");
    bad("dynamics(flow,x-y-x*(x^2+y^2),y+x-y*(x^2+y^2)+x*y,1,0)");
    for alpha in ["0", "1"] {
        let a = ok(&format!("dynamics(radial,{alpha},-1,2,1,0)"));
        assert_eq!(a.components.len(), 2);
        for (i, s) in a.components.iter().enumerate() {
            let f = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(&s[0])).unwrap();
            let env = std::collections::HashMap::from([("t".into(), 0.5)]);
            let r = if alpha == "0" { 1. / 2f64.sqrt() } else { 1. };
            near(
                rustmath_core::eval(&f, &env).unwrap(),
                r * if i == 0 { 1f64.cos() } else { 1f64.sin() },
            );
        }
    }
}
#[test]
fn lie() {
    let a = ok("dynamics(lie,scale,2*u)");
    assert_eq!(a.components.len(), 2);
    assert!(!a.conditions.is_empty());
    ok("dynamics(lie,translate,u+1,1)");
    bad("dynamics(lie,scale,x+u)")
}
#[test]
fn high() {
    let a = solve("dae_system(v;w;z,x-t^3,0,1,x=0;v=0;w=0,z=1,8,high)");
    assert!(
        matches!(a.status, Status::Partial | Status::Solved),
        "{a:?}"
    );
    assert!(a.trace.iter().any(|s| s.contains("indis-4")));
    near(last(&a, 1), 1.);
    near(last(&a, 4), 6.);
    bad("dae_system(v;w;z,x-t^3,0,1,x=0;v=0;w=1,z=1,8,high)")
}
#[test]
fn delay() {
    near(last(&ok("dynamics(delay,u+v,1,1;2+t,2,32)"), 1), 6.);
    bad("dynamics(delay,u,1,t,1,16)")
}
#[test]
fn sde() {
    let s = "dynamics(sde,0;0,1;0|2;0,0;0,1,8,128,45)";
    let a = ok(s);
    assert_eq!(a.components, ok(s).components);
    near(last(&a, 1), 2. * last(&a, 0));
    assert!(last(&a, 1) > 1.);
    bad("dynamics(sde,0;0,1|1;0,0;0,1,8,20,5)")
}
#[test]
fn fractional() {
    near(
        last(&ok("dynamics(caputo,1,0.5,0,1,64)"), 1),
        2. / std::f64::consts::PI.sqrt(),
    );
    bad("dynamics(caputo,x,1,1,1,8)")
}
#[test]
fn boundary() {
    let a = ok("dynamics(layer,1,0.01,1,1,1,1,100)");
    near(a.components[0][3].parse().unwrap(), 1.);
    near(a.components[50][3].parse().unwrap(), 0.5);
    near(last(&a, 3), 1.)
}
#[test]
fn chaos() {
    let a = ok("dynamics(map,r*x*(1-x),0.5,2,2,1,4,8)");
    assert_eq!(a.components[0][2], "-∞");
    let a = ok("dynamics(map,r*x*(1-x),0.123,3.2,4,3,100,1024)");
    assert_eq!(a.components.len(), 3072);
    assert!((last(&a, 2) - 2f64.ln()).abs() < 0.02);
    assert!(a.components[0][2].parse::<f64>().unwrap() < 0.)
}
