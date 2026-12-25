use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

use std::f64::consts::PI;
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-10, "{x} {y}")
}
#[test]
fn extension() {
    let s = "(7*x+10)/(sqrt(x+1)*(x+2)^(1/3))";
    let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(s)).unwrap();
    let r = rustmath_core::risch::risch_integrate_with_conditions(&e, "x");
    assert!(
        matches!(r.outcome, rustmath_core::risch::RischOutcome::Elementary(_)),
        "{r:?}"
    );
    assert_eq!(r.conditions.len(), 2);
    assert!(
        ok(&format!("integrate({s},x)"))
            .trace
            .iter()
            .any(|s| s.contains("Algebraic product"))
    )
}
#[test]
fn rules() {
    ok("quad(rule,2*x*cos(x^2)+2*x*exp(x^2),x)");
    for f in ["sin", "exp", "cos"] {
        assert!(
            ok(&format!("quad(rule,2*x*{f}(x^2),x)"))
                .trace
                .contains(&format!("u-{f}"))
        )
    }
    bad("quad(rule,x*cos(x^3),x)")
}
#[test]
fn transforms() {
    near(ok("quad(binomial,1,1,1)").value.unwrap(), 2f64.ln());
    let r = ok("quad(binomial,1/2,2,1)");
    assert!(r.result.contains("2F1") && r.result.contains("G(2,2"));
    bad("quad(binomial,0,1,2)")
}
#[test]
fn nested() {
    assert_eq!(ok("quad(multi,x+y,x:0:y,y:0:1)").result, "1/2");
    assert_eq!(ok("quad(multi,1,x:0:y,y:0:z,z:0:1)").result, "1/6");
    bad("quad(multi,1,x:0:x,y:0:1)")
}
#[test]
fn complex() {
    let r = ok("quad(contour,1/(x^2+1),x,0,1,0.5)");
    near(r.components.last().unwrap()[0].parse().unwrap(), PI);
    let p = ok("quad(contour,(x+2)/(x-1)^2,x,1,0,1)");
    near(p.components.last().unwrap()[1].parse().unwrap(), 2. * PI);
    bad("quad(contour,1/x,x,1,0,1)")
}
#[test]
fn improper() {
    near(ok("quad(pv,1/x,x,-1,2)").value.unwrap(), 2f64.ln());
    near(
        ok("quad(singular,(1+x)/sqrt(x),x,1)").value.unwrap(),
        8. / 3.,
    );
    bad("quad(pv,1/x^2,x,-1,1)");
    bad("quad(pv,1/x,x,0,1)")
}
#[test]
fn waves() {
    bad("quad(filon,1/(x-0.3),x,0,1,1000,8)");
    bad("quad(levin,1/x,x,-1,1,500,16)");
    for method in ["filon", "levin"] {
        let a = ok(&format!("quad({method},1,x,0,1,1000,8)"));
        near(a.components[0][0].parse().unwrap(), 1000f64.sin() / 1000.);
        near(
            a.components[0][1].parse().unwrap(),
            (1. - 1000f64.cos()) / 1000.,
        )
    }
}
#[test]
fn bounds() {
    let a = ok("quad(cert,1/(1+x^2),x,0,1,128)");
    let [l, h] = a.enclosure.unwrap();
    assert!(l <= PI / 4. && h >= PI / 4. && h - l < 0.001);
    assert_eq!(a.evidence, rustmath_universal::Evidence::Certified);
    bad("quad(cert,1/x,x,-1,1,32)")
}
