use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn cost(s: &str, v: f64) {
    assert!(
        (ok(s).value.unwrap() - v).abs() < 1e-6,
        "{s} {:?}",
        solve(s)
    )
}
#[test]
fn mixed() {
    use rustmath_universal::numerics::design::*;
    let n = 2000;
    let m = MixedModel {
        cost: vec![-1.; n],
        variables: vec![Variable::Binary; n],
        constraints: vec![LinearRow {
            terms: (0..n).map(|i| (i, 1.)).collect(),
            rhs: 1000.,
        }],
    };
    assert_eq!(m.solve(100, 0.).unwrap().cost, -1000.);
    cost("global(milp,-3;-2,b;b,2;2<=3,1000,0)", -3.);
    bad("global(milp,1,b,1<=-1,1000,0)")
}
#[test]
fn interior() {
    cost("global(interior,1,0,2,-1;1)", 1.);
    cost("global(interior,-4,2,1,0;1|3;-1)", -4.);
    bad("global(interior,1,0,0,-1;1)")
}
#[test]
fn sqp() {
    cost("global(sqp,x^2+y^2,x:1;y:1,x+y-1,none)", 0.5);
    cost("global(sqp,(x-3)^2,x:0,none,x-1)", 4.);
    cost("global(sqp,x^2+y^2,x:2;y:2,x*y-1,none)", 2.)
}
#[test]
fn sdp() {
    cost("global(sdp,1,0,3,0;1|2;0|2;0|0;1)", 2.);
    bad("global(sdp,1,0,3,0;1|1;0|2;0|0;1)")
}
#[test]
fn socp() {
    cost("global(socp,1,0,6,0;1|3;0|4;0)", 5.);
    bad("global(socp,1,0,4,0;1|3;0|4;0)")
}
#[test]
fn material() {
    cost("global(topology,1;1,0.5,1e-15,3)", 16.);
    for op in ["shape", "topology"] {
        cost(&format!("global({op},1;1,0.5,0.05,3)"), 16.);
        let a = ok(&format!("global({op},1;2;3,0.5,0.05,3)"));
        assert_eq!(a.components.len(), 4);
        assert!(a.components[0][2] > a.components[0][0]);
    }
}
#[test]
fn uncertainty() {
    cost("global(robust,1;0|0;1,c:0:1;c:0:1,-1;-1<=-1)", 0.5);
    cost(
        "global(stochastic,1;0|0;1,c:0:1;c:0:1,-1;-1<=-1,0.75;0.25)",
        0.25,
    )
}
#[test]
fn adjoint() {
    cost("global(adjoint,2;0|0;4,4;8,1;1,1;0|0;0,0;0,0)", -1.);
    bad("global(adjoint,0,1,1,1,0,0)")
}
