use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn rows(a: Answer) -> Vec<Vec<f64>> {
    a.components
        .iter()
        .map(|r| r.iter().map(|s| s.parse().unwrap()).collect())
        .collect()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8, "{x} vs {y}")
}
#[test]
fn dimensions() {
    for (kind, d) in [("quad", 2), ("hex", 3)] {
        let a = ok(&format!("field(fem,{kind},1,2,1,0)"));
        assert_eq!(a.components.len(), 3usize.pow(d));
        assert!(rows(a).iter().any(|r| r[d as usize] > 0.))
    }
}
#[test]
fn linear() {
    for kind in ["quad", "tri", "tet", "hex"] {
        let b = if kind == "tet" || kind == "hex" {
            "x+y+z"
        } else {
            "x+y"
        };
        for r in rows(ok(&format!("field(fem,{kind},1,3,0,{b})"))) {
            close(*r.last().unwrap(), r[..r.len() - 1].iter().sum())
        }
    }
}
#[test]
fn quadratic() {
    for kind in ["quad", "tri", "tet", "hex"] {
        for r in rows(ok(&format!("field(fem,{kind},2,2,-4,x^2+y^2)"))) {
            close(*r.last().unwrap(), r[0] * r[0] + r[1] * r[1])
        }
    }
    bad("field(fem,tet,3,2,0,0)")
}
#[test]
fn adaptive() {
    let a = ok("field(adapt,tri,4,exp(-30*(x^2+y^2)),0,2)");
    assert!(a.components.len() > 25 && a.components.len() < 289);
    assert_eq!(ok("field(adapt,quad,4,0,x,2)").components.len(), 25)
}
#[test]
fn volumes() {
    for r in rows(ok("field(fvm,12,0,x+y)")) {
        close(r[2], r[0] + r[1])
    }
}
#[test]
fn spectral_dg() {
    for r in rows(ok("field(spectral,2,-6*x,x^3)")) {
        close(r[2], r[0].powi(3))
    }
    let a = rows(ok("field(dg,1+sin(2*pi*x),1,32,0.25,64)"));
    close(a.iter().map(|r| r[1]).sum::<f64>(), 32.);
    for r in a {
        assert!((r[1] - (1. - (std::f64::consts::TAU * r[0]).cos())).abs() < 0.004)
    }
    bad("field(dg,1,1,16,1,1)")
}
#[test]
fn nonlinear() {
    for r in rows(ok("field(system,-u*v,u*v,1,1,0.01,0.01,8,0.5,128)")) {
        close(r[1] + r[2], 2.);
        assert!((r[1] - (1. - 0.5f64.tanh())).abs() < 1e-5)
    }
    bad("field(system,0,0,0,0,1,1,32,1,1)")
}
#[test]
fn coupled() {
    let a = rows(ok("field(thermo,2,1,10,0.1,20)"));
    close(a[10][1], 0.25);
    close(a[20][2], 0.);
    close(a[0][3], -0.16625);
    bad("field(thermo,1,0,1,1,10)")
}
