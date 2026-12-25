use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn row(s: &str, i: usize) -> Vec<f64> {
    ok(s).components[i]
        .iter()
        .map(|x| x.parse().unwrap())
        .collect()
}
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-6, "{x} vs {y}")
}

#[test]
fn pi() {
    assert_eq!(row("eng(pi,kg,m,s,N)", 0), [-1., -1., 2., 1.]);
    assert_eq!(row("eng(pi,m^2,m)", 0), [-1., 2.]);
    assert_eq!(ok("eng(pi,m,s)").value, Some(0.));
    bad("eng(pi,degC,K)")
}
#[test]
fn convert() {
    near(row("eng(convert,32;212,degF,degC)", 0)[1], 100.);
    near(row("eng(convert,30,dBm,W)", 0)[0], 1.);
    near(row("eng(convert,1,W,dBW)", 0)[0], 0.);
    bad("eng(convert,1,s,m)");
    bad("eng(convert,0,W,dBm)")
}
#[test]
fn gas() {
    near(row("eng(gas,86100,300,287,1005)", 0)[0], 1.);
    near(row("eng(sutherland,300,300,1.8e-5,110)", 0)[0], 1.8e-5);
    bad("eng(gas,100,0,1,2)")
}
#[test]
fn solid() {
    near(
        row("eng(elastic,200,0.25,0.01,-0.0025,-0.0025,0,0,0)", 0)[6],
        2.,
    );
    bad("eng(elastic,1,0.5,0,0,0,0,0,0)")
}
#[test]
fn electro() {
    near(row("eng(wave,1,1,2)", 0)[2], 0.5);
    near(row("eng(faraday,20,0.1,3)", 0)[0], -6.);
    bad("eng(wave,0,1,1)")
}
#[test]
fn transfer() {
    near(row("eng(wall,1,1,2,2,3,330,300)", 0)[2], 45.);
    near(row("eng(fick,2,3,4,5,2)", 0)[1], 8.)
}
#[test]
fn pipe() {
    near(row("eng(pipe,1000,0.001,0.1,0.01,1,0)", 0)[2], 32.);
    near(row("eng(pipe,1000,0.001,1,0.1,1,0)", 0)[1], 0.01798977);
    bad("eng(pipe,1000,0.001,0.3,0.01,1,0)")
}
#[test]
fn composite() {
    let r = row("eng(composite,100,0.2,10,0.3,0.5)", 0);
    near(r[0], 55.);
    near(r[1], 200. / 11.);
    bad("eng(composite,1,0,1,0,2)")
}
