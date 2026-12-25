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
fn transfer() {
    assert_eq!(row("control(tf,1,1;1,0,1)", 0), [0.5, -0.5]);
    bad("control(tf,1,1;0,0,0)")
}
#[test]
fn state() {
    assert_eq!(
        row("control(state,1:1;0:1,0;1,1:0,0,0;0,1;1;1)", 2),
        [1., 1., 2.]
    );
    bad("control(state,1,1,1,1,1;2,0)")
}
#[test]
fn frequency() {
    let a = row("control(bode,1,1;1,1)", 0);
    near(a[1], -3.01029996);
    near(a[2], -45.);
    near(row("control(nichols,1,1;1,1)", 0)[0], -45.);
    near(row("control(nyquist,1,1;1,1)", 0)[2], -0.5)
}
#[test]
fn locus() {
    near(row("control(locus,1,1;2,0;2)", 1)[1], -4.);
    bad("control(locus,1,1;2,-1)")
}
#[test]
fn pid() {
    let a = row("control(pid,2,4,2,1)", 0);
    assert_eq!(a, [1.25, 0.25, 1.]);
    bad("control(pid,0,1,1,1)")
}
#[test]
fn regulators() {
    let k = row("control(lqr,1:1;0:1,0;1,1:0;0:1,1)", 0);
    near(k[0], 0.4220824404);
    near(k[1], 1.2439288539);
    near(row("control(lqr,1,1,1,1)", 0)[0], 0.618033989);
    near(row("control(lqg,1,1,1,1,1,1,1)", 1)[0], 0.618033989);
    bad("control(lqr,2,0,1,1)");
    bad("control(lqr,1,1,1,0)")
}
#[test]
fn mpc() {
    near(row("control(mpc,1,1,1,1,1,0,2,-2,2)", 0)[0], -0.6);
    near(row("control(mpc,1,1,1,1,1,0,3,-0.2,1)", 0)[0], -0.2)
}
#[test]
fn identification() {
    near(row("control(stability,dt,0.8)", 0)[0], 0.2);
    near(row("control(stability,ct,1;0;1)", 0)[0], 0.);
    let b = row("control(identify,1;0;1;0,0;2;1;2.5,1,1)", 0);
    near(b[0], 0.5);
    near(b[1], 2.);
    near(row("control(stability,dt,1;-0.5)", 0)[0], 0.5);
    near(row("control(stability,ct,0:1;-2:-3)", 0)[0], 1.);
    bad("control(identify,0;0;0,0;0;0,1,1)")
}
