use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-9, "{x} vs {y}")
}
fn eval(s: &str) -> f64 {
    let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(s)).unwrap();
    rustmath_core::eval(
        &e,
        &std::collections::HashMap::from([("r".into(), 2.), ("x".into(), 0.75), ("y".into(), 0.2)]),
    )
    .unwrap()
}
#[test]
fn ranks() {
    assert_eq!(
        ok("tensor(outer,[1,2],[[1,2],[3,4]])").components[3],
        ["6", "8"]
    );
    assert_eq!(
        ok("tensor(permute,[[1,2],[3,4]],1;0)").components[0],
        ["1", "3"]
    );
    bad("tensor(permute,[1],0;0)");
}
#[test]
fn einstein() {
    assert_eq!(
        ok("tensor(einsum,ij;jk->ik,[[1,2],[3,4]],[[2,0],[0,3]])").components[1],
        ["6", "12"]
    );
    assert_eq!(ok("tensor(einsum,ii->,[[2,3],[4,5]])").result, "7");
    bad("tensor(einsum,i;i->,[1,2],[1])")
}
#[test]
fn charts() {
    let a = ok("tensor(coords,cyl,cart,2;pi/2;3,1;0;0)");
    near(a.components[0][1].parse().unwrap(), 2.);
    near(a.components[1][1].parse().unwrap(), 1.);
    let b = ok("tensor(coords,cart,sphere,0;2;0)");
    near(
        b.components[0][1].parse().unwrap(),
        std::f64::consts::FRAC_PI_2,
    );
    bad("tensor(coords,cart,cyl,0;0;0,1;2;3)")
}
#[test]
fn derivative() {
    let a = ok("tensor(cov,r;y,diag(1,r^2),u,[1,0])");
    near(eval(&a.components[1][1]), 0.5);
    let a = ok("tensor(cov,r;y,diag(1,r^2),d,[1,0])");
    near(eval(&a.components[1][1]), 2.);
    let a = ok("tensor(contra,r;y,diag(1,r^2),scalar,y)");
    near(eval(&a.components[0][1]), 0.25);
    let a = ok("tensor(cov,r;y,diag(1,r^2),dd,[[1,0],[0,r^2]])");
    for s in a.components.iter().flatten() {
        near(eval(s), 0.)
    }
}
#[test]
fn metric() {
    near(
        eval(&ok("tensor(christoffel,r;y,diag(1,r^2))").components[1][1]),
        -2.,
    );
    near(
        eval(&ok("tensor(raise,r;y,diag(1,r^2),0,[1,2])").components[0][1]),
        0.5,
    );
    bad("tensor(inverse,x;y,diag(1,0))");
    bad("tensor(metric,x;x,diag(1,1))")
}
#[test]
fn curvature() {
    near(eval(&ok("tensor(scalar,x;y,diag(1,sin(x)^2))").result), 2.);
    near(
        eval(&ok("tensor(ricci,x;y,diag(1,sin(x)^2))").components[0][0]),
        1.,
    );
    for s in ok("tensor(riemann,r;y,diag(1,r^2))")
        .components
        .iter()
        .flatten()
    {
        near(eval(s), 0.)
    }
}
#[test]
fn forms() {
    assert_eq!(ok("tensor(wedge,x;y,1,[0,1],1,[1,0])").result, "[-1]");
    assert_eq!(ok("tensor(exterior,x;y,1,[-y,x])").result, "[2]");
    assert_eq!(ok("tensor(exterior,x;y;z,1,[y,x,0])").result, "[0, 0, 0]");
}
#[test]
fn differentiation() {
    let a = ok("tensor(ad,x;y,2;3,[x*y,x^2+y])");
    assert_eq!(a.components[0], ["6", "3", "2"]);
    assert_eq!(a.components[1], ["7", "4", "1"]);
    assert_eq!(
        ok("tensor(partial,x;y,[x*y,x+y])").components[1],
        ["1", "1"]
    );
    assert_eq!(ok("tensor(simplify,[x-x,x*1])").result, "[0, x]")
}
