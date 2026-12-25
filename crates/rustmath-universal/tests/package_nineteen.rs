use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

#[test]
fn factors() {
    assert_eq!(
        ok("algebra(factor,(2*x+5*y+7*z-11)*(x+3*y-4*z+2))").components[0].len(),
        2
    );
    bad("algebra(factor,x+y)");
    assert_eq!(ok("algebra(factor,x^4-y^4)").components[0].len(), 3);
    assert!(ok("algebra(factor,x^2+2*x*y+y^2)").components[0].len() >= 2)
}
#[test]
fn bases() {
    for s in [
        "x*y-1;y^2-x,x,y",
        "x^2+y^2-1;x-y,x,y",
        "x*y-z;y*z-x;x*z-y,x,y,z",
        "x+y;x+y;x-y,x,y",
    ] {
        let mut b = ok(&format!("groebner({s})")).components;
        b.sort();
        for method in ["f4", "f5"] {
            let mut r = ok(&format!("{method}({s})")).components;
            r.sort();
            assert_eq!(b, r, "{method} {s}")
        }
    }
}
#[test]
fn fields() {
    assert_eq!(ok("algebra(field,t^3-2,t)").components[0].len(), 3);
    bad("algebra(field,t^2-4,t)")
}
#[test]
fn extension() {
    assert_eq!(
        ok("algebra(field,t^2-2,t,1/(t+1))").components[1],
        ["-1", "1"]
    );
    bad("algebra(field,t^2-2,t,1/(t^2-2))")
}
#[test]
fn minors() {
    assert_eq!(ok("algebra(resultant,x^2-2,x-3,x)").result, "7");
    let a = ok("algebra(subresultants,x^2-1,x^2-x,x)");
    assert_eq!(a.components[0][1], "0");
    assert_eq!(a.components.len(), 2)
}
#[test]
fn params() {
    let a = ok("algebra(exists,x>=a;y>=b;x+y<c,x,y)");
    assert!(["a", "b", "c", "<"].iter().all(|s| a.result.contains(s)));
    assert_eq!(ok("algebra(exists,x>1;x<=1,x)").result, "false")
}
#[test]
fn cells() {
    assert_eq!(ok("algebra(qe,forall,x^2>=t,x,t)").components.len(), 2);
    assert_eq!(ok("algebra(qe,exists,x^2<t,x,t)").components.len(), 1);
    assert!(ok("algebra(qe,exists,a*x<b;c*x>d,x)").result.contains("∨"));
    assert!(
        ok("algebra(qe,forall,a*x^2+b*x+c<=0,x)")
            .result
            .contains("∧")
    );
    assert_eq!(ok("algebra(cells,x>=t^2;x<=2,x,t)").components.len(), 3);
    assert_eq!(ok("algebra(cells,x>t^2;x<2,x,t)").components.len(), 1)
}
#[test]
fn piece() {
    assert_eq!(ok("algebra(piece,x<0,-x,x)").components.len(), 2);
    assert_eq!(ok("algebra(piece,x<0,-x,x,x:-3)").result, "3");
    assert_eq!(ok("algebra(piece,x>0,1/x,0,x:0)").result, "0")
}
