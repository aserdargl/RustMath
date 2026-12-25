use rustmath_universal::{Answer, Evidence, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s}: {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved)
}
fn first(a: &Answer) -> Vec<f64> {
    a.components[0].iter().map(|s| s.parse().unwrap()).collect()
}
#[test]
fn bound() {
    let a = ok("global(bound,(x^2-2)^2,x:-3:3,0.000001,1000)");
    assert!(a.value.unwrap() < 0.000001);
    let a = solve("global(bound,x,x:0:1,1e-12,1)");
    assert_eq!(a.status, Status::Partial);
    bad("global(bound,1/x,x:-1:1,0.01,30)");
}
#[test]
fn inclusions() {
    let a = ok("global(newton,x^2-2,x:1:2)");
    let b = first(&a);
    assert!(b[0] < 2f64.sqrt() && b[1] > 2f64.sqrt());
    let a = ok("global(krawczyk,x^2+y-3;x-y,x:1.2:1.4;y:1.2:1.4)");
    assert_eq!(a.evidence, Evidence::Certified);
    bad("global(krawczyk,x^2,x:-1:1)");
}
#[test]
fn mixed() {
    let a = ok("global(mixed,(x-1.8)^2+(y-0.5)^2,x:0:4;y:0:1,x,x+y-2.75,0.00001,500)");
    assert_eq!(first(&a), [2., 0.5]);
    bad("global(mixed,x,x:0.1:0.9,x,-,0.1,50)");
}

#[test]
fn programs() {
    let a = ok("global(lp,-3*x-2*y,x;y,x>=0;y>=0;x+y<=4;x<=2)");
    assert_eq!(a.result, "-10");
    assert_eq!(first(&a), [2., 2.]);
    let a = ok("global(qp,x^2+y^2,x;y,x+y=1)");
    assert_eq!(a.result, "1/2");
    assert_eq!(a.components[0], ["1/2", "1/2"]);
    bad("global(qp,-x^2,x,x>=0;x<=1)");
    bad("global(lp,x,x,x>=2;x<=1)");
}
#[test]
fn front() {
    let a = ok("global(pareto,x^2;(x-1)^2,x:-1:2,12)");
    assert_eq!(a.components.len(), 5);
    assert_eq!(a.evidence, Evidence::Sampled);
}

#[test]
fn evolution() {
    for op in ["de", "cmaes"] {
        let s = format!("global({op},(x+y-1)^2+4*(x-y-2)^2,x:-5:5;y:-5:5,2000,12)");
        let a = ok(&s);
        assert_eq!(a.components, ok(&s).components);
        assert_eq!(a.evidence, Evidence::Sampled);
        assert!(a.value.unwrap() < 1e-7, "{a:?}");
    }
}
#[test]
fn gp() {
    let a = ok("global(bayes,(x-0.37)^2,x:0:1,24,7)");
    assert!(a.value.unwrap() < 0.001, "{a:?}");
    assert_eq!(a.evidence, Evidence::Sampled);
}

#[test]
fn proof_replay() {
    use rustmath_universal::numerics::verify_minimum;
    let s = "global(bound,(x^2-2)^2,x:-3:3,0.000001,1000)";
    let a = ok(s);
    assert_eq!(a.evidence, Evidence::Certified);
    let proof = &a.components[2][0];
    assert!(verify_minimum(s, proof));
    let mut p: serde_json::Value = serde_json::from_str(proof).unwrap();
    p["splits"][0] = 99999.into();
    assert!(!verify_minimum(s, &p.to_string()));
    assert!(!verify_minimum(
        "global(bound,x^2,x:0:1,0.000001,1000)",
        proof
    ));
    let s = "global(mixed,-x-y,x:0:4;y:0:4,x;y,x+y-3,0.0001,500)";
    let a = ok(s);
    assert_eq!(a.value, Some(-3.));
    assert!(verify_minimum(s, &a.components[2][0]));
}
