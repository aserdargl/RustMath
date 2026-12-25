use rustmath_universal::{
    Answer, Reason, Status, solve,
    strategy::{Method::*, Planner, Policy},
};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
#[test]
fn classify() {
    assert_eq!(
        ok("smart(x^2=4)").assurance.plan.unwrap().class,
        "polynomial:2"
    );
    assert_ne!(solve("smart(smart(1))").status, Status::Solved)
}
#[test]
fn alternatives() {
    let p = ok("smart(1/3)").assurance.plan.unwrap();
    assert_eq!(p.candidates, vec![Native, Decimal]);
}
#[test]
fn dynamic() {
    assert_eq!(
        ok("smart(x^2=4)").assurance.plan.unwrap().selected,
        Some(Rational)
    );
    assert_eq!(
        ok("smart(x^2=4,fast,10,200000,5000)")
            .assurance
            .plan
            .unwrap()
            .selected,
        Some(Native)
    )
}
#[test]
fn fallback() {
    let a = ok("smart(x^2=2)");
    let p = a.assurance.plan.unwrap();
    assert_eq!(p.selected, Some(Sturm));
    assert!(p.attempts[0].reason.is_some())
}
#[test]
fn hybrid() {
    let a = ok("smart((x^2-2)/(x-1)=0)");
    assert_eq!(a.roots.len(), 2);
    assert!(a.roots.iter().all(|r| r.residual < 1e-10));
    assert!(!a.conditions.is_empty())
}
#[test]
fn decompose() {
    let a = ok("smart((x^2-2)*(x-3)=0)");
    assert_eq!(a.roots.len(), 3);
    assert_eq!(a.assurance.plan.unwrap().selected, Some(Factors))
}
#[test]
fn learning() {
    let mut p = Planner::default();
    let f = |p: &mut Planner| {
        p.solve("x^2=2", Policy::default())
            .assurance
            .plan
            .unwrap()
            .attempts
            .len()
    };
    assert_eq!(f(&mut p), 2);
    let mut saved = serde_json::from_str(&serde_json::to_string(&p).unwrap()).unwrap();
    assert_eq!(f(&mut saved), 1)
}
#[test]
fn budget() {
    for s in [
        "smart(1,fast,10,10,300)",
        "smart(1,strict,10,100000,0)",
        "smart(1,fast,1001,100000,1000)",
    ] {
        assert_eq!(solve(s).reason, Some(Reason::ResourceLimit), "{s}")
    }
    assert_eq!(
        ok("smart(sqrt(2),strict,32,100000,2000)")
            .rounding
            .unwrap()
            .digits,
        32
    );
    assert_ne!(
        solve("smart(x^2=2,strict,20,1000000,1000)").evidence,
        rustmath_universal::Evidence::Numeric
    )
}
