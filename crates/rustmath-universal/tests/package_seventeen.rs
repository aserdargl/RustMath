use rustmath_universal::{Answer, Status, assurance::Level, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{a:?}");
    a
}
#[test]
fn cross() {
    assert_eq!(ok("diff(x^2,x)").assurance.level, Level::Verified);
    assert!(!ok("1/3").assurance.checks.is_empty());
    assert!(!ok("diff(x^3,x)").assurance.checks.is_empty());
}
#[test]
fn intervals() {
    let a = ok("enclose(x-x,x:-2:2,8)");
    let [l, h] = a.enclosure.unwrap();
    assert!(l <= 0. && h >= 0. && h - l < 1e-12);
    assert_ne!(solve("enclose(1/x,x:-1:1,8)").status, Status::Solved)
}
#[test]
fn precision() {
    let a = ok("certified(sqrt(2)*10^30,10)");
    assert!(a.assurance.working_digits.len() > 1, "{a:?}")
}
#[test]
fn domain() {
    let a = ok("simplify((x^2-1)/(x-1))");
    assert!(!a.conditions.is_empty());
}
#[test]
fn omissions() {
    assert_eq!(
        ok("audit(roots,x^2+1=0,x,empty)").assurance.complete,
        Some(true)
    );
    assert_eq!(
        ok("audit(roots,(10000000000*x-1)/x=0,x,0)")
            .assurance
            .complete,
        Some(false)
    );
    let a = ok("audit(roots,(x^2-1)/(x-1)=0,x,1)");
    assert_eq!(a.assurance.warnings.len(), 2);
    assert_eq!(ok("x^2=4").assurance.complete, Some(true))
}
#[test]
fn loss() {
    let a = ok("10^20+1-10^20");
    assert!(!a.assurance.warnings.is_empty(), "{a:?}");
    assert!(!ok("10^400").assurance.warnings.is_empty())
}
#[test]
fn witness() {
    let pole = ok("audit(x/x,1,x)").assurance.regression.unwrap();
    assert_eq!((pole.point, pole.expected), (0, None));
    let r = ok("audit(x^2,x,x)").assurance.regression.unwrap();
    assert_eq!(r.point, -1);
    assert!(r.passes("x*x").unwrap());
    assert!(!r.passes("x").unwrap());
    assert!(r.passes("sin(x)").is_err());
    assert_eq!(
        ok(&r.input).assurance.regression.unwrap().expected,
        r.expected
    );
    assert_eq!(solve("audit(x,x,x)").assurance.level, Level::Unknown)
}
#[test]
fn report() {
    assert_eq!(ok("2+2").assurance.level, Level::Exact);
    assert_eq!(ok("certified(sqrt(2),9)").assurance.level, Level::Certified);
    assert_eq!(solve("1/0").assurance.level, Level::Unknown)
}
