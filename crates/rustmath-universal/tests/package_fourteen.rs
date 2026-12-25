use rustmath_universal::{Answer, Evidence, Status, proof::verify_certificate, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}
#[test]
fn derivation() {
    let a = ok("proof(derive,(x^2-1)/(x-1)=0,x)");
    assert_eq!(a.result, "{-1}");
    assert!(a.trace.iter().any(|s| s.contains("tanımsız")));
    let a = ok("explain(x^2-4=0)");
    assert!(a.trace.iter().any(|s| s.contains("Diskriminant")));
    let a = ok("explain(numeric(forward,x^2,x:2))");
    assert_eq!(a.components[0], ["4", "4"]);
    let d = ok("explain(diff(x^3+2*x,x))");
    assert!(d.trace.iter().any(|s| s.contains("Kuvvet kuralı")), "{d:?}");
    bad("explain(explain(x=0))");
}
#[test]
fn verify() {
    ok("proof(verify,x^2=9,x,3;-3)");
    bad("proof(verify,x^2=9,x,3)");
    bad("proof(verify,x^2=9,x,3;-3;0)");
    ok("proof(verify,x^2+1=0,x,empty)");
}
#[test]
fn lean() {
    let mut file = String::from("import Mathlib\n");
    for (i, s) in [
        "x^2-5*x+6=0",
        "2*x=1",
        "(x-1)^2=0",
        "x^3-x=0",
        "x^2=4",
        "2*x^2+x=0",
        "x/2+1=0",
        "x^3+3*x^2+3*x+1=0",
        "(x-1)^2*(x+2)^2=0",
        "-3*x^2+3=0",
        "x^2/3=3",
        "(x-1)*(x-2)*(x-3)*(x-4)=0",
    ]
    .iter()
    .enumerate()
    {
        let a = ok(&format!("proof(lean,{s},x)"));
        assert!(a.result.contains('↔') && !a.result.contains("sorry"));
        file.push_str(
            &a.result
                .strip_prefix("import Mathlib")
                .unwrap()
                .replace("rustmath_roots", &format!("roots_{i}")),
        );
    }
    if let Some(project) = std::env::var_os("RUSTMATH_TEST_LEAN_PROJECT") {
        use std::{
            io::Write,
            process::{Command, Stdio},
        };
        let mut child = Command::new("lake")
            .args(["env", "lean", "--stdin"])
            .current_dir(project)
            .stdin(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(file.as_bytes())
            .unwrap();
        assert!(child.wait().unwrap().success());
    }
    assert!(ok("proof(lean,x/2+1=0,x)").result.contains("(1/2 : ℝ) *"));
    bad("proof(lean,1/x=1,x)");
}
#[test]
fn alternatives() {
    let a = ok("proof(alternatives,x^2-6*x+8=0,x)");
    for w in ["Kareye", "Çarpanlara"] {
        assert!(a.trace.iter().any(|s| s.contains(w)))
    }
}
#[test]
fn witness() {
    let a = ok("proof(counterexample,x^2=x,x,positive)");
    assert_eq!(a.components[0], ["2", "4", "2"]);
    assert_eq!(
        ok("proof(counterexample,(x+1)^2=x^2+2*x+1,x)").result,
        "identity"
    );
}
#[test]
fn domain() {
    let b = ok("proof(domain,1/(x^2-2),x,positive)");
    assert_eq!(b.components.len(), 1);
    assert!(b.components[0][0].contains("RootOf"));
    let a = ok("proof(domain,(x^2-1)/((x-1)*(x+2)),x)");
    assert_eq!(a.components[0], ["-2", "pole"]);
    assert_eq!(a.components[1], ["1", "removable"]);
    assert_eq!(
        ok("proof(domain,1/(1/x),x)").components[0],
        ["0", "removable"]
    );
}
#[test]
fn assumptions() {
    assert_eq!(ok("proof(derive,x^2-4=0,x,positive;even)").result, "{2}");
    bad("proof(assume,sqrt(x^2),x,positive;negative)");
    assert_eq!(ok("proof(assume,sqrt(x^2),x,positive)").result, "x");
}
#[test]
fn certificate() {
    let s = "(x^2-4)/(x-2)=0";
    let a = ok(&format!("proof(certificate,{s},x)"));
    assert_eq!(a.evidence, Evidence::Certified);
    let proof = &a.components[1][0];
    assert!(verify_certificate(s, "x", "real", proof));
    assert!(!verify_certificate(s, "x", "positive", proof));
    let mut p: serde_json::Value = serde_json::from_str(proof).unwrap();
    p["solutions"] = serde_json::json!([]);
    assert!(!verify_certificate(s, "x", "real", &p.to_string()));
    p["candidates"] = serde_json::json!([]);
    assert!(!verify_certificate(s, "x", "real", &p.to_string()));
}
