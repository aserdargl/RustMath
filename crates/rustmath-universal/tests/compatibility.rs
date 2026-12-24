use rustmath_universal::{SCHEMA_VERSION, solve_json};
use serde_json::{Value, json};
fn ask(v: Value) -> Value {
    serde_json::from_str(&solve_json(&v.to_string())).unwrap()
}
#[test]
fn legacy_and_versioned_requests() {
    for mut q in [
        json!({"input":"x^2=4"}),
        json!({"input":"1/3+1/6"}),
        json!({"task":"curl","variables":["x","y","z"],"input":"-y;x;0"}),
    ] {
        let old = ask(q.clone());
        assert_eq!(old["status"], "Solved");
        assert!(old.get("schema_version").is_none());
        q["schema_version"] = json!(SCHEMA_VERSION);
        let mut current = ask(q);
        assert_eq!(
            current
                .as_object_mut()
                .unwrap()
                .remove("schema_version")
                .unwrap(),
            SCHEMA_VERSION
        );
        assert_eq!(current, old);
    }
    let a = ask(json!({"schema_version":99,"input":"x^2=4"}));
    assert_eq!(a["status"], "Unsupported");
    assert_eq!(a["schema_version"], SCHEMA_VERSION);
    assert_eq!(a["result"], "");
}
#[test]
fn human_readable_evidence_and_conditions() {
    let a = rustmath_universal::solve("apart((x^2-1)/(x-1),x)");
    let text = a.explanation();
    assert!(text.contains("Sembolik") && text.contains("x - 1 ≠ 0"));
}
