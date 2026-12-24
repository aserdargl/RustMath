use serde_json::{Value, json};
use std::process::Command;

fn answer(mode: &str, input: &str, code: i32) -> Value {
    let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(["--to", mode, input])
        .output()
        .unwrap();
    assert_eq!(
        output.status.code(),
        Some(code),
        "{input}: {}",
        String::from_utf8_lossy(&output.stdout)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
fn same_answers_for_commands_and_explicit_requests() {
    for (short, request) in [
        (
            "random(X~Normal(2,3);E(X^2))",
            json!({"task":"random","input":"X~Normal(2,3);E(X^2)"}),
        ),
        (
            "nabla(∇²(1/r);spherical)",
            json!({"task":"nabla","input":"∇²(1/r);spherical"}),
        ),
        ("factor(x^2-1)", json!({"task":"factor","input":"x^2-1"})),
        (
            "expand((x+y)^2)",
            json!({"task":"expand","input":"(x+y)^2"}),
        ),
        (
            "apart(1/(x^2-1),x)",
            json!({"task":"apart","input":"1/(x^2-1)","variable":"x"}),
        ),
        (
            r"sets([0,2)\cup(1,3])",
            json!({"task":"sets","input":r"[0,2)\cup(1,3]"}),
        ),
        (
            "units(2 [m] -> [cm])",
            json!({"task":"units","input":"2 [m] -> [cm]"}),
        ),
        (
            "divergence(x;y,x,y)",
            json!({"task":"divergence","input":"x;y","variables":["x","y"]}),
        ),
        (
            "curl(-y;x;0,x,y,z)",
            json!({"task":"curl","input":"-y;x;0","variables":["x","y","z"]}),
        ),
        (
            "laplacian(x^2+y^2,x,y)",
            json!({"task":"laplacian","input":"x^2+y^2","variables":["x","y"]}),
        ),
        (
            "normal_cdf(0,0,1)",
            json!({"task":"probability","input":"normal_cdf(0,0,1)"}),
        ),
        (
            "mean([1,2,3])",
            json!({"task":"statistics","input":"mean([1,2,3])"}),
        ),
    ] {
        let expected = answer("universal", short, 0);
        let json = request.to_string();
        assert_eq!(expected, answer("universal-json", &json, 0), "{short}");
        assert_eq!(
            expected,
            serde_json::from_str::<Value>(&rustmath_universal::solve_json(&json)).unwrap()
        );
    }
    assert_eq!(
        answer("universal", "units(1 [m] -> [s])", 2),
        answer(
            "universal-json",
            r#"{"task":"units","input":"1 [m] -> [s]"}"#,
            2
        )
    );
}
