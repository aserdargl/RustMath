use rustmath_core::{Assumption, Complex, Expr, limits::Cancel};
use rustmath_universal::*;
use serde_json::json;
use std::process::Command;

fn request(data: serde_json::Value) -> Answer {
    run(serde_json::from_value(data).unwrap())
}

#[test]
fn classification_and_dispatch_agree() {
    for (s, t) in [
        ("x^2=1", Task::Equation),
        ("x<3", Task::Inequality),
        ("x+y=4;x-y=0", Task::System),
        ("integrate(x,x,0,1)", Task::Definite),
        ("integrate(x,x)", Task::Integral),
        ("diff(sin(x),x)", Task::Derivative),
        ("limit(sin(x)/x,x,0)", Task::Limit),
        ("minimize(x^2,x,-2,2)", Task::Minimize),
        ("y'=y", Task::Ode),
        ("1/7", Task::Evaluate),
        ("x+x", Task::Simplify),
    ] {
        assert_eq!(classify(s), Ok(t), "{s}");
        let a = solve(s);
        assert_eq!(a.task, t);
        assert!(
            matches!(a.status, Status::Solved | Status::Partial),
            "{s}: {a:?}"
        );
        assert!(!a.trace.is_empty());
    }
}
#[test]
fn rational_repeated_and_tiny_roots() {
    let a = solve("(x-3)^4=0");
    assert_eq!(a.roots.len(), 1);
    assert_eq!(a.roots[0].exact.as_deref(), Some("3"));
    for s in ["1e-30", "1e-18", "1e30"] {
        let a = solve(&format!("x^2={s}"));
        assert_eq!(a.roots.len(), 2, "{a:?}");
        for r in a.roots {
            assert!((r.re.abs() / s.parse::<f64>().unwrap().sqrt() - 1.).abs() < 1e-10)
        }
    }
}
#[test]
fn quintic_and_complex() {
    let a = request(json!({"input":"solve(x^5-x-1=0)","domain":"complex"}));
    assert_eq!(a.roots.len(), 5, "{a:?}");
    assert!(a.roots.iter().all(|r| r.residual < 1e-10));
    assert_eq!(solve("x^2+1=0").status, Status::NoSolution);
    let b = request(json!({"input":"x^2+1=0","domain":"complex"}));
    assert_eq!(b.roots.len(), 2);
}
#[test]
fn no_solution_is_not_unknown() {
    assert_eq!(solve("3=2").status, Status::NoSolution);
    assert_eq!(solve("exp(x)=0").status, Status::Unknown);
    assert_eq!(solve("exp(x)=0").reason, Some(Reason::IncompleteSearch));
    assert_eq!(solve("0=0").status, Status::Solved);
    assert_eq!(
        request(json!({"input":"x^2=2","domain":"integer"})).status,
        Status::NoSolution
    );
    assert_eq!(
        request(json!({"input":"sin(x)=x","domain":"complex"})).status,
        Status::Unsupported
    );
}
#[test]
fn independent_checks_detect_tampering() {
    let z = Complex::from_real(1.);
    assert!(verification::coefficients(&[-1., 0., 1.], &[z, z]).is_err());
    assert!(
        verification::coefficients(&[-1e-30, 0., 1.], &[Complex::ZERO, Complex::ZERO]).is_err()
    );
    assert!(verification::coefficients(&[-1., 0., 1.], &[z]).is_err());
    assert!(verification::residual(&Expr::Var("x".into()), "x", z).is_err());
}
#[test]
fn assumption_scope_is_per_request() {
    let mut q = Request {
        input: "x^2=4".into(),
        ..Default::default()
    };
    q.assumptions.insert("x".into(), vec![Assumption::Positive]);
    let a = run(q.clone());
    assert_eq!(a.roots.len(), 1);
    assert_eq!(a.roots[0].re, 2.);
    q.assumptions
        .get_mut("x")
        .unwrap()
        .push(Assumption::Negative);
    assert_eq!(run(q).reason, Some(Reason::Contradiction));
    assert_eq!(solve("x^2=4").roots.len(), 2);
    let a = request(json!({"input":"a*x=5","bindings":{"a":2.0}}));
    assert_eq!(a.roots[0].exact.as_deref(), Some("5/2"));
    assert_eq!(solve("a*x=5").reason, Some(Reason::MissingParameter));
}
#[test]
fn domain_preserved() {
    let a = solve("simplify(x/x)");
    assert!(a.conditions.iter().any(|c| c.contains("≠")));
    let a = solve("diff(sqrt(x),x)");
    assert!(a.conditions.iter().any(|c| c.contains("≠")));
    for s in ["sqrt(-2)", "ln(-1)", "1/0", "1/(x-x)"] {
        assert_eq!(solve(s).reason, Some(Reason::Domain), "{s}")
    }
    let roots = solve("(x^2-1)/(x-1)=0");
    assert_eq!(roots.status, Status::Solved);
    assert_eq!(roots.roots.len(), 1);
    assert_eq!(roots.roots[0].re, -1.);
}
#[test]
fn bad_requests_and_cancellation() {
    for s in [
        "",
        "solve(",
        "diff(x,)",
        "limit(x,x,nan)",
        "x=1=2",
        "minimize(x,x,2,1)",
    ] {
        assert_eq!(solve(s).status, Status::Invalid, "{s}")
    }
    let token = Cancel::new();
    token.cancel();
    let q = Request {
        input: "1+1".into(),
        ..Default::default()
    };
    let a = run_with_limits(q, None, &token);
    assert_eq!(a.reason, Some(Reason::ResourceLimit));
    assert!(a.result.is_empty());
    assert_eq!(
        solve("((x^24)^24)^24=0").reason,
        Some(Reason::ResourceLimit)
    );
}
#[test]
fn exact_system_and_sign_reversal() {
    let a = solve("x+y=5;2*x-y=1");
    assert_eq!(a.assignments["x"], "2");
    assert_eq!(a.assignments["y"], "3");
    assert_eq!(solve("-2*x+3>1").result, "x < 1");
}
#[test]
fn reference_gate() {
    let output = Command::new(env!("CARGO_BIN_EXE_lab")).output().unwrap();
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(output.status.success(), "{}", report["counts"]);
    assert_eq!(report["counts"]["matched"], 1000);
    assert_eq!(report["counts"]["wrong"], 0);
}

#[test]
fn cancelled_factors_do_not_restore_poles() {
    assert_eq!(solve("1/(x-1)=0").status, Status::NoSolution);
    assert_eq!(solve("(x-1)^3/(x-1)=0").status, Status::NoSolution);
    let a = solve("x/x=1");
    assert_eq!(a.status, Status::Solved);
    assert!(a.conditions.contains(&"x ≠ 0".to_owned()));
    let b = solve("1/(x-1)=2/(x+1)");
    assert_eq!(b.roots[0].exact.as_deref(), Some("3"));
}
#[test]
fn unseen_integer_coefficients() {
    // Metamorphic check: scaling and translating the same equation preserves the pair.
    for i in 1..=24_i32 {
        let left = 3 * i - 41;
        let right = 2 * i + 19;
        let scale = i * i + 1;
        let a = solve(&format!(
            "{}*x^2+({})*x+({})=0",
            scale,
            -scale * (left + right),
            scale * left * right
        ));
        assert_eq!(a.status, Status::Solved, "{a:?}");
        let mut actual = a.roots.iter().map(|r| r.re).collect::<Vec<_>>();
        actual.sort_by(f64::total_cmp);
        assert_eq!(actual, vec![f64::from(left), f64::from(right)]);
    }
}
