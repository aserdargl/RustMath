use rustmath_universal::{Answer, Evidence, Request, Status, Task, run, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
#[test]
fn exact_branches() {
    let a = ok("solve(abs(2*x+3)=x+4,x)");
    assert_eq!(a.evidence, Evidence::Exact);
    assert_eq!(a.roots[0].exact.as_deref(), Some("-7/3"));
    assert_eq!(a.roots.len(), 2);
    for (s, x) in [
        ("ln(x)=ln(2*x-3)", 3.),
        ("sqrt(x+2)=sqrt(2*x-1)", 3.),
        ("exp(2*x)=exp(3-x)", 1.),
    ] {
        let a = ok(s);
        assert_eq!(a.roots[0].re, x);
        assert_eq!(a.evidence, Evidence::Exact)
    }
    for s in ["ln(x)=ln(2*x+3)", "sqrt(x+1)=-2", "abs(x)=-1"] {
        assert_eq!(solve(s).status, Status::NoSolution, "{s}")
    }
}
#[test]
fn systems() {
    let a = ok("abs(x-2)=3;y=x+1");
    assert_eq!(a.components, [["-1", "0"], ["5", "6"]]);
    assert_eq!(a.evidence, Evidence::Exact);
    assert_eq!(ok("x+y=5;abs(x-y)=1").components, [["2", "3"], ["3", "2"]]);
    assert_eq!(ok("sqrt(x+1)=2;y=2*x").assignments["y"], "6");
}
#[test]
fn ode_route() {
    for s in ["y'=y*(1-y)", "y'=2*y*(3-y)"] {
        let a = solve(s);
        assert_eq!(a.task, Task::Ode);
        assert!(
            matches!(a.status, Status::Solved | Status::Partial),
            "{a:?}"
        );
        assert_eq!(a.result, solve(&format!("ode({s})")).result)
    }
}

#[test]
fn logarithmic_moments() {
    for s in [
        "x*ln(x)^2/(1+x^2)",
        "ln(x)^2/(1+2*x)",
        "x^2*ln(x)/(1+3*x^3)",
    ] {
        let a = ok(&format!("integrate({s},x)"));
        assert!(a.result.contains("Li"), "{a:?}");
        assert!(a.conditions.iter().any(|c| c.contains("x > 0")));
    }
}

#[test]
fn question_precision() {
    let a = ok("What is 9007199254740993 minus 9007199254740992?");
    assert_eq!(a.result, "1");
    assert_eq!(a.evidence, Evidence::Exact);
    let a = run(Request {
        input: "What is 1 divided by 7?".into(),
        digits: 40,
        ..Default::default()
    });
    assert_eq!(a.result, "1/7");
}
#[test]
fn durations() {
    for s in [
        "A car travels at 60 km/h for 2 hours and 30 minutes. How far?",
        "Bir araç saatte 60 km hızla 2 saat 30 dakika gidiyor. Kaç km yol alır?",
    ] {
        let a = ok(s);
        assert_eq!(a.value, Some(150.));
        assert_eq!(a.unit.as_deref(), Some("km"))
    }
    assert_eq!(
        solve("A car travels at 60 km/h for 2 hours and 3 hours. How far?").status,
        Status::Invalid
    )
}
#[test]
fn editor() {
    let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto("abs(x-2)=3")).unwrap();
    let a = rustmath_universal::solve_equation(&e, "x", &[rustmath_core::Assumption::Positive]);
    assert_eq!(a.roots.len(), 1);
    assert_eq!(a.roots[0].re, 5.);
    assert!(a.explanation().contains("elendi"));
    assert!(!a.math().nodes.is_empty());
    assert_eq!(a.assurance.complete, Some(true));
}
#[test]
fn parallel() {
    use rustmath_universal::runtime::{Budget, Error, Program};
    let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto("x^2+3*x+1")).unwrap();
    let xs = (0..8192).rev().map(|i| i as f64).collect::<Vec<_>>();
    let c = rustmath_core::limits::Cancel::new();
    let p = Program::compile(
        &e,
        "x",
        8192,
        Budget {
            max_bytes: 160000,
            ..Default::default()
        },
    )
    .unwrap();
    let y = p.evaluate_parallel(&xs, 4, &c).unwrap();
    assert_eq!(y, p.evaluate(&xs, &c).unwrap());
    assert_eq!(y[8191], 1.);
    let cheap = Program::compile(
        &e,
        "x",
        8192,
        Budget {
            max_ops: 8200,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(cheap.evaluate_parallel(&xs, 4, &c), Err(Error::Budget));
    assert!(cheap.evaluate_parallel(&vec![2.; 8192], 4, &c).is_ok());
}

#[test]
fn identity_domains() {
    for (s, result) in [
        ("abs(x)=x", "x >= 0"),
        ("abs(x-2)=2-x", "x <= 2"),
        ("ln(2*x-1)=ln(2*x-1)", "x > 1/2"),
        ("sqrt(3-x)=sqrt(3-x)", "x <= 3"),
        ("abs(x)=abs(-x)", "x ∈ ℝ"),
    ] {
        let a = ok(s);
        assert_eq!(a.result, result, "{s}");
        assert!(a.roots.is_empty());
        assert_eq!(a.assurance.complete, Some(true))
    }
}
