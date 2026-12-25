use rustmath_universal::{Evidence, Reason, Status, solve, solve_json};
fn value(s: &str, expected: f64) {
    let a = solve(s);
    assert!(
        matches!(a.status, Status::Solved | Status::Partial)
            && a.value.is_some_and(|x| (x - expected).abs() < 1e-7),
        "{s}: {a:?}"
    );
}
#[test]
fn parameter_degree_drop() {
    let a = solve("solve(a*x+b=0,x)");
    assert_eq!(a.evidence, Evidence::Symbolic, "{a:?}");
    for part in ["a=0", "b=0", r"\emptyset", r"\mathbb{R}", r"\frac"] {
        assert!(a.result.contains(part), "{a:?}");
    }
    let a = solve("solve(a*x^2+b*x+c=0,x)");
    assert!(
        a.result.contains(r"\Delta") && a.result.contains("b=0"),
        "{a:?}"
    );
    let cubic = solve("solve(a*x^3=1,x)");
    assert_eq!(cubic.status, Status::Solved);
    assert!(cubic.result.contains("a=0") && cubic.result.contains(r"\sqrt[3]"));
    assert_eq!(solve("solve(a*x^3+x=1,x)").status, Status::Unsupported);
    assert_eq!(solve("a*x=1").reason, Some(Reason::MissingParameter));
}
#[test]
fn bounded_roots() {
    for (s, r) in [
        ("solve(x^2=9,x,3,5)", 3.),
        ("solve(x^2=9,x,-4,-3)", -3.),
        ("solve((x-1)/(x-2)=0,x,0,3)", 1.),
    ] {
        let a = solve(s);
        assert_eq!(a.roots.len(), 1, "{a:?}");
        assert_eq!(a.roots[0].re, r);
    }
    assert_eq!(solve("solve(x^2=9,x,-1,1)").status, Status::NoSolution);
    assert_eq!(solve("solve(x^2=9,x,4,1)").status, Status::Invalid);
    let a = solve("solve(sin(x)=0,x,314,315)");
    assert_eq!(a.status, Status::Partial, "{a:?}");
    assert_eq!(a.roots.len(), 1, "{a:?}");
    assert!((a.roots[0].re - 100. * std::f64::consts::PI).abs() < 1e-9);
}
#[test]
fn intersections() {
    assert_eq!(solve("x<0;x>=0").status, Status::NoSolution);
    assert_eq!(solve("-2*x<=-2;x<=1").result, "x = 1");
    assert_eq!(solve("x>=0;x>0;2*x<=3").result, "0 < x <= 3/2");
    assert!(!solve("solve(x^2-a=0,x)").result.contains("1=0"));
    let a = solve("x^2<4;x>0");
    assert_eq!(a.result, "0 < x < 2", "{a:?}");
    assert_eq!(solve("x<0;x>=0").result, r"\emptyset");
    let a = solve("x^2+y^2<=0;x>=0");
    assert!(
        a.result.contains("x = 0") && a.result.contains("y = 0"),
        "{a:?}"
    );
}
#[test]
fn rectangular_rank() {
    let a = solve("x+y=3;x-y=1;2*x=4");
    assert_eq!(a.assignments["x"], "2");
    assert_eq!(a.assignments["y"], "1");
    assert_eq!(solve("x+y=1;2*x+2*y=3").status, Status::NoSolution);
    let a = solve("x+y=1;2*x+2*y=2");
    assert_eq!(a.evidence, Evidence::Exact);
    assert!(a.assignments["x"].contains('y') && a.result.contains("y ∈ ℝ"));
}
#[test]
fn directional_limits() {
    value("limit(abs(x)/x,x,0+)", 1.);
    value("limit(abs(x)/x,x,0-)", -1.);
    value("limit(1/x,x,inf)", 0.);
    value("limit((2*x+1)/x,x,-inf)", 2.);
    assert_eq!(solve("limit(x,x,inf+)").status, Status::Invalid);
}
#[test]
fn tails() {
    value("integrate(exp(-x),x,0,inf)", 1.);
    value("integrate(1/(1+x^2),x,-inf,inf)", std::f64::consts::PI);
    value("integrate(exp(x),x,-inf,0)", 1.);
    assert!(solve("integrate(1,x,0,inf)").value.is_none());
}
#[test]
fn ode_checks() {
    let a = solve("ode(y'=y,y(0)=2)");
    assert_eq!(a.evidence, Evidence::Sampled, "{a:?}");
    assert_eq!(a.status, Status::Solved);
    assert_eq!(
        solve("ode(y'=y,y(0)=2,y(0)=3)").reason,
        Some(Reason::Contradiction)
    );
    let input = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto("y'=y")).unwrap();
    let sol = rustmath_core::dsolve(&input, "y", "x", &[(0., 0, 2.)]).unwrap();
    assert!(!rustmath_core::ode::check_solution_samples(
        &input,
        "y",
        "x",
        &sol,
        &[(0., 0, 3.)]
    ));
}
#[test]
fn extrema() {
    for (s, y) in [
        ("global_minimize(2*x^2-3*x,x,-2,2)", -1.125),
        ("maximize(3-x^2,x,-4,4)", 3.),
        ("maximize(x,x,1,9)", 9.),
    ] {
        value(s, y);
        assert_eq!(solve(s).evidence, Evidence::Exact);
    }
    value("global_minimize(sin(x),x,0,10)", -1.);
    assert_eq!(solve("maximize(cos(x),x,-3,3)").status, Status::Partial);
}
#[test]
fn wire_options() {
    for (input, expected) in [
        (
            r#"{"input":"abs(x)/x","task":"limit","direction":"left","point":0}"#,
            "Solved",
        ),
        (
            r#"{"input":"y'=y","initial_conditions":["y(0)=3"]}"#,
            "Solved",
        ),
        (r#"{"input":"x=2","bounds":[3,4]}"#, "NoSolution"),
    ] {
        let a: serde_json::Value = serde_json::from_str(&solve_json(input)).unwrap();
        assert_eq!(a["status"], expected, "{a}");
    }
}

#[test]
fn shifted_periods_and_known_extrema() {
    for k in 1..=20 {
        let start = 1000 + k;
        let end = start + 10;
        let answer = solve(&format!("solve(sin(x)=0,x,{start},{end})"));
        let expected: Vec<_> = (310..340)
            .map(|i| f64::from(i) * std::f64::consts::PI)
            .filter(|&x| x >= f64::from(start) && x <= f64::from(end))
            .collect();
        assert_eq!(answer.roots.len(), expected.len(), "{answer:?}");
        for (r, x) in answer.roots.iter().zip(expected) {
            assert!((r.re - x).abs() < 1e-8);
        }
        value(
            &format!("global_minimize({k}*x^2+3*x+1,x,-5,5)"),
            1. - 9. / (4. * f64::from(k)),
        );
        value(
            &format!("integrate(exp(-{k}*x),x,0,inf)"),
            1. / f64::from(k),
        );
    }
}
