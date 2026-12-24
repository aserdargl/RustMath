use rustmath_core as rm;
use rustmath_universal::{Answer, Evidence, Status, solve, solve_json};
use std::collections::HashMap;
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert!(
        matches!(a.status, Status::Solved | Status::Partial),
        "{s}: {a:?}"
    );
    assert!(!a.math().is_empty(), "{s}");
    a
}
fn at(s: &str, v: &str, x: f64) -> f64 {
    let a = ok(s);
    rm::eval(
        a.expression.as_ref().unwrap(),
        &HashMap::from([(v.to_string(), x)]),
    )
    .unwrap()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8 * (1. + y.abs()), "{x} vs {y}");
}
#[test]
fn matrix_program() {
    let m = r"\begin{pmatrix}1&2\\3&4\end{pmatrix}";
    assert_eq!(ok(&format!("matrix(\\det{m})")).value, Some(-2.));
    assert_eq!(
        ok(&format!("matrix({m}^2)")).components,
        [["7", "10"], ["15", "22"]]
    );
}
#[test]
fn partial_derivatives() {
    assert_eq!(ok("gradient(2*x+3*y,y,x)").components, [["3"], ["2"]]);
    assert_eq!(
        ok("jacobian(x+y;2*x+3*y,x,y)").components,
        [["1", "1"], ["2", "3"]]
    );
    assert_eq!(
        ok("hessian(x^2+3*x*y-y^2,x,y)").components,
        [["2", "3"], ["3", "-2"]]
    );
    for i in 1..=20 {
        let h = ok(&format!("hessian({i}*x^2+{i}*x*y+y^2,x,y)"));
        assert_eq!(h.components[0][0], (2 * i).to_string());
        assert_eq!(h.components[0][1], i.to_string());
        assert_eq!(h.components[1][0], i.to_string());
        assert_eq!(h.components[1][1], "2");
    }
}
#[test]
fn multiple_paths() {
    let a = ok("mlimit(x*y+y^2,x,3,y,2)");
    assert_eq!(a.value, Some(10.));
    assert_eq!(a.evidence, Evidence::Exact);
    assert_ne!(
        solve("mlimit(x*y/(x^2+y^2),x,0,y,0)").status,
        Status::Solved
    );
}
#[test]
fn expansions() {
    close(at("taylor(exp(x),x,0,3)", "x", 1.), 8. / 3.);
    close(at("taylor(x^2,x,1,1)", "x", 2.), 3.);
    close(at("laurent(1/x,x,0,3)", "x", 0.25), 4.);
}
#[test]
fn transform_pairs() {
    close(at("laplace(t,t,s)", "s", 2.), 0.25);
    close(at("ilaplace(1/s,s,t)", "t", 2.), 1.);
    close(
        at("fourier(exp(-x^2),x,w)", "w", 0.),
        std::f64::consts::PI.sqrt(),
    );
    close(
        at("ifourier(exp(-w^2),w,x)", "x", 0.),
        0.5 / std::f64::consts::PI.sqrt(),
    );
    close(at("ztrans(1,n,z)", "z", 2.), 2.);
    close(at("iztrans(z/(z-1),z,n)", "n", 2.), 1.);
    assert!(!ok("mellin(exp(-x),x,s)").conditions.is_empty());
    close(at("hankel(exp(-x^2),x,k,0)", "k", 0.), 0.5);
}
#[test]
fn wire_and_errors() {
    let a: serde_json::Value = serde_json::from_str(&solve_json(
        r#"{"task":"gradient","input":"x+2*y","variables":["y","x"]}"#,
    ))
    .unwrap();
    assert_eq!(a["components"][0][0], "2");
    for s in [
        "gradient(x,x,x)",
        "jacobian(x;y)",
        "mlimit(x,x,0,y)",
        "taylor(x,x,0,999)",
        "laplace(t,t,t)",
        "fourier(t+w,t,w)",
        "matrix()",
    ] {
        assert_eq!(solve(s).status, Status::Invalid, "{s}");
    }
}
#[test]
fn distinct_sturm_roots() {
    for s in ["x^2=2", "(x^2-2)^2=0", "solve(x^2=1,x,-1,1)"] {
        let a = ok(s);
        assert_eq!(a.root_intervals.len(), 2, "{a:?}");
        assert_eq!(a.roots.len(), 2);
    }
    for s in ["x^4+1=0", "solve(x^2=2,x,2,4)", "x^2<0"] {
        assert_eq!(solve(s).status, Status::NoSolution, "{s}");
    }
    let a = ok("x^2-1>=0");
    assert_eq!(a.evidence, Evidence::Exact);
    assert!(a.result.contains(r"\{-1\}") && a.result.contains(r"\{1\}"));
}
#[test]
fn systems_and_analysis() {
    assert_eq!(ok("x+y+z=3;x-y=1").evidence, Evidence::Exact);
    assert_eq!(solve("x+y=3;x+y=4").status, Status::NoSolution);
    for (s, res) in [
        ("integrate(x^2,x,0,1)", "1/3"),
        ("integrate(x^2,x,1,0)", "-1/3"),
        ("limit((x^2-1)/(x-1),x,1)", "2"),
        ("limit((3*x+1)/(2*x),x,inf)", "3/2"),
    ] {
        let a = ok(s);
        assert_eq!(a.result, res, "{a:?}");
        assert_eq!(a.evidence, Evidence::Exact);
    }
}
#[test]
fn ode_tampering() {
    assert_eq!(ok("ode(y'=2*x,y(0)=1)").evidence, Evidence::Exact);
    let eq = rm::mathlist_to_expr(&rm::parse_auto("y'=2*x")).unwrap();
    let mut sol = rm::dsolve(&eq, "y", "x", &[(0., 0, 1.)]).unwrap();
    assert_eq!(
        rm::ode::check_polynomial_solution(&eq, "y", "x", &sol, &[(0., 0, 2.)]),
        Some(false)
    );
    sol.solution = rm::mathlist_to_expr(&rm::parse_auto("y=x^3+1")).unwrap();
    assert_eq!(
        rm::ode::check_polynomial_solution(&eq, "y", "x", &sol, &[(0., 0, 1.)]),
        Some(false)
    );
}
#[test]
fn exact_stationary_points() {
    let a = ok("global_minimize((x^2-1)^2,x,-3,3)");
    assert_eq!(a.value, Some(0.));
    assert_eq!(a.evidence, Evidence::Exact);
    assert_eq!(ok("maximize(x^3-3*x,x,-1,1)").value, Some(2.));
    assert_eq!(
        ok("global_minimize(x^4-4*x^2,x,-3,3)").status,
        Status::Partial
    );
}
