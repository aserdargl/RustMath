use rustmath_universal::{Domain, Evidence, Request, Status, run, solve};
fn complex(input: &str) -> rustmath_universal::Answer {
    run(Request {
        input: input.into(),
        domain: Domain::Complex,
        ..Default::default()
    })
}
#[test]
fn clustered_repeated_and_excluded() {
    let a = solve("(x-1)*(x-1.00000001)=0");
    assert_eq!(a.status, Status::Solved, "{a:?}");
    assert_eq!(a.root_intervals.len(), 2);
    assert_eq!(
        a.roots.iter().map(|r| r.re).collect::<Vec<_>>(),
        [1., 1.00000001]
    );
    let bounded = solve("solve((x-1)*(x-1.00000001)=0,x,1.000000001,2)");
    assert_eq!(bounded.roots.len(), 1);
    assert_eq!(bounded.roots[0].re, 1.00000001);
    let pair = complex("(x-1)^2+1e-20=0");
    assert_eq!(pair.roots.len(), 2);
    assert!(
        pair.roots
            .iter()
            .all(|z| (z.im.abs() - 1e-10).abs() < 1e-23)
    );
    let a = solve("(x-1)^4=0");
    assert_eq!(a.roots.len(), 1);
    assert!(a.trace.iter().any(|t| t.contains("katlılık 4")));
    assert_eq!(solve("(x^2-1)/(x-1)=2").status, Status::NoSolution);
    let a = solve("sqrt(x+6)=x");
    assert_eq!(a.roots.len(), 1);
    assert_eq!(a.evidence, Evidence::Exact);
    assert!(a.trace.iter().any(|s| s.contains("elendi")));
    assert!((a.roots[0].re - 3.).abs() < 1e-11);
}
#[test]
fn stationary_partition() {
    let a = solve("sin(x)=0.001*x");
    assert_eq!(a.status, Status::Partial);
    assert_eq!(a.roots.len(), 635);
    assert!(
        a.roots
            .iter()
            .all(|r| (r.re.sin() - 0.001 * r.re).abs() < 1e-12)
    );
    assert!(a.roots.windows(2).all(|p| p[0].re < p[1].re));
    assert_eq!(solve("solve(sin(x)=0.001*x,x,0,4)").roots.len(), 2);
    let b = solve("cos(x)=0.1*x");
    assert_eq!(b.roots.len(), 7);
}
#[test]
fn inverse_branches() {
    let a = solve("x*exp(x)=-0.1");
    assert_eq!(a.status, Status::Solved);
    assert_eq!(a.roots.len(), 2);
    assert!(a.roots[0].re < -1. && a.roots[1].re > -1.);
    assert!(a.trace.iter().any(|s| s.contains("Wₖ")));
    for (s, x) in [
        ("ln(2*x+3)=2", (2f64.exp() - 3.) / 2.),
        ("exp(3*x-2)=5", (5f64.ln() + 2.) / 3.),
        ("sqrt(2*x+1)=3", 4.),
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{a:?}");
        assert!((a.roots[0].re - x).abs() < 1e-12);
    }
    assert!(complex("exp(2*x+1)=-2").result.contains("(2k+1)"));
    assert!(complex("exp(x)=1").result.contains("2k"));
}
#[test]
fn complex_lambert_and_fresh_names() {
    assert!(complex("x*exp(2*x+1)=3").result.contains(r"W_{k}"));
    assert_eq!(complex("x*exp(x)=0").roots[0].re, 0.);
    assert!(complex("solve(k*t^4+1=0,t)").result.contains(r"\tau_{0}"));
}
#[test]
fn parameter_cases() {
    assert!(solve("solve(a*x^4+b=0,x)").result.contains("t<0"));
    assert!(solve("solve(a*x^3+b=0,x)").result.contains(r"\sqrt[3]"));
    let a = complex("solve(a*x^4+b=0,x)");
    assert!(a.result.contains(r"\arg") && a.result.contains(r"\mathbb{C}"));
    assert!(solve("solve(a*x^2+b*x+c=0,x)").result.contains(r"\Delta<0"));
    let a = complex("solve(a*x^2+b*x+c=0,x)");
    assert!(a.result.contains(r"\Delta") && !a.result.contains(r"\Delta<0"));
}
#[test]
fn multistart_checked_rows() {
    for (s, n) in [("x^2=1;exp(x)=y", 2), ("x^2=4;exp(y)=1;x+y=2", 1)] {
        let a = solve(s);
        assert_eq!(a.status, Status::Partial, "{a:?}");
        assert_eq!(a.evidence, Evidence::Numeric);
        assert_eq!(a.components.len(), n);
    }
    let a = solve("x+y+z=1;2*x+2*y+2*z=2");
    assert_eq!(a.evidence, Evidence::Exact);
    assert_eq!(solve("x+y=2;x-y=0;2*x=3").status, Status::NoSolution);
}
#[test]
fn nested_mesh_convergence() {
    for (s, row, reference, tol) in [
        ("bvp(0,2,0,1,0,0,16)", 16, 0.25, 1e-12),
        (
            "heat(sin(pi*x),1,1,0.1,16,64)",
            16,
            (-0.1 * std::f64::consts::PI.powi(2)).exp(),
            0.002,
        ),
        ("dae(-z,z-y,0,1,1,1,64)", 128, (-1f64).exp(), 0.002),
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Partial, "{a:?}");
        assert!((a.components[row][1].parse::<f64>().unwrap() - reference).abs() < tol);
        assert!(a.estimated_error.unwrap() < 0.003);
    }
}
#[test]
fn mesh_rejects_bad_inputs() {
    for s in [
        "dae(-z,z-y,0,1,1,2,4)",
        "dae(y,y,0,1,0,0,2)",
        "bvp(0,x,1,0,0,0,16)",
        "heat(1,1,1,1,2,2)",
        "heat(x,-1,1,1,3,2)",
        "bvp(0,z,0,1,0,0,8)",
        "bvp(0,x,0,1,0,0,99999)",
    ] {
        assert_eq!(solve(s).status, Status::Invalid, "{s}");
    }
}
