use rustmath_universal::{Answer, Evidence, Status, solve};
fn val(r: &[String], i: usize) -> f64 {
    r[i].parse().unwrap()
}
fn grid(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Partial, "{s} {a:?}");
    assert!(a.estimated_error.unwrap().is_finite());
    a
}
#[test]
fn complete_polynomial_systems() {
    for (s, n) in [
        ("x^2+y^2=1;x-y=0", 2),
        ("x^2+y^2=5;x*y=2", 4),
        ("x^2=1;y^2=4", 4),
        ("x^2=1;y^2=1;z^2=1", 8),
        ("(x-1)^2=0;y^2=4", 2),
        ("x^2=2;y=x;z=y+1", 2),
        ("x^2=1;y^2=1;x+y=0", 2),
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{s} {a:?}");
        assert_eq!(a.evidence, Evidence::Certified);
        assert_eq!(a.components.len(), n, "{s}");
    }
    assert_eq!(solve("x^2+y^2=-1;x-y=1").status, Status::NoSolution);
    assert_ne!(solve("x^2+y^2=1;2*x^2+2*y^2=2").status, Status::Solved);
}
#[test]
fn inferred_domain() {
    let a = solve("x^2+y^2=1;exp(x)=y");
    assert_eq!(a.status, Status::Solved, "{a:?}");
    assert_eq!(a.solution_boxes.len(), 2);
    assert_eq!(solve("x^2+y^2=1;exp(x)=y+10").status, Status::NoSolution);
    assert_ne!(solve("x^2-y^2=1;exp(x)=y").status, Status::Solved);
}
#[test]
fn bounded_analytic_roots() {
    for (s, n) in [
        ("allroots(sin(x)=y;y=0,x=-7:7,y=-1:1)", 5),
        ("allroots(exp(x)=y;y=2,x=-2:2,y=-3:3)", 1),
        ("allroots(ln(x)=0,x=0.1:5)", 1),
        ("allroots(sqrt(x)=2,x=1:9)", 1),
        ("allroots(x^2+y^2=1;x-y=0,x=-2:2,y=-2:2)", 2),
        ("allroots(x^2=0,x=0:1)", 1),
        ("allroots(x^2=1;y^2=4,y=0:2,x=-1:1)", 2),
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{s} {a:?}");
        assert_eq!(a.components.len(), n);
        assert_eq!(a.solution_boxes.len(), n);
        for (row, b) in a.components.iter().zip(&a.solution_boxes) {
            for (i, &[l, h]) in b.iter().enumerate() {
                assert!((l..=h).contains(&val(row, i)));
                assert!(h - l < 1e-8);
            }
        }
    }
}
#[test]
fn no_false_completeness() {
    assert_eq!(
        solve("allroots(exp(x)=0,x=-1:1)").status,
        Status::NoSolution
    );
    for s in [
        "allroots(sin(x)^2=0,x=-1:1)",
        "allroots(1/x=0,x=-1:1)",
        "allroots(x*y=0;2*x*y=0,x=-1:1,y=-1:1)",
    ] {
        assert!(
            matches!(solve(s).status, Status::Partial | Status::Unknown),
            "{s}"
        );
    }
    for s in [
        "allroots(x^2=1,y=-2:2)",
        "allroots(x=y;y=x,x=-1:1,x=-1:1)",
        "allroots(x=1,x=2:1)",
    ] {
        assert_eq!(solve(s).status, Status::Invalid);
    }
}
#[test]
fn coupled_dae() {
    let a = grid("dae_system(-z;-w,z-y;w-v,0,1,y=1;v=2,z=0;w=0,32)");
    assert_eq!(a.variables, ["t", "y", "v", "z", "w"]);
    for row in &a.components {
        let expected = (-val(row, 0)).exp();
        assert!((val(row, 1) - expected).abs() < 3e-4);
        assert!((val(row, 2) - 2. * expected).abs() < 6e-4);
        assert!((val(row, 1) - val(row, 3)).abs() < 1e-9);
        assert!((val(row, 2) - val(row, 4)).abs() < 1e-9);
    }
    let b = grid("dae_implicit(2*p+z;z-y,0,1,y=1,p=0,z=0,32)");
    let last = b.components.last().unwrap();
    assert!((val(last, 1) - (-0.5f64).exp()).abs() < 1e-4);
    assert!((2. * val(last, 2) + val(last, 3)).abs() < 1e-10);
    assert!(b.estimated_error.unwrap() < 0.0003);
}
#[test]
fn nonlinear_constraint() {
    let a = grid("dae_system(-z,z-y^2,0,1,y=1,z=3,64)");
    for row in &a.components {
        assert!((val(row, 1) - 1. / (1. + val(row, 0))).abs() < 0.0002);
        assert!((val(row, 2) - val(row, 1).powi(2)).abs() < 1e-9);
    }
}
#[test]
fn dirichlet_fields() {
    let a = grid("poisson(-4,x^2+y^2,1,2,8)");
    assert_eq!(a.components.len(), 289);
    for r in a.components {
        assert!((val(&r, 2) - val(&r, 0).powi(2) - val(&r, 1).powi(2)).abs() < 1e-8);
    }
    let a = grid("poisson(2*pi^2*sin(pi*x)*sin(pi*y),0,1,1,16)");
    assert!((val(&a.components[16 * 33 + 16], 2) - 1.).abs() < 0.001);
    let a = grid("heat(x,1,t,1+t,1,1,0.25,8,16)");
    for r in a.components {
        assert!((val(&r, 1) - val(&r, 0) - 0.25).abs() < 1e-10);
    }
}
#[test]
fn forced_wave() {
    let a = grid("wave(sin(pi*x),0,0,0,0,1,1,0.25,16,16)");
    assert!((val(&a.components[16], 1) - std::f64::consts::FRAC_1_SQRT_2).abs() < 0.0003);
    let b = grid("wave(x,1,2,t+t^2,1+t+t^2,1,1,0.5,12,24)");
    for r in b.components {
        assert!((val(&r, 1) - val(&r, 0) - 0.75).abs() < 1e-10);
    }
}
#[test]
fn reject_invalid_problems() {
    for s in [
        "dae_system(-z,y,0,1,y=1,z=1,8)",
        "dae_system(-z,z-y,0,1,y=1,y=1,8)",
        "dae_implicit(p+z;y,0,1,y=1,p=0,z=0,8)",
        "wave(x,0,0,0,1,2,1,1,16,2)",
        "heat(x,0,0,0,1,1,1,8,8)",
        "poisson(1,0,1,1,100)",
    ] {
        assert_eq!(solve(s).status, Status::Invalid, "{s}");
    }
}
