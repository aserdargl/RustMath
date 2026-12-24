use rustmath_universal::{Evidence, Request, SolutionForm as Form, Status, Task, run, solve};

#[test]
fn algebraic_and_oscillatory() {
    let a = solve("integrate(1/(sqrt(x+1)+sqrt(x+2)),x)");
    assert_eq!(a.status, Status::Solved);
    assert_eq!(a.form, Some(Form::Closed));
    assert!(a.trace.iter().any(|s| s.contains("eşleniği")));
    let a = solve("integrate(cos(2048*x),x,0,1)");
    assert!((a.value.unwrap() - 2048_f64.sin() / 2048.).abs() < 1e-15);
    let a = solve("integrate(sqrt(x+exp(x)),x,0,1)");
    assert_eq!(a.form, Some(Form::Numerical));
    assert!((a.value.unwrap() - 1.4656217027536924).abs() < 1e-10);
    let a = solve("integrate(x/sqrt(sin(x)),x,0,1)");
    let b = solve("integrate(x/sqrt(sin(x)),x,1,0)");
    assert_eq!(a.form, Some(Form::Numerical));
    assert_eq!(a.value.unwrap(), -b.value.unwrap());
    assert!(a.estimated_error.unwrap() < 1e-10);
    assert_ne!(
        solve("integrate(x/sqrt(sin(x)),x,0,4)").status,
        Status::Solved
    );
}
#[test]
fn implicit_branch() {
    let a = solve("ode(y'=x/(1+y^2),y(0)=1)");
    assert_eq!(a.form, Some(Form::Implicit));
    assert_eq!(a.evidence, Evidence::Symbolic);
    assert!(a.conditions.iter().any(|s| s.contains("∂")));
}
#[test]
fn differential_system() {
    let q = Request {
        task: Task::OdeSystem,
        input: "x'=y;y'=-x".into(),
        initial_conditions: vec!["x(0)=1".into(), "y(0)=0".into()],
        ..Default::default()
    };
    let a = solve("ode_system(x'=y;y'=-x,x(0)=1,y(0)=0)");
    assert_eq!(a.form, Some(Form::Closed));
    assert_eq!(a.assignments.len(), 2);
    let a = run(Request {
        order: Some(6),
        ..q.clone()
    });
    assert_eq!(a.form, Some(Form::Series));
    assert_eq!(a.status, Status::Partial);
    let a = run(Request {
        point: Some(1.),
        ..q
    });
    assert_eq!(a.form, Some(Form::Numerical));
    assert!((a.assignments["x"].parse::<f64>().unwrap() - 1f64.cos()).abs() < 1e-9);
}
#[test]
fn inhomogeneous_faces() {
    for (op, velocity) in [("u_t", ""), ("u_tt", ",u_t(x,y,0)=0")] {
        let s = format!(
            "pde({op}=u_xx+u_yy,u(0,y,t)=y,u(1,y,t)=1+y,u(x,0,t)=x,u(x,1,t)=x+1,u(x,y,0)=x+y+sin(pi*x)*sin(pi*y){velocity})"
        );
        let a = solve(&s);
        assert_eq!(a.status, Status::Solved, "{a:?}");
        assert!(a.result.contains("x + y"));
        assert!(a.result.contains("sin"));
        assert_ne!(solve(&s.replace("=x+1,", "=x+2,")).status, Status::Solved);
    }
}
