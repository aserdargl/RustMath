use rustmath_universal::{Evidence, Status, solve, solve_json};
use serde_json::{Value, json};
fn ask(q: Value) -> Value {
    serde_json::from_str(&solve_json(&q.to_string())).unwrap()
}

#[test]
fn radicals_and_polynomial_phases() {
    for s in [
        "integrate((7*x^5+4*x^2+2)/sqrt(x^5+x^2+1),x)",
        "integrate(sqrt(x+1)*sqrt(x+2),x)",
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{a:?}");
        assert!(a.trace.iter().any(|s| s.contains("R√Q")));
    }
    for k in [61., 1000., 20000.] {
        let a = solve(&format!("integrate(x*cos({k}*x^2),x,0,1)"));
        assert!((a.value.unwrap() - f64::sin(k) / (2. * k)).abs() < 1e-12);
        let b = solve(&format!("integrate(x^2*sin({k}*x^3),x,1,0)"));
        assert!((b.value.unwrap() - (k.cos() - 1.) / (3. * k)).abs() < 1e-12);
    }
    assert_ne!(
        solve("integrate(sin(999999*x^3),x,0,1)").status,
        Status::Solved
    );
}
#[test]
fn nonlinear_ivp() {
    let mut q = json!({"task":"ode_system","input":"x'=x*y;y'=-x*y","initial_conditions":["x(0)=0.5","y(0)=0.5"],"point":1});
    let a = ask(q.clone());
    assert_eq!(a["form"], "numerical", "{a}");
    let x = a["assignments"]["x"]
        .as_str()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((x - 1. / (1. + (-1f64).exp())).abs() < 1e-9);
    q["initial_conditions"] = json!(["x(0)=1", "y(1)=2"]);
    assert_ne!(ask(q)["status"], "Solved");
}
#[test]
fn timed_box_data() {
    let heat =
        "pde(u_t=u_xx+u_yy,u(0,y,t)=y^2+2t,u(1,y,t)=y^2+2t,u(x,0,t)=2t,u(x,1,t)=1+2t,u(x,y,0)=y^2)";
    let wave = "pde(u_tt=u_xx+u_yy,u(0,y,t)=y*t,u(1,y,t)=y*t,u(x,0,t)=0,u(x,1,t)=t,u(x,y,0)=0,u_t(x,y,0)=y)";
    assert_eq!(solve(heat).result, "u = y^{2} + 2t");
    let rotated =
        "pde(u_t=u_xx+u_yy,u(0,y,t)=2t,u(1,y,t)=1+2t,u(x,0,t)=x^2+2t,u(x,1,t)=x^2+2t,u(x,y,0)=x^2)";
    assert_eq!(solve(rotated).result, "u = x^{2} + 2t");
    assert_eq!(solve(wave).result, r"u = t \cdot y");
    assert_ne!(solve(&heat.replace("2t", "3t")).status, Status::Solved);
    assert_ne!(
        solve(&wave.replace("u_t(x,y,0)=y", "u_t(x,y,0)=0")).status,
        Status::Solved
    );
}
#[test]
fn exact_kkt() {
    let cert = |s: &str| ask(json!({"input":s}))["optimization"]["global_certificate"].clone();
    let a = cert("optimize((x-2)^2+(y-1)^2,x=0,y=0,constraint(x+y<=1))");
    assert_eq!(a["minimum"], "2");
    assert_eq!(a["multipliers"], json!(["2"]));
    let b = cert("optimize(x^2+2*y^2,x=0,y=0,constraint(x+y=1))");
    assert_eq!(b["minimum"], "2/3", "{b}");
    assert_eq!(b["point"]["x"], "2/3");
    assert!(cert("optimize(x^4-2*x^2,x=1)").is_null());
    assert!(cert("optimize(x^2-y^2,x=0,y=0)").is_null());
    assert!(cert("optimize(x^2+y^2,x=0,y=0,constraint(x^2+y^2<=1))").is_null());
    assert!(cert("optimize((x-1.00000000000000001)^2,x=0)").is_null());
    assert!(cert("optimize(x^2,x=0,constraint(x>=1.00000000000000001))").is_null());
    let c = ask(
        json!({"task":"optimize","input":"(x-4)^2","variables":["x"],"optimization":{"initial":[0],"bounds":[[-1,2]]}}),
    );
    assert_eq!(c["optimization"]["global_certificate"]["minimum"], "4");
}
#[test]
fn directed_rounding() {
    for (f, expected) in [
        ("cbrt(-2)", "-1.25992104989487316477"),
        ("cbrt(0)", "0.00000000000000000000"),
        (r"\operatorname{normalcdf}(1)", "0.84134474606854294859"),
        (r"\operatorname{log1p}(1)", "0.69314718055994530942"),
        (r"\operatorname{expm1}(1)", "1.71828182845904523536"),
        (r"\operatorname{sinc}(1)", "0.84147098480789650665"),
        (r"\operatorname{logistic}(1)", "0.73105857863000487925"),
    ] {
        let a = solve(&format!("certified({f},20)"));
        assert_eq!(a.evidence, Evidence::Certified, "{a:?}");
        assert_eq!(a.result, expected);
    }
    assert_ne!(
        solve(r"certified(\operatorname{log1p}(-1),5)").status,
        Status::Solved
    );
}
