use rustmath_universal::{Answer, Evidence, Status, solve, solve_json};
fn checked(input: &str, index: usize) -> Answer {
    let a = solve(input);
    assert_eq!(
        a.status,
        Status::Partial,
        "{input}: {:?} {:?}",
        a.message,
        a.trace
    );
    assert_eq!(a.evidence, Evidence::Numeric);
    assert!(
        a.trace
            .iter()
            .any(|s| s.contains(&format!("indis-{index},"))),
        "{:?}",
        a.trace
    );
    assert!(a.estimated_error.is_some_and(f64::is_finite));
    assert!(a.trace.last().unwrap().contains("kısıt kalanı"));
    a
}
fn row<const N: usize>(xs: &[String]) -> [f64; N] {
    assert_eq!(xs.len(), N);
    std::array::from_fn(|i| xs[i].parse().unwrap())
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8, "{a} vs {b}")
}
#[test]
fn index_two_time_dependent() {
    for s in [
        "dae(z,y-t^2,0,1,0,0,12)",
        "dae_system(z,y-t^2,0,1,y=0,z=1,12)",
    ] {
        let a = checked(s, 2);
        for point in &a.components {
            let [t, y, z] = row(point);
            close(y, t * t);
            close(z, 2. * t);
        }
    }
    for s in [
        "dae_system(-z,y,0,1,y=0,z=1,8)",
        "dae_implicit(p+z;y,0,1,y=0,p=0,z=0,8)",
    ] {
        let a = checked(s, 2);
        for point in &a.components {
            for v in &point[1..] {
                close(v.parse().unwrap(), 0.);
            }
        }
    }
}
#[test]
fn coupled_index_two_has_free_dynamics() {
    // x'= -x + z, y'= -y + z, x+y=1. Thus z=1/2.
    let a = checked("dae_system(-x+z;-y+z,x+y-1,0,1,x=1;y=0,z=0,32)", 2);
    for point in &a.components {
        let [t, x, y, z] = row(point);
        close(x + y, 1.);
        close(z, 0.5);
        assert!((x - (1. + (-t).exp()) / 2.).abs() < 0.00015);
    }
}
#[test]
fn index_three_explicit_time_and_implicit_form() {
    let a = checked("dae_system(v;z,x-sin(t),0,1,x=0;v=1,z=0,16)", 3);
    for point in &a.components {
        let [t, x, v, z] = row(point);
        close(x, t.sin());
        close(v, t.cos());
        close(z, -x);
    }
    let a = checked(
        "dae_implicit(2*p-2*v;q-z;x-t^2,0,1,x=0;v=0,p=0;q=0,z=0,12)",
        3,
    );
    assert_eq!(a.variables, ["t", "x", "v", "p", "q", "z"]);
    for point in &a.components {
        let [t, x, v, p, q, z] = row(point);
        close(x, t * t);
        close(v, 2. * t);
        close(p, v);
        close(q, 2.);
        close(z, q);
    }
}
#[test]
fn circular_motion_conserves_constraints_and_converges() {
    let err = |n| {
        let a = checked(
            &format!("dae_system(u;v;-z*x;-z*y,x^2+y^2-1,0,1,x=1;y=0;u=0;v=1,z=0,{n})"),
            3,
        );
        let mut max = 0_f64;
        for point in &a.components {
            let [t, x, y, u, v, z] = row(point);
            close(x * x + y * y, 1.);
            close(x * u + y * v, 0.);
            close(z, u * u + v * v);
            max = max.max((x - t.cos()).hypot(y - t.sin()));
        }
        max
    };
    let (coarse, fine) = (err(16), err(32));
    assert!(fine < coarse / 3. && fine < 0.0004, "{coarse} -> {fine}");
}
#[test]
fn implicit_pendulum_retains_constraint_and_physical_multiplier() {
    let a = checked(
        "dae_implicit(p-u;q-v;r+z*x;s+z*y+9.81;x^2+y^2-1,0,0.5,x=1;y=0;u=0;v=0,p=0;q=0;r=0;s=0,z=0,16)",
        3,
    );
    for point in &a.components {
        let [_, x, y, u, v, p, q, r, s, z] = row(point);
        close(x * x + y * y, 1.);
        close(x * u + y * v, 0.);
        close(p, u);
        close(q, v);
        close(r, -z * x);
        close(s, -z * y - 9.81);
        close(z, u * u + v * v - 9.81 * y);
    }
}
#[test]
fn mixed_constraint_depths() {
    let a = checked(
        "dae_system(v;z;w,x-t^2;y-t;b-v,0,1,x=0;v=0;y=0,z=1;w=1;b=0,8)",
        3,
    );
    for point in &a.components {
        let [t, x, v, y, z, w, b] = row(point);
        close(x, t * t);
        close(v, 2. * t);
        close(y, t);
        close(z, 2.);
        close(w, 1.);
        close(b, v);
    }
}
#[test]
fn projection_is_explicit_and_checks_velocity() {
    for (x, v) in [(0.1, 0.), (0., 0.1)] {
        let args = format!("v;z,x-t^2,0,1,x={x};v={v},z=0,8");
        let bad = solve(&format!("dae_system({args})"));
        assert_eq!(bad.status, Status::Invalid);
        assert!(bad.components.is_empty());
        let a = checked(&format!("dae_system({args},project)"), 3);
        let [_, x, v, z] = row(&a.components[0]);
        close(x, 0.);
        close(v, 0.);
        close(z, 2.);
    }
    let a = checked("dae(z,y-t^2,0,1,0.01,0,12,project)", 2);
    close(row::<3>(&a.components[0])[1], 0.);
    let response: serde_json::Value = serde_json::from_str(&solve_json(
        r#"{"task":"dae_implicit","input":"p-v;q-z;x-t^2,0,1,x=0;v=0.1,p=0;q=0,z=0,8,project"}"#,
    ))
    .unwrap();
    assert_eq!(response["status"], "Partial");
    assert_eq!(response["components"].as_array().unwrap().len(), 17);
}
#[test]
fn no_false_success_on_singular_or_higher_index() {
    for input in [
        "dae_system(y*z,y,0,1,y=0,z=1,8)",
        "dae_system(v;w;z,x,0,1,x=0;v=0;w=0,z=0,8)",
        "dae_system(z;w,x;2*x,0,1,x=0;y=0,z=0;w=0,8)",
        "dae_system(z*(1-t),x,0,1,x=0,z=0,8)",
        "dae_system(z,y^2,0,1,y=0,z=1,8)",
    ] {
        let a = solve(input);
        assert!(
            matches!(
                a.status,
                Status::Invalid | Status::Unknown | Status::Unsupported
            ),
            "{input} {a:?}"
        );
        assert!(a.components.is_empty());
    }
}
