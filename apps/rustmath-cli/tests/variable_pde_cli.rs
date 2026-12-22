use std::process::Command;

#[test]
fn numerical_point_is_labeled_and_rejects_bad_coordinates() {
    let run = |point: &str| {
        Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args([
                "--to",
                "pdsolve",
                "--at",
                point,
                "--ic",
                "u(x,0)=sin(pi*x)",
                "--ic",
                "u(0,t)=0",
                "--ic",
                "u(1,t)=0",
                "u_t=((1+x)*u_x)_x",
            ])
            .output()
            .unwrap()
    };
    let out = run("x=0.3,t=0.1");
    assert!(out.status.success(), "{:?}", out);
    let s = String::from_utf8(out.stdout).unwrap();
    assert!(s.contains("SAYISAL") && s.contains("hata"));
    let v = s
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    // Independent solve_ivp reference from variable_coefficient_pde/numeric.rs.
    assert!((v - 0.21296913644320778).abs() < 1e-5);
    for at in ["x=0.3", "0.2", "x=7,t=0.1", "x=0.2,t=oops"] {
        assert!(!run(at).status.success(), "{at}");
    }
}

#[test]
fn exact_solution_displays_domain() {
    let out = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(["--to", "pdsolve", "--ic", "u(x,0)=x^2", "u_t=x^2*u_xx"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert!(String::from_utf8(out.stderr).unwrap().contains("x > 0"));
}
