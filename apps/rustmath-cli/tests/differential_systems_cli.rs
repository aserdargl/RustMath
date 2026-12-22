//! Public CLI paths for multidimensional differential equations.
use std::process::Command;

fn run(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(args)
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn cases_series_and_numerical_endpoint() {
    let eq = r"\begin{cases}x'=t y\\y'=-t x\end{cases}";
    let out = run(&[
        "--to", "dsolve", "--ic", "x(0)=1", "--ic", "y(0)=0", "--var", "t1=1", eq,
    ]);
    assert!(
        out.contains("cos") && out.contains("sin") && out.contains("RK45") && out.contains("0.87758"),
        "{out}"
    );
    let out = run(&["--to", "ode-series", "--point", "1", "--order", "14", eq]);
    assert!(out.contains("O\\left") && out.contains("^{14}"), "{out}");
    let out = run(&["--to", "dsolve", r"\begin{pmatrix}0&t\\-t&0\end{pmatrix}"]);
    assert!(out.contains("cos") && out.contains("C2"), "{out}");
}

#[test]
fn pdsolve_gaussian_and_transport() {
    let out = run(&[
        "--to",
        "pdsolve",
        "--ic",
        "u(x,y,z,0)=e^{-x^2-y^2-z^2}",
        "u_t=u_xx+u_yy+u_zz",
    ]);
    assert!(
        out.starts_with("u =") && out.contains("sqrt") && out.contains('z'),
        "{out}"
    );
    let out = run(&["--to", "pdsolve", "--ic", "u(x,y,0)=x+y", "u_t+u_x+u_y=1"]);
    assert!(out.contains('x') && out.contains('y') && out.contains('t'), "{out}");
}
