use std::process::Command;

#[test]
fn cli_translates_evaluates_and_renders_svg() {
    let exe = env!("CARGO_BIN_EXE_rustmath-cli");

    let out_rust = Command::new(exe)
        .args(["--to", "rust", r"\frac{x^2 + 1}{2}"])
        .output()
        .unwrap();
    assert!(out_rust.status.success());
    let rust_code = String::from_utf8_lossy(&out_rust.stdout);
    assert!(
        rust_code.contains("powi(2)") || rust_code.contains("/ 2"),
        "{rust_code}"
    );

    let out_eval = Command::new(exe)
        .args(["--to", "eval", "--var", "x=3", "x^2 + 2*x + 1"])
        .output()
        .unwrap();
    assert!(out_eval.status.success());
    let eval_txt = String::from_utf8_lossy(&out_eval.stdout);
    assert!(eval_txt.contains("16"), "{eval_txt}");

    let out_exact = Command::new(exe)
        .args(["--to", "exact", r"\frac{1}{3} + \frac{1}{6}"])
        .output()
        .unwrap();
    assert!(out_exact.status.success());
    let exact_txt = String::from_utf8_lossy(&out_exact.stdout);
    assert!(exact_txt.contains("1/2"), "{exact_txt}");

    let out_svg = Command::new(exe)
        .args(["--to", "svg", r"\sqrt{x}"])
        .output()
        .unwrap();
    assert!(out_svg.status.success());
    let svg_txt = String::from_utf8_lossy(&out_svg.stdout);
    assert!(svg_txt.contains("<svg ") && svg_txt.contains("</svg>"));
}

#[test]
fn cli_rejects_invalid_values_and_preserves_function_powers() {
    let run = |mode: &str, source: &str| {
        Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(["--to", mode, source])
            .output()
            .unwrap()
    };
    for source in ["0/0", r"\sqrt{-1}", r"\ln(-1)", "0^{-1}"] {
        let result = run("eval", source);
        assert_eq!(result.status.code(), Some(2));
        assert!(result.stdout.is_empty());
    }
    for (mode, source, expected) in [
        ("python", r"\sin(x)^2", "np.sin(x)**2"),
        ("python", r"\sin^2(x)", "np.sin(x)**2"),
        ("limit", "1/x^2", r"\infty"),
        ("simplify", "x/x", r"\frac{x}{x}"),
    ] {
        let result = run(mode, source);
        assert!(result.status.success());
        assert_eq!(String::from_utf8_lossy(&result.stdout).trim(), expected);
    }
    assert_eq!(run("lean4-verify-value", "sqrt(2)").status.code(), Some(2));
}

#[test]
fn precision_bounds_and_verification_guards() {
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(args)
            .output()
            .unwrap()
    };
    let decimal = run(&[
        "--to",
        "decimal",
        "--digits",
        "20",
        "--var",
        "x=1.00000000000000000001",
        "x-1",
    ]);
    assert!(decimal.status.success());
    assert_eq!(
        String::from_utf8_lossy(&decimal.stdout).trim(),
        "0.00000000000000000001"
    );
    for m in ["bfgs", "lbfgs"] {
        let o = run(&["--to", m, "--var", "x=0", "--bounds", "x=-2,2", "(x-4)^2"]);
        assert!(o.status.success());
        let json: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(json["minimum"]["x"][0], 2.0);
    }
    assert_eq!(
        run(&["--to", "lean4-simplify", "x/x"]).status.code(),
        Some(2)
    );
}

#[test]
fn nonlinear_constraints_are_enforced() {
    let run = |c: &str| {
        Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args([
                "--to",
                "lbfgs",
                "--var",
                "x=1",
                "--constraint",
                c,
                "--constraint",
                "x>=0",
                "(x-4)^2",
            ])
            .output()
            .unwrap()
    };
    let o = run("x^2<=4");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stdout));
    let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["minimum"]["reason"], "Stationary");
    assert!((v["minimum"]["x"][0].as_f64().unwrap() - 2.).abs() < 1e-7);
    assert_eq!(run("x^2<=-1").status.code(), Some(3));
    assert_eq!(run("x<0").status.code(), Some(2));
}

#[test]
fn explicit_rounding_mode() {
    for (mode, expected) in [("half-even", "1.00"), ("half-away", "1.01")] {
        let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args([
                "--to",
                "decimal",
                "--digits",
                "2",
                "--rounding",
                mode,
                "1.005",
            ])
            .output()
            .unwrap();
        assert!(output.status.success());
        assert_eq!(String::from_utf8_lossy(&output.stdout).trim(), expected);
    }
}
