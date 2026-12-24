use std::process::Command;

#[test]
fn cli_exact_output_and_errors() {
    let run = |mode, input| Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(["--to", mode, input]).output().unwrap();
    for (mode, input, expected) in [
        ("eval", "0.1+0.2", "3/10"),
        ("taylor", "exp(x)", r"\frac{1}{120}"),
        ("diff", "x^x", r"\ln\left(x\right) + 1"),
        ("integrate", "x*sin(x)", r"-x\cos"),
    ] {
        let result = run(mode, input);
        let text = String::from_utf8(result.stdout).unwrap();
        assert!(result.status.success() && text.contains(expected), "{input}: {text}");
    }
    for (input, message) in [("ln(0)", "tanım kümesi"), ("sqrt(-1)", "tanım kümesi"), ("exp(1000)", "taşma")] {
        let result = run("eval", input);
        assert!(!result.status.success());
        assert!(String::from_utf8(result.stderr).unwrap().contains(message));
    }
}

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

#[test]
fn nested_decimal_ties_reach_the_cli() {
    for (s, even, away) in [
        ("sin(pi/6)+1", "2", "2"),
        ("cos(pi/3)+1", "2", "2"),
        ("0.5+sin(0)", "0", "1"),
        ("sqrt(2)^2/4", "0", "1"),
    ] {
        for (mode, expected) in [("half-even", even), ("half-away", away)] {
            let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
                .args(["--to", "decimal", "--digits", "0", "--rounding", mode, s])
                .output()
                .unwrap();
            assert!(output.status.success(), "{s} {mode}");
            assert_eq!(String::from_utf8_lossy(&output.stdout).trim(), expected);
        }
    }
}

#[test]
fn real_domain_radicals_and_integral_format() {
    let run = |mode: &str, input: &str| {
        Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(["--to", mode, input])
            .output()
            .unwrap()
    };
    for input in ["tan(pi/2)", "tan(-3*pi/2)", "(-8)^(1/2)", "sqrt(-1)*sqrt(-1)"] {
        assert!(!run("eval", input).status.success(), "{input}");
    }
    assert!(run("eval", "tan(pi/2+0.000001)").status.success());
    for (mode, input, expected) in [
        ("eval", "2^(1/2)*2^(1/2)", "2"),
        ("eval", "(-8)^(1/3)", "-2"),
        ("integrate", "1/(x^2+1)", r"\arctan\left(x\right) + C"),
    ] {
        let output = run(mode, input);
        assert_eq!(String::from_utf8_lossy(&output.stdout).trim(), expected, "{input}");
    }
}

#[test]
fn certified_and_search_modes() {
    let run = |args: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_rustmath-cli")).args(args).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8(out.stdout).unwrap()
    };
    assert_eq!(run(&["--to","decimal","--certified","--digits","6","ln(2)"]).trim(),"0.693147");
    let de=run(&["--to","de","--bounds","x=-5,5","(x-2)^2"]);
    let v:serde_json::Value=serde_json::from_str(&de).unwrap();
    assert!(v["minimum"]["value"].as_f64().unwrap()<1e-10);
    let multi=run(&["--to","lbfgs","--scale","--var","x=0","--bounds","x=-5,5","--starts","4","(x-2)^2"]);
    let v:serde_json::Value=serde_json::from_str(&multi).unwrap();
    assert_eq!(v["report"]["trials"].as_array().unwrap().len(),4);
    assert!(run(&["--to","svg","--math-font","STIX Two Math","x+1"]).contains("<path"));
}

#[test]
fn universal_modes_return_structured_answers() {
    for (mode, input, code, roots) in [
        ("universal", "x^5-x-1=0", 0, 1),
        ("universal-json", r#"{"input":"x^2+1=0","domain":"complex"}"#, 0, 2),
        ("universal-json", "{", 2, 0),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(["--to", mode, input]).output().unwrap();
        let answer: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(output.status.code(), Some(code), "{answer}");
        assert_eq!(answer["roots"].as_array().unwrap().len(), roots, "{answer}");
    }
}

#[test]
fn universal_cli_exposes_components_and_intervals() {
    let solve = |input| {
        let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(["--to", "universal", input]).output().unwrap();
        assert!(output.status.success(), "{input}");
        serde_json::from_slice::<serde_json::Value>(&output.stdout).unwrap()
    };
    assert_eq!(solve("hessian(x*y,x,y)")["components"][0][1], "1");
    assert_eq!(solve("x^2=2")["root_intervals"].as_array().unwrap().len(), 2);
}
