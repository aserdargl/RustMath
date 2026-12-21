use std::process::Command;

fn run_cli(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(args)
        .output()
        .expect("failed to run rustmath-cli")
}

fn eval_solution_rhs(sol_line: &str, extra_vars: &[(&str, &str)]) -> f64 {
    let rhs = sol_line
        .trim()
        .strip_prefix("y = ")
        .unwrap_or_else(|| panic!("expected `y = ...`, got `{sol_line}`"));
    let mut args = vec!["--to", "eval"];
    let mut pairs = Vec::new();
    for &(k, v) in extra_vars {
        pairs.push(format!("{k}={v}"));
    }
    for p in &pairs {
        args.push("--var");
        args.push(p.as_str());
    }
    args.push("--");
    args.push(rhs);
    let out = run_cli(&args);
    assert!(
        out.status.success(),
        "eval failed on `{rhs}`: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let txt = String::from_utf8(out.stdout).unwrap();
    let trimmed = txt.trim();
    if let Some((num, den)) = trimmed.split_once('/') {
        num.trim().parse::<f64>().unwrap() / den.trim().parse::<f64>().unwrap()
    } else {
        trimmed
            .parse::<f64>()
            .unwrap_or_else(|e| panic!("could not parse eval output `{trimmed}`: {e}"))
    }
}

#[test]
fn cli_dsolve_general_solutions_and_roundtrip_eval() {
    // 1. y' + 2y = 0 -> y = C1 * e^{-2x}
    let out1 = run_cli(&["--to", "dsolve", "y' + 2y = 0"]);
    assert!(out1.status.success(), "{}", String::from_utf8_lossy(&out1.stderr));
    let line1 = String::from_utf8(out1.stdout).unwrap();
    let first1 = line1.lines().next().unwrap();
    assert!(first1.starts_with("y = ") && first1.contains("C1"), "{first1}");
    let v1 = eval_solution_rhs(first1, &[("C1", "3"), ("x", "0.5")]);
    assert!((v1 - 3.0 * (-1.0_f64).exp()).abs() < 1e-9, "got {v1}");

    // 2. y'' - 3y' + 2y = 0 -> C1, C2
    let out2 = run_cli(&["--to", "dsolve", "y'' - 3y' + 2y = 0"]);
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    let line2 = String::from_utf8(out2.stdout).unwrap();
    let first2 = line2.lines().next().unwrap();
    assert!(
        first2.starts_with("y = ") && first2.contains("C1") && first2.contains("C2"),
        "{first2}"
    );
    let v2 = eval_solution_rhs(first2, &[("C1", "1"), ("C2", "1"), ("x", "0.7")]);
    assert!((v2 - (0.7_f64.exp() + 1.4_f64.exp())).abs() < 1e-9, "got {v2}");

    // 3. \frac{dy}{dx} = x y
    let out3 = run_cli(&["--to", "dsolve", r"\frac{dy}{dx} = x y"]);
    assert!(out3.status.success(), "{}", String::from_utf8_lossy(&out3.stderr));
    let line3 = String::from_utf8(out3.stdout).unwrap();
    let first3 = line3.lines().next().unwrap();
    assert!(first3.starts_with("y = ") && first3.contains("C1"), "{first3}");
    let v3 = eval_solution_rhs(first3, &[("C1", "2"), ("x", "1.2")]);
    assert!((v3 - 2.0 * (0.5 * 1.44_f64).exp()).abs() < 1e-9, "got {v3}");

    // 4. \frac{d^2y}{dx^2} + y = 0
    let out4 = run_cli(&["--to", "dsolve", r"\frac{d^2y}{dx^2} + y = 0"]);
    assert!(out4.status.success(), "{}", String::from_utf8_lossy(&out4.stderr));
    let line4 = String::from_utf8(out4.stdout).unwrap();
    let first4 = line4.lines().next().unwrap();
    assert!(
        first4.starts_with("y = ") && first4.contains("C1") && first4.contains("C2"),
        "{first4}"
    );

    // 5. --var t with \dot y + 2y = 0
    let out5 = run_cli(&["--to", "dsolve", "--var", "t", r"\dot y + 2y = 0"]);
    assert!(out5.status.success(), "{}", String::from_utf8_lossy(&out5.stderr));
    let line5 = String::from_utf8(out5.stdout).unwrap();
    let first5 = line5.lines().next().unwrap();
    assert!(first5.starts_with("y = ") && first5.contains("C1") && first5.contains('t'), "{first5}");
    let v5 = eval_solution_rhs(first5, &[("C1", "4"), ("t", "0.5")]);
    assert!((v5 - 4.0 * (-1.0_f64).exp()).abs() < 1e-9, "got {v5}");
}

#[test]
fn cli_dsolve_ivp_repeatable_ic_and_eval_probe() {
    // 1. y' + 2y = e^x, y(0) = 1
    let out1 = run_cli(&["--to", "dsolve", "--ic", "y(0)=1", "y' + 2y = e^x"]);
    assert!(out1.status.success(), "{}", String::from_utf8_lossy(&out1.stderr));
    let line1 = String::from_utf8(out1.stdout).unwrap();
    let first1 = line1.lines().next().unwrap();
    assert!(first1.starts_with("y = ") && !first1.contains("C1"), "{first1}");
    let v1 = eval_solution_rhs(first1, &[("x", "0.5")]);
    let exp1 = 0.5_f64.exp() / 3.0 + (2.0 / 3.0) * (-1.0_f64).exp();
    assert!((v1 - exp1).abs() < 1e-9, "got {v1}, expected {exp1}");

    // 2. y'' + y = \sin x, y(0)=1, y'(0)=0
    let out2 = run_cli(&[
        "--to",
        "dsolve",
        "--ic",
        "y(0)=1",
        "--ic",
        "y'(0)=0",
        r"y'' + y = \sin x",
    ]);
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    let line2 = String::from_utf8(out2.stdout).unwrap();
    let first2 = line2.lines().next().unwrap();
    assert!(first2.starts_with("y = ") && !first2.contains("C1"), "{first2}");
    let x = 1.2_f64;
    let v2 = eval_solution_rhs(first2, &[("x", "1.2")]);
    let exp2 = x.cos() + 0.5 * x.sin() - 0.5 * x * x.cos();
    assert!((v2 - exp2).abs() < 1e-9, "got {v2}, expected {exp2}");

    // 3. Cauchy-Euler: x^2 y'' - 2x y' + 2y = 0, y(1)=3, y'(1)=5 -> x + 2x^2
    let out3 = run_cli(&[
        "--to",
        "dsolve",
        "--ic",
        "y(1)=3",
        "--ic",
        "y'(1)=5",
        "x^2 y'' - 2x y' + 2y = 0",
    ]);
    assert!(out3.status.success(), "{}", String::from_utf8_lossy(&out3.stderr));
    let line3 = String::from_utf8(out3.stdout).unwrap();
    let first3 = line3.lines().next().unwrap();
    let v3 = eval_solution_rhs(first3, &[("x", "2.5")]);
    assert!((v3 - (2.5 + 2.0 * 6.25)).abs() < 1e-9, "got {v3}");
}

#[test]
fn cli_dsolve_help_and_unsolvable_error() {
    let help = run_cli(&["--help"]);
    assert!(help.status.success());
    let help_err = String::from_utf8(help.stderr).unwrap();
    assert!(help_err.contains("dsolve") && help_err.contains("--ic"), "{help_err}");

    let fail = run_cli(&["--to", "dsolve", "y' = \\sin(x y)"]);
    assert!(!fail.status.success());
    let err_txt = String::from_utf8(fail.stderr).unwrap();
    assert!(
        err_txt.contains("sayısal") || err_txt.contains("rk45"),
        "expected Turkish fallback error, got: {err_txt}"
    );
}

#[test]
fn cli_dsolve_reviewer_regression_probes() {
    // 1. y' = 2xy^2, y(0)=1 -> -1/(x^2 - 1), check at x=4 and x=-3
    let o1 = run_cli(&["--to", "dsolve", "--ic", "y(0)=1", "--", "y' = 2xy^2"]);
    assert!(o1.status.success(), "{}", String::from_utf8_lossy(&o1.stderr));
    let l1 = String::from_utf8(o1.stdout).unwrap();
    let f1 = l1.lines().next().unwrap();
    assert!(!f1.contains("xy"), "{f1}");
    assert!((eval_solution_rhs(f1, &[("x", "4")]) - (-1.0 / 15.0)).abs() < 1e-9);
    assert!((eval_solution_rhs(f1, &[("x", "-3")]) - (-1.0 / 8.0)).abs() < 1e-9);

    // 2. y' + y \tan x = \cos x, y(0)=0 -> x cos(x), check at x=4 (> pi) and x=-3
    let o2 = run_cli(&["--to", "dsolve", "--ic", "y(0)=0", "--", r"y' + y \tan x = \cos x"]);
    assert!(o2.status.success(), "{}", String::from_utf8_lossy(&o2.stderr));
    let l2 = String::from_utf8(o2.stdout).unwrap();
    let f2 = l2.lines().next().unwrap();
    assert!(!f2.contains("arctan"), "{f2}");
    assert!((eval_solution_rhs(f2, &[("x", "4")]) - (4.0 * 4.0_f64.cos())).abs() < 1e-9);
    assert!((eval_solution_rhs(f2, &[("x", "-3")]) - (-3.0 * (-3.0_f64).cos())).abs() < 1e-9);

    // 3. (2xy + 1) + (x^2 + 2y) y' = 0, y(0)=1 -> (-x^2 + sqrt(x^4 - 4x + 4))/2
    let o3 = run_cli(&[
        "--to",
        "dsolve",
        "--ic",
        "y(0)=1",
        "--",
        "(2xy + 1) + (x^2 + 2y) y' = 0",
    ]);
    assert!(o3.status.success(), "{}", String::from_utf8_lossy(&o3.stderr));
    let l3 = String::from_utf8(o3.stdout).unwrap();
    let f3 = l3.lines().next().unwrap();
    let exp_4 = (-16.0 + (256.0_f64 - 16.0 + 4.0).sqrt()) / 2.0;
    let exp_m3 = (-9.0 + (81.0_f64 + 12.0 + 4.0).sqrt()) / 2.0;
    assert!((eval_solution_rhs(f3, &[("x", "4")]) - exp_4).abs() < 1e-9);
    assert!((eval_solution_rhs(f3, &[("x", "-3")]) - exp_m3).abs() < 1e-9);

    // 4. Compact exact outputs (no float literals)
    let o4 = run_cli(&["--to", "dsolve", "--ic", "y(1)=1", "--", r"y' = \frac{y}{x} + x"]);
    assert!(o4.status.success());
    assert_eq!(String::from_utf8(o4.stdout).unwrap().trim(), "y = x^{2}");

    let o5 = run_cli(&["--to", "dsolve", "--ic", "y(1)=1", "--", r"y' = \frac{x^2+y^2}{x y}"]);
    assert!(o5.status.success());
    let l5 = String::from_utf8(o5.stdout).unwrap();
    let f5 = l5.lines().next().unwrap();
    assert!(!f5.contains("e^{") && !f5.contains('.'), "{f5}");
    assert!((eval_solution_rhs(f5, &[("x", "4")]) - (4.0 * (2.0 * 4.0_f64.ln() + 1.0).sqrt())).abs() < 1e-9);

    let o6 = run_cli(&["--to", "dsolve", "--ic", "y(0)=1", "--", "y' = -y + x"]);
    assert!(o6.status.success());
    let l6 = String::from_utf8(o6.stdout).unwrap();
    let f6 = l6.lines().next().unwrap();
    assert!(!f6.contains("e^{x}") && !f6.contains('.'), "{f6}");
    assert!((eval_solution_rhs(f6, &[("x", "4")]) - (3.0 + 2.0 * (-4.0_f64).exp())).abs() < 1e-9);

    let o7 = run_cli(&["--to", "dsolve", "--", r"y'' + y = \sec x"]);
    assert!(o7.status.success());
    let l7 = String::from_utf8(o7.stdout).unwrap();
    let f7 = l7.lines().next().unwrap();
    assert!(!f7.contains("\\sec") && !f7.contains("\\tan") && !f7.contains('.'), "{f7}");

    let o8 = run_cli(&["--to", "dsolve", "--ic", "y(0)=2", "--", "y' + y = y^2"]);
    assert!(o8.status.success());
    let l8 = String::from_utf8(o8.stdout).unwrap();
    let f8 = l8.lines().next().unwrap();
    assert!(!f8.contains('.'), "must have exact constants, got: {f8}");
    assert!((eval_solution_rhs(f8, &[("x", "-3")]) - (1.0 / (1.0 - 0.5 * (-3.0_f64).exp()))).abs() < 1e-9);

    let o9 = run_cli(&["--to", "dsolve", "--", r"y^{(4)} + y = 0"]);
    assert!(o9.status.success());
    let l9 = String::from_utf8(o9.stdout).unwrap();
    let f9 = l9.lines().next().unwrap();
    assert!(f9.contains("\\sqrt{2}") && !f9.contains('.'), "expected exact sqrt(2)/2, got: {f9}");
}
