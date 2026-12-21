use std::process::Command;

fn run_cli(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(args)
        .output()
        .expect("failed to run rustmath-cli")
}

fn run_ok(args: &[&str]) -> String {
    let out = run_cli(args);
    assert!(
        out.status.success(),
        "rustmath-cli {:?} failed: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap().trim().to_string()
}

fn eval_cli(latex: &str, vars: &[(&str, &str)]) -> f64 {
    let mut args = vec!["--to", "eval"];
    let pairs: Vec<String> = vars.iter().map(|(k, v)| format!("{k}={v}")).collect();
    for p in &pairs {
        args.push("--var");
        args.push(p.as_str());
    }
    args.push("--");
    args.push(latex);
    let txt = run_ok(&args);
    if let Some((n, d)) = txt.split_once('/') {
        n.trim().parse::<f64>().unwrap() / d.trim().parse::<f64>().unwrap()
    } else {
        txt.parse::<f64>()
            .unwrap_or_else(|e| panic!("cannot parse eval output `{txt}` for `{latex}`: {e}"))
    }
}

#[test]
fn cli_laplace_and_ilaplace_roundtrip_via_eval() {
    // Default t -> s and s -> t
    let l1 = run_ok(&["--to", "laplace", "--", r"e^{-2t}\sin(3t)"]);
    let v_l1 = eval_cli(&l1, &[("s", "1")]);
    // 3 / ((1+2)^2 + 9) = 3 / 18 = 1/6
    assert!((v_l1 - 1.0 / 6.0).abs() < 1e-9, "l1={l1}, val={v_l1}");

    let inv1 = run_ok(&["--to", "ilaplace", "--", &l1]);
    let v_inv1 = eval_cli(&inv1, &[("t", "0.7")]);
    let exp1 = (-1.4_f64).exp() * (2.1_f64).sin();
    assert!((v_inv1 - exp1).abs() < 1e-9, "inv1={inv1}, got={v_inv1}, exp={exp1}");

    // Custom --wrt and --to-var
    let l2 = run_ok(&["--to", "laplace", "--wrt", "x", "--to-var", "p", "--", "x^2 * e^(-x)"]);
    assert!(l2.contains('p') && !l2.contains('s'), "l2={l2}");
    let v_l2 = eval_cli(&l2, &[("p", "2")]);
    // 2! / (2 + 1)^3 = 2/27
    assert!((v_l2 - 2.0 / 27.0).abs() < 1e-9, "l2={l2}, val={v_l2}");

    let inv2 = run_ok(&["--to", "ilaplace", "--wrt", "p", "--to-var", "x", "--", &l2]);
    let v_inv2 = eval_cli(&inv2, &[("x", "1.3")]);
    let exp2 = 1.3 * 1.3 * (-1.3_f64).exp();
    assert!((v_inv2 - exp2).abs() < 1e-9, "inv2={inv2}, got={v_inv2}, exp={exp2}");

    // Heaviside shift roundtrip
    let l3 = run_ok(&["--to", "laplace", "--", r"e^{-2(t - 1)} heaviside(t - 1)"]);
    let inv3 = run_ok(&["--to", "ilaplace", "--", &l3]);
    assert!((eval_cli(&inv3, &[("t", "0.5")]) - 0.0).abs() < 1e-9);
    assert!((eval_cli(&inv3, &[("t", "2.0")]) - (-2.0_f64).exp()).abs() < 1e-9);
}

#[test]
fn cli_fourier_and_ifourier_roundtrip_via_eval() {
    // e^{-2|t|} <-> 4 / (4 + \omega^2)
    let f1 = run_ok(&["--to", "fourier", "--", r"e^{-2|t|}"]);
    assert!(f1.contains("\\omega"), "f1={f1}");
    let v_f1 = eval_cli(&f1, &[("omega", "3")]);
    assert!((v_f1 - 4.0 / 13.0).abs() < 1e-9, "f1={f1}, val={v_f1}");

    let inv1 = run_ok(&["--to", "ifourier", "--", &f1]);
    let v_inv1 = eval_cli(&inv1, &[("t", "-1.2")]);
    assert!((v_inv1 - (-2.4_f64).exp()).abs() < 1e-9, "inv1={inv1}, got={v_inv1}");

    // Gaussian e^{-2t^2}
    let f2 = run_ok(&["--to", "fourier", "--", r"e^{-2t^{2}}"]);
    let inv2 = run_ok(&["--to", "ifourier", "--", &f2]);
    let v_inv2 = eval_cli(&inv2, &[("t", "0.8")]);
    assert!((v_inv2 - (-2.0 * 0.64_f64).exp()).abs() < 1e-9, "inv2={inv2}, got={v_inv2}");

    // rect(t) <-> sinc(\omega / 2)
    let f3 = run_ok(&["--to", "fourier", "--", "rect(t)"]);
    let inv3 = run_ok(&["--to", "ifourier", "--", &f3]);
    assert!((eval_cli(&inv3, &[("t", "0.2")]) - 1.0).abs() < 1e-9);
    assert!((eval_cli(&inv3, &[("t", "1.2")]) - 0.0).abs() < 1e-9);

    // Custom --to-var w
    let f4 = run_ok(&["--to", "fourier", "--to-var", "w", "--", "1 / (9 + t^2)"]);
    assert!(f4.contains('w') && !f4.contains("\\omega"), "f4={f4}");
    let v_f4 = eval_cli(&f4, &[("w", "1")]);
    let exp4 = (std::f64::consts::PI / 3.0) * (-3.0_f64).exp();
    assert!((v_f4 - exp4).abs() < 1e-9, "f4={f4}, got={v_f4}, exp={exp4}");
}

#[test]
fn cli_ztrans_and_iztrans_roundtrip_via_eval() {
    // n * (1/2)^n
    let z1 = run_ok(&["--to", "ztrans", "--", "n * (1/2)^n"]);
    let v_z1 = eval_cli(&z1, &[("z", "3")]);
    // (0.5 * 3) / (3 - 0.5)^2 = 1.5 / 6.25 = 0.24
    assert!((v_z1 - 0.24).abs() < 1e-9, "z1={z1}, val={v_z1}");

    let inv1 = run_ok(&["--to", "iztrans", "--", &z1]);
    for k in 0..=5 {
        let ks = k.to_string();
        let got = eval_cli(&inv1, &[("n", &ks)]);
        let exp = (k as f64) * 0.5_f64.powi(k);
        assert!((got - exp).abs() < 1e-9, "inv1={inv1} at n={k}: got={got}, exp={exp}");
    }

    // sin(pi/4 * n)
    let z2 = run_ok(&["--to", "ztrans", "--", r"\sin(\frac{\pi}{4} n)"]);
    let inv2 = run_ok(&["--to", "iztrans", "--", &z2]);
    for k in 0..=5 {
        let ks = k.to_string();
        let got = eval_cli(&inv2, &[("n", &ks)]);
        let exp = (std::f64::consts::FRAC_PI_4 * (k as f64)).sin();
        assert!((got - exp).abs() < 1e-9, "inv2={inv2} at n={k}: got={got}, exp={exp}");
    }

    // ODE CLI with Heaviside forcing solved via Laplace fallback
    let ode_out = run_ok(&[
        "--to",
        "dsolve",
        "--var",
        "t",
        "--ic",
        "y(0)=0",
        "--ic",
        "y'(0)=0",
        "--",
        "y'' + y = heaviside(t - 1)",
    ]);
    let rhs = ode_out.strip_prefix("y = ").expect("expected y = ...");
    assert!((eval_cli(rhs, &[("t", "0.5")]) - 0.0).abs() < 1e-9);
    assert!((eval_cli(rhs, &[("t", "2.0")]) - (1.0 - 1.0_f64.cos())).abs() < 1e-9);
}

#[test]
fn cli_reviewer_probes_sinh_cos_sin2_iztrans_parens_and_clean_laplace() {
    // 1. \sinh(t)\cos(t) -> (s^2 - 2) / ((s^2 - 2s + 2)(s^2 + 2s + 2))
    let sh_cos = run_ok(&["--to", "laplace", "--", r"\sinh(t)\cos(t)"]);
    let v_sh = eval_cli(&sh_cos, &[("s", "3")]);
    // (3 - 1)/(2*((3-1)^2 + 1)) - (3 + 1)/(2*((3+1)^2 + 1)) = 1/5 - 2/17 = 7/85
    assert!((v_sh - 7.0 / 85.0).abs() < 1e-9, "got {sh_cos} -> {v_sh}");

    // 2. \sin^{2}(t) -> 2 / (s * (s^2 + 4))
    let sin2 = run_ok(&["--to", "laplace", "--", r"\sin^{2}(t)"]);
    let v_sin2 = eval_cli(&sin2, &[("s", "3")]);
    assert!((v_sin2 - 2.0 / 39.0).abs() < 1e-9, "got {sin2} -> {v_sin2}");

    // 3. iztrans of z^2 / (z - 0.5)^2 parenthesizes (1/2)^n and evaluates back via --to eval
    let iz = run_ok(&["--to", "iztrans", "--", r"\frac{z^{2}}{(z-0.5)^{2}}"]);
    assert!(iz.contains(r"\left(\frac{1}{2}\right)^{n}"), "got `{iz}`");
    assert!(!iz.contains(r"\frac{1}{2}^{n}"), "got `{iz}`");
    assert!((eval_cli(&iz, &[("n", "3")]) - 0.5).abs() < 1e-9, "got `{iz}`");
    assert!((eval_cli(&iz, &[("n", "4")]) - 5.0 / 16.0).abs() < 1e-9, "got `{iz}`");

    // 4. Clean outputs for heaviside(t-1)(t-1)^2 and t\cos(2t)
    let heav = run_ok(&["--to", "laplace", "--", "heaviside(t-1)(t-1)^2"]);
    assert_eq!(heav, r"\frac{2e^{-s}}{s^{3}}");
    assert!((eval_cli(&heav, &[("s", "2")]) - 2.0 * (-2.0_f64).exp() / 8.0).abs() < 1e-9);

    let tcos = run_ok(&["--to", "laplace", "--", r"t\cos(2t)"]);
    assert_eq!(tcos, r"\frac{s^{2} - 4}{\left(s^{2} + 4\right)^{2}}");
    assert!((eval_cli(&tcos, &[("s", "3")]) - 5.0 / 169.0).abs() < 1e-9);
}

