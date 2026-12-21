use std::process::Command;

fn run(args: &[&str]) -> (bool, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(args)
        .output()
        .expect("failed to run rustmath-cli");
    let text = if out.status.success() { out.stdout } else { out.stderr };
    (out.status.success(), String::from_utf8(text).unwrap().trim().to_string())
}

fn ok(args: &[&str]) -> String {
    let (success, text) = run(args);
    assert!(success, "rustmath-cli {args:?} failed: {text}");
    text
}

#[test]
fn eval_prints_exact_integers_rationals_and_factorisations() {
    assert_eq!(ok(&["--to", "eval", "--", "30!"]), "265252859812191058636308480000000");
    assert_eq!(ok(&["--to", "eval", "--", r"\prod_{k=1}^{10} \frac{k}{k+1}"]), "1/11");
    assert_eq!(ok(&["--to", "eval", "--", "is_prime(1000000000000000009)"]), "1");
    assert_eq!(ok(&["--to", "eval", "--", "factorint(600851475143)"]), r"71 \cdot 839 \cdot 1471 \cdot 6857");
    assert_eq!(ok(&["--to", "eval", "--", r"\operatorname{factor}(360)"]), r"2^{3} \cdot 3^{2} \cdot 5");
    let (success, err) = run(&["--to", "eval", "--", "factorint(1.5)"]);
    assert!(!success && err.contains("tam sayı"), "{err}");
}

#[test]
fn eval_uses_parseable_scientific_form_for_tiny_and_huge_values() {
    let tiny = ok(&["--to", "eval", "--", r"\operatorname{erfc}(10)"]);
    assert_eq!(tiny, "2.08848758376254e-45");
    let huge = ok(&["--to", "eval", "--", r"\Gamma(171.5)"]);
    assert!(huge.ends_with("e307"), "{huge}");
    // The printed form reads back through --to eval.
    let back: f64 = ok(&["--to", "eval", "--", &format!("{tiny} \\cdot 10^{{45}}")]).parse().unwrap();
    assert!((back - 2.08848758376254).abs() < 1e-12);
    assert_eq!(ok(&["--to", "eval", "--", "0.5"]), "1/2");
}

#[test]
fn decimal_mode_covers_new_functions() {
    assert_eq!(
        ok(&["--to", "decimal", "--digits", "30", "--", r"\gamma"]),
        "0.577215664901532860606512090082"
    );
    assert_eq!(
        ok(&["--to", "decimal", "--digits", "30", "--", r"\arctan(1) \cdot 4"]),
        "3.141592653589793238462643383280"
    );
}

#[test]
fn complex_mode_cbrt_and_precise_parts() {
    assert!(ok(&["--to", "complex", "--", "cbrt(-8)"]).starts_with("-2 "));
    assert!(ok(&["--to", "complex", "--", "(-8)^{1/3}"]).starts_with("1 + 1.73205080756888i"));
    let g = ok(&["--to", "complex", "--", r"\Gamma(0.5+10i)"]);
    assert!(g.starts_with("0.000000337872437"), "{g}");
}
