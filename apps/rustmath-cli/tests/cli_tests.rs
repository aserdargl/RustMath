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
