use std::process::Command;

#[test]
fn help_and_three_outcomes() {
    let run = |args: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
            .args(args)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        String::from_utf8(output.stdout).unwrap() + &String::from_utf8(output.stderr).unwrap()
    };
    assert!(run(&["--help"]).contains("risch"));
    let elementary = run(&["--to", "risch", "--wrt", "u", "--", r"(2u^2+1)e^{u^2}"]);
    assert!(
        elementary.starts_with("Elementary:") && elementary.contains("+ C"),
        "{elementary}"
    );
    let proof = run(&["--to", "risch", "--", r"\frac{1}{\ln(x)}"]);
    assert!(
        proof.starts_with("NonElementary:") && proof.contains("Rothstein"),
        "{proof}"
    );
    let unknown = run(&["--to", "risch", "--", "sqrt(sin(x))"]);
    assert!(unknown.starts_with("Undecided:"), "{unknown}");
}
