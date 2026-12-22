use std::process::Command;
fn run(success: bool, args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_rustmath-cli"))
        .args(args)
        .output()
        .unwrap();
    assert_eq!(output.status.success(), success, "{args:?}: {output:?}");
    String::from_utf8(if success && args != ["--help"] {
        output.stdout
    } else {
        output.stderr
    })
    .unwrap()
    .trim()
    .to_string()
}
#[test]
fn repeatable_assumptions() {
    assert_eq!(
        run(
            true,
            &["--to", "logcombine", "--assume", "x>0", "ln(x)-ln(x)"]
        ),
        "0"
    );
    assert_eq!(
        run(true, &["--to", "logcombine", "ln(x)-ln(x)"])
            .matches("ln")
            .count(),
        2
    );
    let help = run(true, &["--help"]);
    for arg in ["logexpand", "logcombine", "--assume", "--at"] {
        assert!(help.contains(arg))
    }
    let out = run(
        true,
        &[
            "--to",
            "logcombine",
            "--assume",
            "x>0",
            "--assume",
            "y>=0",
            "--assume",
            "y!=0",
            "ln(x)-ln(y)",
        ],
    );
    assert!(
        out.contains("frac") && out.matches("ln").count() == 1,
        "{out}"
    );
    let out = run(
        true,
        &[
            "--to",
            "logexpand",
            "--assume",
            "x real",
            "--assume",
            "x!=0",
            "ln(x^2)",
        ],
    );
    assert!(out.contains('|') && out.contains('2'), "{out}");
    let out = run(
        true,
        &[
            "--to",
            "logcombine",
            "--assume",
            "n integer",
            "--assume",
            "x<0",
            "n*ln(-x)",
        ],
    );
    assert!(out.contains('^'), "{out}");
    run(false, &["--to", "logcombine", "--assume", "x>1", "ln(x)"]);
    run(
        false,
        &[
            "--to",
            "logcombine",
            "--assume",
            "x>0",
            "--assume",
            "x<0",
            "ln(x)",
        ],
    );
}
#[test]
fn exact_then_numerical() {
    let pair = ["--to", "ilaplace", "--at", "1"];
    let call = |src: &str| {
        run(true, &[pair.as_slice(), &[src]].concat())
            .parse::<f64>()
            .unwrap()
    };
    assert_eq!(call("1/s^2"), 1.);
    assert!((call("arctan(1/s)") - 1f64.sin()).abs() < 1e-10);
    assert!((call("ln(1+1/s^2)") - 2. * (1. - 1f64.cos())).abs() < 1e-10);
    assert!((call("1/(s cosh(sqrt(s)))") - 0.892022955555891).abs() < 1e-10);
    let square = "1/(s(1+e^{-s}))";
    let v = run(true, &["--to", "ilaplace", "--at", "1.25", square]);
    assert!(v.parse::<f64>().unwrap().abs() < 1e-10);
    assert!(run(false, &["--to", "ilaplace", "--at", "2", square]).contains("sıçrama"));
    assert!((call("1/(sqrt(s)+1)") - 0.13660600739194928).abs() < 1e-9);
    let hint = run(false, &["--to", "ilaplace", "1/(sqrt(s)+1)"]);
    assert!(hint.contains("--at"), "{hint}");
    run(false, &["--to", "ilaplace", "--at", "0", "1/s"]);
    run(false, &["--to", "ilaplace", "--at", "1", "1"]);
    let out = run(
        true,
        &[
            "--to",
            "ilaplace",
            "--at",
            "1",
            "--wrt",
            "p",
            "--to-var",
            "u",
            "--var",
            "a=1",
            "1/(sqrt(p)+a)",
        ],
    );
    assert!((out.parse::<f64>().unwrap() - 0.13660600739194928).abs() < 1e-9);
}
