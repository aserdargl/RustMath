//! Input that used to crash or hang the program must end with a result or an error.

use std::collections::HashMap;
use std::time::{Duration, Instant};

use rustmath_core::stats::{binomial_cdf, poisson_cdf};
use rustmath_core::{TargetLang, eval, expand_latex_macros, generate_code, mathlist_to_expr, parse_auto, parse_latex};

/// Debug builds use far larger stack frames than the release build the limits are set for.
fn with_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new().stack_size(32 << 20).spawn(test).unwrap().join().unwrap();
}

fn value(source: &str) -> Result<f64, String> {
    eval(&mathlist_to_expr(&parse_auto(source))?, &HashMap::from([("x".to_string(), 1.0)]))
}

#[test]
fn long_sums_work_up_to_the_limit_and_then_report_an_error() {
    with_stack(|| {
        assert_eq!(value(&vec!["x"; 300].join("+")), Ok(300.0));
        for source in [
            vec!["x"; 50_000].join("+"),
            vec!["x"; 50_000].join("*"),
            format!("x{}", "!".repeat(50_000)),
            format!(r"\,{}x", "-".repeat(50_000)),
        ] {
            assert!(value(&source).unwrap_err().contains("çok uzun"));
        }
    });
}

#[test]
fn nested_commands_without_braces_do_not_overflow() {
    with_stack(|| {
        assert!(value(&r"\frac".repeat(50_000)).is_err());
        assert!(value(&r"\sqrt".repeat(50_000)).is_err());
    });
}

#[test]
fn unclosed_brackets_do_not_double_the_work() {
    with_stack(|| {
        let start = Instant::now();
        for open in ["(", "["] {
            assert!(value(&format!(r"\alpha{}x", open.repeat(60))).is_err());
        }
        assert!(start.elapsed() < Duration::from_secs(10));
        assert_eq!(value(r"\left(2\cdot((x+1))\right)"), Ok(4.0));
    });
}

#[test]
fn nested_powers_and_calls_translate_in_linear_time() {
    with_stack(|| {
        let start = Instant::now();
        let power = parse_auto(&vec!["x"; 60].join("^"));
        let call = parse_auto(&format!("{}x{}", "sin(".repeat(60), ")".repeat(60)));
        for lang in [TargetLang::Rust, TargetLang::Cpp, TargetLang::JavaScript, TargetLang::PythonNumpy, TargetLang::Matlab] {
            assert!(generate_code(&power, lang).len() < 5_000);
            assert!(generate_code(&call, lang).len() < 5_000);
        }
        assert!(start.elapsed() < Duration::from_secs(10));
    });
}

#[test]
fn macro_expansion_is_bounded() {
    let bomb = format!(r"\newcommand{{\a}}[1]{{{}}}\a{{\a{{\a{{\a{{x}}}}}}}}", "#1".repeat(300));
    assert!(expand_latex_macros(&bomb).len() <= 1 << 20);
    let _ = parse_latex(&bomb);
    assert_eq!(expand_latex_macros(r"\newcommand{\sq}[1]{#1^2}\sq{x}"), "x^2");
}

#[test]
fn clamp_with_reversed_limits_is_an_error() {
    assert_eq!(value("clamp(5, 0, 3)"), Ok(3.0));
    assert!(value("clamp(5, 3, 0)").is_err());
}

#[test]
fn cumulative_probabilities_stay_fast_and_accurate_for_large_counts() {
    let start = Instant::now();
    let close = |a: f64, b: f64, tolerance: f64| assert!((a - b).abs() < tolerance, "{a} != {b}");
    // Around the hand-over from direct summation the two methods must agree.
    close(binomial_cdf(9_999, 20_000, 0.5) + 0.5 * rustmath_core::stats::binomial_pmf(10_000, 20_000, 0.5), 0.5, 1e-9);
    close(binomial_cdf(10_000, 20_000, 0.5) - binomial_cdf(9_999, 20_000, 0.5), rustmath_core::stats::binomial_pmf(10_000, 20_000, 0.5), 1e-9);
    close(poisson_cdf(10_000, 10_000.0) - poisson_cdf(9_999, 10_000.0), rustmath_core::stats::poisson_pmf(10_000, 10_000.0), 1e-9);
    assert_eq!(poisson_cdf(u64::MAX, 2.0), 1.0);
    assert_eq!(binomial_cdf(u64::MAX, u64::MAX, 0.5), 1.0);
    close(poisson_cdf(1_000_000_000_000_000, 1e15), 0.5, 1e-6);
    close(binomial_cdf(500_000_000_000, 1_000_000_000_000, 0.5), 0.5, 1e-5);
    assert!(start.elapsed() < Duration::from_secs(20));
}
