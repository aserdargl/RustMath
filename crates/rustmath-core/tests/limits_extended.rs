use rustmath_core::cas::{eval, mathlist_to_expr};
use rustmath_core::parse_auto;
use std::collections::HashMap;

fn value(src: &str) -> Result<f64, String> {
    eval(&mathlist_to_expr(&parse_auto(src))?, &HashMap::new())
}

fn close(src: &str, want: f64) {
    let got = value(src).unwrap_or_else(|e| panic!("{src}: {e}"));
    assert!((got - want).abs() < 1e-12 * (1.0 + want.abs()), "{src}: {got} != {want}");
}

#[test]
fn series_limits_survive_cancellation() {
    for (f, want) in [
        ("0/t^2", 0.0),
        (r"\frac{1-\cos(t^5)}{t^{10}}", 0.5),
        (r"\frac{t^2-\sin(t^2)}{t^6}", 1.0 / 6.0),
        (r"\frac{\tan t-\sin t}{t^3}", 0.5),
        (r"\frac{\arctan t-t}{t^3}", -1.0 / 3.0),
        (r"\frac{\sqrt{1+t}-1-t/2}{t^2}", -0.125),
        (r"\frac{e^{\sin t}-e^{t}}{t^3}", -1.0 / 6.0),
    ] {
        close(&format!(r"\lim_{{t\to 0}} {f}"), want);
        close(&format!(r"\lim_{{t\to 0^+}} {f}"), want);
    }
}

#[test]
fn multivariable_limits_that_exist() {
    for (at, f, want) in [
        ("0,0", r"\frac{x^2 y}{x^2+y^2}", 0.0),
        ("0,0", r"\frac{x^3+y^3}{x^2+y^2}", 0.0),
        ("0,0", r"\frac{\sin(x^2+y^2)}{x^2+y^2}", 1.0),
        ("0,0", r"\frac{1-\cos(x y)}{x^2 y^2}", 0.5),
        ("0,0", r"(x^2+y^2)\ln(x^2+y^2)", 0.0),
        ("0,0", r"x\sin(\frac{1}{y})", 0.0),
        ("1,2", r"\frac{x+y}{x y}", 1.5),
        ("1,1", r"\frac{x^2-y^2}{x-y}", 2.0),
    ] {
        close(&format!(r"\lim_{{(x,y)\to({at})}} {f}"), want);
    }
    close(r"\lim_{(x,y,z)\to(0,0,0)} \frac{x y z}{x^2+y^2+z^2}", 0.0);
}

#[test]
fn multivariable_limits_that_do_not_exist() {
    for f in [r"\frac{x y}{x^2+y^2}", r"\frac{x^2 y}{x^4+y^2}", r"\frac{x y^2}{x^2+y^4}"] {
        let e = value(&format!(r"\lim_{{(x,y)\to(0,0)}} {f}")).unwrap_err();
        assert!(e.contains("mevcut değil"), "{f}: {e}");
    }
    // Every tested path gives 0, but the limit does not exist: never report 0.
    for f in [r"\frac{x^8 y}{x^{16}+y^2}", r"\frac{x^2 y}{x-y}"] {
        assert!(value(&format!(r"\lim_{{(x,y)\to(0,0)}} {f}")).is_err(), "{f}");
    }
    assert!(value(r"\lim_{(x,y)\to(0,0)} \frac{1}{x^2+y^2}").unwrap_err().contains('∞'));
}
