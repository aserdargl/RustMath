//! WP15: closed forms of definite integrals, infinite series and products.

use rustmath_core::calculus::closed_form::{closed_form, identify_constant};
use rustmath_core::{eval, mathlist_to_expr, parse_auto, symbolic_integrate, Expr};
use std::collections::HashMap;

fn expr(src: &str) -> Expr {
    mathlist_to_expr(&parse_auto(src)).unwrap_or_else(|e| panic!("{src}: {e}"))
}

fn closed(src: &str) -> String {
    closed_form(&expr(src)).unwrap_or_else(|| panic!("{src}: no closed form")).latex
}

#[test]
fn definite_integrals() {
    assert_eq!(closed(r"\int_0^\infty e^{-x^2}\,dx"), r"\frac{\sqrt{\pi}}{2}");
    assert_eq!(closed(r"\int_0^\infty \frac{\sin x}{x}\,dx"), r"\frac{\pi}{2}");
    assert_eq!(closed(r"\int_0^1 \ln x\,dx"), "-1");
    assert_eq!(closed(r"\int_0^{\pi/2} \ln(\sin x)\,dx"), r"-\frac{\pi \ln 2}{2}");
    assert_eq!(closed(r"\int_0^\infty \frac{x}{e^x-1}\,dx"), r"\frac{\pi^{2}}{6}");
    assert_eq!(closed(r"\int_0^1 \frac{\arctan x}{x}\,dx"), "G");
    assert_eq!(closed(r"\int_1^2 \frac{1}{x}\,dx"), r"\ln 2");
    assert_eq!(closed(r"\int_0^{1} \sqrt{1-x^2}\,dx"), r"\frac{\pi}{4}");
    assert_eq!(closed(r"\int_0^1 \frac{\ln x}{1-x}\,dx"), r"-\frac{\pi^{2}}{6}");
    // Sophomore's dream has no closed form in the table: nothing is invented.
    assert!(closed_form(&expr(r"\int_0^1 x^x\,dx")).is_none());
}

#[test]
fn infinite_series_and_products() {
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{1}{n^2}"), r"\frac{\pi^{2}}{6}");
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{1}{n^4}"), r"\frac{\pi^{4}}{90}");
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{1}{n^3}"), r"\zeta(3)");
    assert_eq!(closed(r"\sum_{n=0}^{\infty} \frac{(-1)^n}{2n+1}"), r"\frac{\pi}{4}");
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{(-1)^{n+1}}{n}"), r"\ln 2");
    assert_eq!(closed(r"\sum_{n=0}^{\infty} \frac{1}{n!}"), "e");
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{1}{n(n+1)}"), "1");
    assert_eq!(closed(r"\sum_{n=1}^{\infty} \frac{1}{n^2+1}"), r"-\frac{1}{2} + \frac{\pi\coth\pi}{2}");
    assert_eq!(closed(r"\prod_{n=1}^{\infty} \left(1-\frac{1}{4n^2}\right)"), r"\frac{2}{\pi}");
    let harmonic = eval(&expr(r"\sum_{n=1}^{\infty} \frac{1}{n}"), &HashMap::new());
    assert!(harmonic.unwrap_err().contains("ıraksak"));
}

#[test]
fn recognition_is_strict() {
    assert_eq!(identify_constant(std::f64::consts::PI / 3.0, 1e-12).as_deref(), Some(r"\frac{\pi}{3}"));
    assert_eq!(identify_constant(0.1234567891234, 1e-12), None);
}

#[test]
fn deep_integration_does_not_overflow_the_stack() {
    // Used to abort the process with a stack overflow on the 1 MiB main thread.
    assert!(symbolic_integrate(&expr(r"\frac{\ln x}{1-x}"), "x").is_ok());
    assert!(symbolic_integrate(&expr(r"\frac{\ln x}{1-x+e^x}"), "x").is_err());
}
