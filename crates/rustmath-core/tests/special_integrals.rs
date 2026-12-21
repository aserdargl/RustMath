use rustmath_core::cas::{Expr, eval, expr_to_latex, mathlist_to_expr};
use rustmath_core::complex::eval_complex;
use rustmath_core::transforms_mellin::{hankel, mellin};
use rustmath_core::{differentiate, parse_auto, symbolic_integrate};
use std::collections::HashMap;

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn at(e: &Expr, v: &str, x: f64) -> f64 {
    eval(e, &HashMap::from([(v.to_string(), x)])).unwrap()
}
fn close(a: f64, b: f64, what: &str) {
    assert!((a - b).abs() < 1e-11 * (1.0 + b.abs()), "{what}: {a} != {b}");
}

#[test]
fn reference_values() {
    // scipy.special ellipkinc / ellipeinc / ellipj / spence
    for (src, want) in [
        ("sn(0.8, 0.4)", 0.6962608593364514),
        ("cn(3.3, 0.9)", -0.2438632528706906),
        ("dn(-1.2, 0.1)", 0.9563577719410046),
        ("polylog(2, -3.5)", -2.1620967990779754),
        ("\\operatorname{Ti2}(1)", 0.915_965_594_177_219),
        ("\\operatorname{Cl2}(\\pi/2)", 0.915_965_594_177_219),
        ("\\operatorname{EllipticF}(\\pi/2, 1/2)", 1.854_074_677_301_372),
        ("\\operatorname{EllipticE}(\\pi/2, 1/2)", 1.350_643_881_047_675_5),
    ] {
        close(eval(&expr(src), &HashMap::new()).unwrap(), want, src);
    }
    let env = HashMap::new();
    assert!(eval(&expr("\\operatorname{EllipticF}(2, 1.5)"), &env).is_err());
}

#[test]
fn derivative_in_the_parameter() {
    for f in ["EllipticF(0.9, x)", "EllipticE(0.9, x)", "EllipticF(x^2, x)"] {
        let (e, h) = (expr(f), 1e-5);
        let slope = (at(&e, "x", 0.4 + h) - at(&e, "x", 0.4 - h)) / (2.0 * h);
        assert!((at(&differentiate(&e, "x").unwrap(), "x", 0.4) - slope).abs() < 1e-8, "{f}");
    }
}

#[test]
fn antiderivatives() {
    for (f, x) in [
        (r"\frac{\ln(1-x)}{x}", 0.4),
        (r"\frac{\ln x}{x+2}", 1.4),
        (r"\frac{\ln(2x-3)}{x+1}", 3.0),
        (r"\frac{x}{e^{2x}+1}", -0.6),
        (r"\frac{\arctan x}{x}", 2.0),
        (r"\ln(\sin x)", 2.0),
        (r"x\cot x", 2.0),
        (r"\frac{1}{\sqrt{x^4+5x^2+4}}", -1.5),
        (r"\frac{1}{\sqrt{1-x^3}}", -2.0),
        (r"\sqrt{1+x^4}", 1.3),
        (r"\sqrt{\sin x}", 1.0),
        (r"\frac{1}{\sqrt{2+\cos x}}", 2.5),
    ] {
        let f = expr(f);
        let big = symbolic_integrate(&f, "x").unwrap_or_else(|e| panic!("{e}"));
        let back = expr(&expr_to_latex(&big));
        close(at(&differentiate(&back, "x").unwrap(), "x", x), at(&f, "x", x), &expr_to_latex(&big));
    }
}

#[test]
fn mellin_and_hankel() {
    let m = mellin(&expr("e^{-2x}"), "x", "s").unwrap();
    close(at(&m.transform, "s", 3.0), 0.25, "Γ(3)/2³");
    assert_eq!(m.strip, (0.0, f64::INFINITY));
    let m = mellin(&expr(r"\frac{x}{(1+3x^2)^2}"), "x", "s").unwrap();
    assert_eq!(m.strip, (-1.0, 3.0));
    // sin needs −1 < Re s < 1, cosh does not converge anywhere
    assert!(mellin(&expr(r"\cosh x"), "x", "s").is_err());
    // disjoint strips
    assert!(mellin(&expr(r"x^3\arctan(x)+e^{-x}"), "x", "s").is_err());
    let h = hankel(&expr("e^{-2r}"), "r", "k", 0.0).unwrap();
    close(at(&h, "k", 1.5), 2.0 / 6.25f64.powf(1.5), "e^{-2r}");
    let h = hankel(&expr("r^2 e^{-3r^2}"), "r", "k", 0.0).unwrap();
    close(at(&h, "k", 0.0), 1.0 / 18.0, "∫ r³ e^{-3r²}");
}

#[test]
fn contours() {
    let none = HashMap::new();
    for (src, re, im) in [
        (r"\oint_{0\to 2\to 2+2i\to 2i\to 0} \frac{1}{z-1-i} dz", 0.0, std::f64::consts::TAU),
        (r"\oint_{0\to 1+i} z^2 dz", -2.0 / 3.0, 2.0 / 3.0),
        (r"\oint_{z=2e^{it}, 0\le t\le \pi} \frac{1}{z} dz", 0.0, std::f64::consts::PI),
        (r"\oint_{z=3\cos t+i\sin t, 0\le t\le 2\pi} \frac{e^z}{z} dz", 0.0, std::f64::consts::TAU),
    ] {
        let v = eval_complex(&expr(src), &none).unwrap();
        close(v.re, re, src);
        close(v.im, im, src);
    }
    // the path runs through the pole
    assert!(mathlist_to_expr(&parse_auto(r"\oint_{0\to 2} \frac{1}{z-1} dz")).is_err());
}
