//! Inputs that once returned a wrong answer, or no answer where one can be computed.
use rustmath_core::{eval, eval_quantity_text, mathlist_to_expr, parse_auto, solve_equation_steps, Expr};
use std::collections::HashMap;

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

fn value(s: &str) -> Result<f64, String> {
    eval(&expr(s), &HashMap::new())
}

fn close(s: &str, want: f64) {
    let got = value(s).unwrap_or_else(|e| panic!("{s}: {e}"));
    assert!((got - want).abs() <= 1e-9 * (1.0 + want.abs()), "{s}: {got}, expected {want}");
}

fn solved(s: &str) -> String {
    solve_equation_steps(&expr(s), "x").unwrap().result_latex
}

#[test]
fn units_keep_their_words_inside_fractions_and_roots() {
    let si = |s: &str| eval_quantity_text(s, &HashMap::new()).unwrap_or_else(|e| panic!("{s}: {e}"));
    for (s, want, like) in [
        (r"\frac{12 kN}{300 mm^2}", 4e7, "1 Pa"),
        (r"\frac{300 mm^2}{2}", 1.5e-4, "1 m^2"),
        (r"\sqrt{9 mm^2}", 3e-3, "1 m"),
        (r"\frac{12 N}{3 cm^2}", 4e4, "1 Pa"),
        (r"\frac{8 m}{2 ms^2}", 4e6, "1 m/s^2"),
        (r"\frac{5 kg}{2 m s}", 2.5, "1 Pa*s"),
        (r"\frac{5 kg}{2 m s^2}", 2.5, "1 Pa"),
        (r"\frac{8 kNm}{2 cm^3}", 4e9, "1 Pa"),
        ("5 kg/(2 ms^2)", 2.5e6, "1 N/m"),
        ("5 kg/(2 m s)", 2.5, "1 Pa*s"),
    ] {
        let q = si(s);
        assert!((q.si_value - want).abs() <= 1e-12 * want, "{s}: {}", q.si_value);
        assert_eq!(q.dimension, si(like).dimension, "{s}");
    }
}

#[test]
fn small_and_large_constants_do_not_lose_the_roots() {
    for (s, x) in [
        ("e^{-x}=10^{-60}", 60.0 * 10f64.ln()),
        ("e^{-2x}=10^{-40}", 20.0 * 10f64.ln()),
        ("e^{x}=10^{60}", 60.0 * 10f64.ln()),
    ] {
        let text = solved(s);
        let got = value(text.trim_start_matches("x = ")).unwrap_or_else(|e| panic!("{text}: {e}"));
        assert!((got - x).abs() < 1e-9 * x, "{s}: {text}");
    }
    assert!(solved("e^{2x}-10^{20}e^x+1=0").contains("x_{2}"));
    assert_eq!(solved("e^x=-1"), r"\emptyset");
}

#[test]
fn oscillating_equations_report_what_was_searched() {
    let text = solved(r"\tan x = x");
    let list = text.split(r"\{").nth(1).unwrap().split(r"\right").next().unwrap();
    for root in list.split(r",\;") {
        assert!(root.trim().parse::<f64>().unwrap().abs() <= 100.0, "{root}");
    }
    assert!(solved(r"\sin(1/x)=0").contains("eksik olabilir"));
}

#[test]
fn bounded_radicands_are_integrable() {
    close(r"\int_0^\pi \sqrt{1+\cos^2 x} dx", 3.820_197_789_027_712);
    // Lemniscate constant: the same integral up to π/2 is half of it.
    close(r"\int_0^{\pi/2} \frac{1}{\sqrt{1+\sin^2 x}} dx", 1.311_028_777_146_059_9);
}

#[test]
fn oscillating_tails_converge_or_are_refused() {
    use std::f64::consts::{E, PI};
    close(r"\int_0^\infty \frac{\sin^2 x}{x^2} dx", PI / 2.0);
    close(r"\int_0^\infty \frac{\cos x}{1+x^2} dx", PI / (2.0 * E));
    close(r"\int_{-\infty}^\infty \frac{\cos x}{1+x^2} dx", PI / E);
    close(r"\int_0^\infty \frac{\sin x}{\sqrt{x}} dx", (PI / 2.0).sqrt());
    close(r"\int_0^\infty \frac{\sin^3 x}{x^3} dx", 3.0 * PI / 8.0);
    close(r"\int_0^{100} \sin^2(50x) dx", 50.0 - 10_000f64.sin() / 200.0);
    for s in [r"\int_0^\infty \cos x dx", r"\int_1^\infty \frac{\sin^2 x}{x} dx", r"\int_0^\infty x \sin x dx"] {
        assert!(value(s).is_err(), "{s}");
    }
}

#[test]
fn nested_integrals_finish() {
    close(r"\int_0^1\int_0^1\int_0^1 x y z dx dy dz", 0.125);
    close(r"\int_0^1\int_0^1 \frac{1}{1-x y} dx dy", std::f64::consts::PI.powi(2) / 6.0);
}

#[test]
fn a_false_equation_has_no_complex_value() {
    let none = HashMap::new();
    assert!(rustmath_core::eval_complex(&expr("2+2=5"), &none).is_err());
    assert!(rustmath_core::eval_complex(&expr("(1+i)^2=2i"), &none).is_ok());
    assert!((rustmath_core::eval_complex(&expr("z=3+4i"), &none).unwrap().abs() - 5.0).abs() < 1e-12);
}

#[test]
fn an_imaginary_coefficient_is_not_a_parameter() {
    let text = solve_equation_steps(&expr("z^2+(1+i)z+i=0"), "z").unwrap().result_latex;
    assert!(text.contains("= -1") && text.contains("= -i"), "{text}");
}

#[test]
fn worksheets_read_typed_units_alike() {
    for (input, want) in [(r"\frac{12 kN}{300 mm^2}", 4e7), (r"\frac{5 kg}{2 m s}", 2.5), ("5 kg/(2 m s)", 2.5)] {
        let mut sheet = rustmath_core::MathWorksheet::new("t");
        sheet.add_row("", input, None);
        sheet.recalculate();
        match &sheet.rows[0].value {
            rustmath_core::worksheet::WorksheetValue::Quantity(q) => {
                assert!((q.si_value - want).abs() < 1e-9 * want, "{input}: {}", q.si_value);
            }
            other => panic!("{input}: {other:?}"),
        }
    }
}

#[test]
fn narrow_exponential_peaks_are_not_stepped_over() {
    // Boundary layer: s = 1 - x turns it into e^{-kx}/(1 - x) = Σ m!/k^{m+1} up to rounding.
    for k in [1e3_f64, 1e5, 1e7] {
        let want = 1.0 / k + 1.0 / (k * k) + 2.0 / (k * k * k) + 6.0 / k.powi(4) + 24.0 / k.powi(5);
        let got = value(&format!(r"\int_0^{{0.5}} e^{{-{k} x}} \frac{{1}}{{1-x}} dx")).unwrap();
        assert!((got - want).abs() < 1e-9 * want, "{k}: {got}, expected {want}");
        let got = value(&format!(r"\int_{{0.5}}^1 e^{{-{k} (1-x)}} \frac{{1}}{{x}} dx")).unwrap();
        assert!((got - want).abs() < 1e-9 * want, "{k}: {got}, expected {want}");
    }
    let got = value(r"\int_0^1 \cos(x) e^{-10^{10} (x-0.3)^2} dx").unwrap();
    let want = 0.3f64.cos() * std::f64::consts::PI.sqrt() * 1e-5 * (-0.25e-10f64).exp();
    assert!((got - want).abs() < 1e-9 * want, "{got}, expected {want}");
}

#[test]
fn a_variable_does_not_change_a_measured_unit() {
    let mut scope = rustmath_core::evaluation_scope::Scope::default();
    for row in ["m = 3", "s = 2"] {
        assert!(scope.evaluate(row).3.is_empty());
    }
    for (input, want) in [
        (r"\frac{12 kN}{300 mm^2}", "40000000 Pa"),
        (r"\frac{300 mm^2}{2}", "1.5e-4 m^2"),
        (r"\frac{4 m s}{2}", "12"),
    ] {
        let (_, text, _, error, _) = scope.evaluate(input);
        assert_eq!((text.as_str(), error.as_str()), (want, ""), "{input}");
    }
    let mut sheet = rustmath_core::MathWorksheet::new("t");
    sheet.add_row("", "m = 3", None);
    sheet.add_row("", r"\frac{12 kN}{300 mm^2}", None);
    sheet.recalculate();
    assert!(sheet.rows[1].display_result.starts_with("40000000"), "{}", sheet.rows[1].display_result);
}
