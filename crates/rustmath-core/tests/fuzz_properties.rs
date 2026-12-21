//! Deterministic property tests on randomly generated expressions. The seed is fixed, so a
//! failure is always reproducible; nothing here may panic, hang or disagree with itself.

use std::collections::HashMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::{Duration, Instant};

use rustmath_core::{Expr, differentiate, eval, expr_to_latex, mathlist_to_expr, parse_auto, simplify, symbolic_integrate};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        (self.next() >> 33) % n
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn b(e: Expr) -> Box<Expr> {
    Box::new(e)
}

fn random_expr(r: &mut Rng, depth: u32) -> Expr {
    if depth == 0 || r.below(6) == 0 {
        return match r.below(5) {
            0 | 1 => Expr::Var("x".into()),
            2 => Expr::Var("y".into()),
            3 => Expr::Num(r.below(9) as f64 + 1.0),
            _ => Expr::Div(b(Expr::Num(r.below(5) as f64 + 1.0)), b(Expr::Num(r.below(4) as f64 + 2.0))),
        };
    }
    let mut sub = || random_expr(r, depth - 1);
    let (p, q) = (sub(), sub());
    match r.below(9) {
        0 | 1 => Expr::Add(b(p), b(q)),
        2 => Expr::Sub(b(p), b(q)),
        3 | 4 => Expr::Mul(b(p), b(q)),
        5 => Expr::Div(b(p), b(q)),
        6 => Expr::Pow(b(p), b(Expr::Num(r.below(4) as f64))),
        7 => Expr::Neg(b(p)),
        _ => {
            let f = ["sin", "cos", "exp", "ln", "sqrt", "arctan", "tanh"][r.below(7) as usize];
            Expr::Call(f.into(), b(p))
        }
    }
}

fn at(e: &Expr, x: f64, y: f64) -> Option<f64> {
    eval(e, &HashMap::from([("x".to_string(), x), ("y".to_string(), y)])).ok().filter(|v| v.is_finite() && v.abs() < 1e8)
}

/// Local conditioning: how much the value moves for a relative change of 1e-9 in the inputs.
fn sensitivity(e: &Expr, x: f64, y: f64) -> Option<f64> {
    let v = at(e, x, y)?;
    let w = at(e, x * (1.0 + 1e-9), y * (1.0 - 1e-9))?;
    Some((v - w).abs() * 1e3 + 1e-7 * (1.0 + v.abs()))
}

#[test]
fn simplification_and_latex_round_trip_preserve_values() {
    let mut r = Rng(0x5EED_0001);
    let mut compared = 0;
    for case in 0..4000 {
        let e = random_expr(&mut r, 4);
        let (x, y) = (0.2 + 2.0 * r.unit(), 0.2 + 2.0 * r.unit());
        let Some(v) = at(&e, x, y) else { continue };
        let Some(tol) = sensitivity(&e, x, y) else { continue };
        let latex = expr_to_latex(&e);
        let s = simplify(&e);
        let w = at(&s, x, y).unwrap_or_else(|| panic!("case {case}: simplify lost the value of {latex} at ({x}, {y}): {}", expr_to_latex(&s)));
        assert!((v - w).abs() <= tol, "case {case}: {latex} = {v} but simplified {} = {w} at ({x}, {y})", expr_to_latex(&s));
        let back = mathlist_to_expr(&parse_auto(&latex)).unwrap_or_else(|err| panic!("case {case}: {latex}: {err}"));
        let w = at(&back, x, y).unwrap_or(f64::NAN);
        assert!((v - w).abs() <= tol, "case {case}: {latex} = {v} but reads back as {w}");
        compared += 1;
    }
    assert!(compared > 2000, "{compared}");
}

#[test]
fn derivatives_match_finite_differences() {
    let mut r = Rng(0x5EED_0002);
    let mut compared = 0;
    for case in 0..3000 {
        let e = random_expr(&mut r, 4);
        let (x, y) = (0.3 + 1.5 * r.unit(), 0.3 + 1.5 * r.unit());
        let d = differentiate(&e, "x").unwrap_or_else(|err| panic!("case {case}: {}: {err}", expr_to_latex(&e)));
        let slope = |h: f64| Some((at(&e, x + h, y)? - at(&e, x - h, y)?) / (2.0 * h));
        // Richardson; only smooth, well-scaled points are compared
        let (Some(a), Some(c)) = (slope(1e-3), slope(5e-4)) else { continue };
        let fd = (4.0 * c - a) / 3.0;
        let noise = (a - c).abs() + 1e-6 * (1.0 + fd.abs() + at(&e, x, y).unwrap_or(0.0).abs());
        if noise > 1e-2 * (1.0 + fd.abs()) || fd.abs() > 1e5 {
            continue;
        }
        let Some(v) = at(&d, x, y) else { continue }; // boundary such as √0
        assert!((v - fd).abs() <= 5.0 * noise, "case {case}: d/dx {} = {v}, finite difference {fd} at ({x}, {y})", expr_to_latex(&e));
        compared += 1;
    }
    assert!(compared > 1500, "{compared}");
}

#[test]
fn antiderivatives_differentiate_back() {
    let mut r = Rng(0x5EED_0003);
    let mut solved = 0;
    let mut slowest = (Duration::ZERO, String::new());
    for case in 0..150 {
        let e = random_expr(&mut r, 2);
        let start = Instant::now();
        let result = symbolic_integrate(&e, "x");
        let took = start.elapsed();
        if took > slowest.0 {
            slowest = (took, expr_to_latex(&e));
        }
        let Ok(f) = result else { continue };
        let d = differentiate(&f, "x").unwrap();
        for (x, y) in [(0.7, 1.3), (1.4, 0.6)] {
            let (Some(want), Some(got)) = (at(&e, x, y), at(&d, x, y)) else { continue };
            assert!((want - got).abs() < 1e-6 * (1.0 + want.abs()), "case {case}: ∫ {} = {}: {got} != {want}", expr_to_latex(&e), expr_to_latex(&f));
            solved += 1;
        }
    }
    assert!(solved > 100, "{solved}");
    assert!(slowest.0 < Duration::from_secs(60), "{slowest:?}");
}

#[test]
fn arbitrary_text_never_panics() {
    let pieces = [
        r"\frac{", "}", "{", "x", "(", ")", "^", "_", r"\int", r"\sum_{n=1}", r"\sqrt[", "]", "1", ".", "+", "-", "*", "/", "|", "!", "=", ",", r"\lim",
        r"\to", r"\begin{pmatrix}", r"\end{pmatrix}", "&", r"\", "∫", "π", "é", "\u{1F600}", r"\left(", r"\right)", r"\operatorname{", "'", ";", ":=", " ", "0", "e", "∞",
    ];
    let mut r = Rng(0x5EED_0004);
    for _ in 0..20_000 {
        let n = 1 + r.below(12);
        let text: String = (0..n).map(|_| pieces[r.below(pieces.len() as u64) as usize]).collect();
        let outcome = catch_unwind(AssertUnwindSafe(|| {
            let list = parse_auto(&text);
            let _ = rustmath_core::to_latex(&list);
            let _ = rustmath_core::to_unicode_plain(&list);
            let _ = mathlist_to_expr(&list);
            let _ = rustmath_core::matrix_expr::evaluate_matrix_latex(&text);
        }));
        assert!(outcome.is_ok(), "panicked on {text:?}");
    }
}
