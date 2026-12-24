//! Nonlinear oscillators solved by Jacobi elliptic functions:
//! `y'' = a y³ + b y` (Duffing without forcing) and the pendulum `y'' = −w² sin y`.

use std::collections::HashMap;

use super::{OdeSolution, has_var, nice_f64_to_expr as num, verify_explicit_solution};
use crate::calculus::substitute;
use crate::cas::{Expr, canonical_deriv_var, differentiate, eval, simplify};
use crate::elliptic::elliptic_f;

fn var(v: &str) -> Expr {
    Expr::Var(v.into())
}
fn mul(a: Expr, b: Expr) -> Expr {
    simplify(&Expr::Mul(Box::new(a), Box::new(b)))
}
fn add(a: Expr, b: Expr) -> Expr {
    simplify(&Expr::Add(Box::new(a), Box::new(b)))
}
fn div(a: Expr, b: Expr) -> Expr {
    simplify(&Expr::Div(Box::new(a), Box::new(b)))
}
fn sqrt(a: Expr) -> Expr {
    simplify(&Expr::Call("sqrt".into(), Box::new(simplify(&a))))
}
fn sq(a: &Expr) -> Expr {
    Expr::Pow(Box::new(a.clone()), Box::new(num(2.0)))
}
fn jacobi(f: &str, u: &Expr, m: &Expr) -> Expr {
    Expr::CallMulti(f.into(), vec![u.clone(), m.clone()])
}

/// One-parameter family shapes for `y'' = a y³ + b y`; `c` is the free amplitude.
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Cn,
    InverseCn,
    Tangent,
}

fn cubic(shape: Shape, a: f64, b: f64, c: &Expr, phase: &dyn Fn(Expr) -> Expr) -> Expr {
    if b == 0.0 {
        // m = 1/2 exactly and ω is proportional to c (its sign does not matter)
        let half = num(0.5);
        let w = |k: f64| phase(mul(sqrt(num(k)), c.clone()));
        return match shape {
            Shape::Cn => mul(c.clone(), jacobi("cn", &w(-a), &half)),
            Shape::InverseCn => Expr::Div(Box::new(c.clone()), Box::new(jacobi("cn", &w(a), &half))),
            Shape::Tangent => {
                let u = w(2.0 * a);
                Expr::Div(
                    Box::new(mul(c.clone(), jacobi("sn", &u, &half))),
                    Box::new(Expr::Add(Box::new(num(1.0)), Box::new(jacobi("cn", &u, &half)))),
                )
            }
        };
    }
    let ac2 = mul(num(a), sq(c));
    match shape {
        // y = c cn(ωx + C₂ | m), ω² = −a c² − b, m = −a c²/(2ω²)
        Shape::Cn => {
            let w2 = add(mul(num(-1.0), ac2.clone()), num(-b));
            let m = div(mul(num(-0.5), ac2), w2.clone());
            mul(c.clone(), jacobi("cn", &phase(sqrt(w2)), &m))
        }
        // y = c / cn(ωx + C₂ | m), ω² = a c² + b, m = 1 − a c²/(2ω²)
        Shape::InverseCn => {
            let w2 = add(ac2.clone(), num(b));
            let m = add(num(1.0), mul(num(-0.5), div(ac2, w2.clone())));
            Expr::Div(Box::new(c.clone()), Box::new(jacobi("cn", &phase(sqrt(w2)), &m)))
        }
        // y = c sn/(1 + cn), ω² = 2 a c², m = 1/2 − b/ω²
        Shape::Tangent => {
            let w2 = mul(num(2.0), ac2);
            let m = add(num(0.5), mul(num(-b), div(num(1.0), w2.clone())));
            let u = phase(sqrt(w2));
            Expr::Div(
                Box::new(mul(c.clone(), jacobi("sn", &u, &m))),
                Box::new(Expr::Add(Box::new(num(1.0)), Box::new(jacobi("cn", &u, &m)))),
            )
        }
    }
}

fn accept(residual: &Expr, y: Expr, func: &str, x: &str, constants: &[&str], ics: &[(f64, usize, f64)], method: &str) -> Option<OdeSolution> {
    let constants: Vec<String> = constants.iter().map(|c| c.to_string()).collect();
    verify_explicit_solution(residual, &y, func, x, 2, &constants, ics).then(|| OdeSolution {
        solution: Expr::Equation(Box::new(var(func)), Box::new(y)),
        method: method.into(),
        constants,
        is_implicit: false, alternatives: Vec::new(),
    })
}

pub(super) fn try_oscillator(residual: &Expr, func: &str, x: &str, ics: &[(f64, usize, f64)]) -> Option<OdeSolution> {
    // y'' = G(y): coefficient of y'' constant, no x, no y'
    let (y0, y1, y2) = (canonical_deriv_var(func, 0), canonical_deriv_var(func, 1), canonical_deriv_var(func, 2));
    if has_var(residual, x) || has_var(residual, &y1) {
        return None;
    }
    let lead = eval(&simplify(&differentiate(residual, &y2).ok()?), &HashMap::new()).ok().filter(|v| *v != 0.0)?;
    let g = simplify(&Expr::Div(Box::new(substitute(residual, &y2, &num(0.0))), Box::new(num(-lead))));
    let at = |y: f64| eval(&g, &HashMap::from([(y0.clone(), y), (func.to_string(), y)])).ok();
    // initial data (x0, y0, v)
    let start = match ics {
        [] => None,
        [(p, 0, y), (q, 1, v)] | [(q, 1, v), (p, 0, y)] if p == q => Some((*p, *y, *v)),
        _ => return None,
    };
    let samples = [0.31, -0.7, 1.3, 2.1];
    // pendulum
    if let Some(w2) = at(std::f64::consts::FRAC_PI_2).map(|v| -v).filter(|v| *v > 0.0)
        && samples.iter().all(|&s| at(s).is_some_and(|v| (v + w2 * s.sin()).abs() < 1e-10 * (1.0 + w2)))
    {
        return pendulum(residual, func, x, w2, start, ics);
    }
    let a = (at(2.0)? - 2.0 * at(1.0)?) / 6.0;
    let b = at(1.0)? - a;
    if a.abs() < 1e-12 || !samples.iter().all(|&s| at(s).is_some_and(|v| (v - a * s * s * s - b * s).abs() < 1e-9 * (1.0 + v.abs()))) {
        return None;
    }
    let method = "Jacobi eliptik fonksiyonları (y'' = a·y³ + b·y)";
    let Some((x0, y0, v)) = start else {
        let shape = if a < 0.0 { Shape::Cn } else { Shape::InverseCn };
        let phase = |w: Expr| Expr::Add(Box::new(mul(w, var(x))), Box::new(var("C2")));
        return accept(residual, cubic(shape, a, b, &var("C1"), &phase), func, x, &["C1", "C2"], ics, method);
    };
    // y'² = D + b y² + (a/2) y⁴
    let d = v * v - b * y0 * y0 - a / 2.0 * y0.powi(4);
    let scale = v * v + (b * y0 * y0).abs() + (a / 2.0 * y0.powi(4)).abs();
    if scale == 0.0 {
        return None;
    }
    if d.abs() < 1e-13 * scale && b == 0.0 && a > 0.0 {
        // separatrix y = ±√(2/a)/(x − x*)
        let k = num((2.0 / a).sqrt() * -(v * y0).signum() * y0.signum());
        let shift = eval(&k, &HashMap::new()).ok()? / y0;
        let y = Expr::Div(Box::new(k), Box::new(add(var(x), num(shift - x0))));
        return accept(residual, y, func, x, &[], ics, method);
    }
    let shape = if a < 0.0 { Shape::Cn } else if d > 0.0 { Shape::Tangent } else { Shape::InverseCn };
    // the turning point (or, for Tangent, the scale) and the phase
    let turning = || -> Option<f64> {
        let disc = b * b - 2.0 * a * d;
        let roots = [(-b - disc.sqrt()) / a, (-b + disc.sqrt()) / a];
        let ok = |r: &f64| *r > 0.0 && if a < 0.0 { *r >= y0 * y0 * (1.0 - 1e-12) } else { *r <= y0 * y0 * (1.0 + 1e-12) };
        roots.into_iter().filter(ok).map(f64::sqrt).next()
    };
    let (c, w2, m, psi) = match shape {
        Shape::Cn => {
            let c = turning()? * if y0 < 0.0 { -1.0 } else { 1.0 };
            let w2 = -a * c * c - b;
            (c, w2, -a * c * c / (2.0 * w2), (y0 / c).clamp(-1.0, 1.0).acos())
        }
        Shape::InverseCn => {
            let c = turning()? * y0.signum();
            let w2 = a * c * c + b;
            (c, w2, 1.0 - a * c * c / (2.0 * w2), (c / y0).clamp(-1.0, 1.0).acos())
        }
        Shape::Tangent => {
            let c = (2.0 * d / a).powf(0.25) * if v < 0.0 { -1.0 } else { 1.0 };
            let w2 = 2.0 * a * c * c;
            (c, w2, 0.5 - b / w2, 2.0 * (y0 / c).atan())
        }
    };
    if w2 <= 0.0 {
        return None;
    }
    let mut u0 = elliptic_f(psi, m).ok()?;
    match shape {
        Shape::Cn if v * c > 0.0 => u0 = -u0,
        Shape::InverseCn if v * c < 0.0 => u0 = -u0,
        _ => {}
    }
    let phase = |w: Expr| {
        let shift = add(var(x), num(-x0));
        if u0.abs() < 1e-14 { mul(w, shift) } else { Expr::Add(Box::new(mul(w, shift)), Box::new(num(u0))) }
    };
    accept(residual, cubic(shape, a, b, &num(c), &phase), func, x, &[], ics, method)
}

/// `y = 2 arcsin(k sn(w x + C₂ | k²))` for oscillation, and rotation when `|k| > 1`.
fn pendulum(residual: &Expr, func: &str, x: &str, w2: f64, start: Option<(f64, f64, f64)>, ics: &[(f64, usize, f64)]) -> Option<OdeSolution> {
    let method = "Sarkaç denklemi (Jacobi eliptik fonksiyonları)";
    let w = sqrt(num(w2));
    let build = |k: Expr, phase: Expr| {
        let m = simplify(&sq(&k));
        mul(num(2.0), Expr::Call("arcsin".into(), Box::new(mul(k, jacobi("sn", &phase, &m)))))
    };
    let Some((x0, y0, v)) = start else {
        let phase = Expr::Add(Box::new(mul(w, var(x))), Box::new(var("C2")));
        return accept(residual, build(var("C1"), phase), func, x, &["C1", "C2"], ics, method);
    };
    if y0.abs() > std::f64::consts::PI {
        return None;
    }
    // k² = v²/(4w²) + sin²(y/2)
    let k2 = v * v / (4.0 * w2) + (y0 / 2.0).sin().powi(2);
    if k2 >= 1.0 || k2 == 0.0 {
        return None;
    }
    let k = k2.sqrt();
    let mut u0 = elliptic_f(((y0 / 2.0).sin() / k).clamp(-1.0, 1.0).asin(), k2).ok()?;
    if v < 0.0 {
        u0 = 2.0 * crate::special::elliptic_k(k2).ok()? - u0;
    }
    let shift = mul(w, add(var(x), num(-x0)));
    let phase = if u0.abs() < 1e-14 { shift } else { Expr::Add(Box::new(shift), Box::new(num(u0))) };
    accept(residual, build(num(k), phase), func, x, &[], ics, method)
}
