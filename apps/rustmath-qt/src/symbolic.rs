//! CAS actions 25–40: equations with derivatives, integral transforms, closed forms,
//! matrix programs, sets and certified digits. Works on the LaTeX of the active row.

use std::collections::{BTreeSet, HashMap};

use rustmath_core::cas::collect_vars;
use rustmath_core::{expr_to_latex, mathlist_to_expr, parse_auto, Expr};

/// Title, result as LaTeX, details.
pub type Answer = (String, String, String);

pub fn handles(op_id: i32) -> bool {
    (25..=40).contains(&op_id)
}

/// `y' = y, y(0) = 1` → the equation and its conditions; commas inside brackets do not split.
fn parts(source: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut depth = 0i32;
    // The editor writes `y\left( 0 \right)`; conditions are read as `y(0)`.
    let mut source = source.replace("\\quad", " ").replace("\\,", " ");
    for bracket in ["(", ")", "[", "]"] {
        for size in ["\\left", "\\right"] {
            source = source.replace(&format!("{size}{bracket}"), bracket);
        }
    }
    for c in source.replace("( ", "(").replace(" )", ")").chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if depth == 0 && matches!(c, ',' | ';') {
            out.push(String::new());
        } else if let Some(last) = out.last_mut() {
            last.push(c);
        }
    }
    out.into_iter().map(|p| p.trim().to_string()).filter(|p| !p.is_empty()).collect()
}

/// The variable to transform: the chosen one if it occurs, else the usual one, else the only one.
fn pick_variable(expr: &Expr, chosen: &str, usual: &str) -> String {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    for constant in ["e", "pi", "π", "i"] {
        vars.remove(constant);
    }
    if vars.contains(chosen) {
        chosen.into()
    } else if vars.contains(usual) || vars.len() != 1 {
        usual.into()
    } else {
        vars.into_iter().next().unwrap_or_else(|| usual.into())
    }
}

fn bound(v: f64) -> String {
    if v == f64::INFINITY {
        "\\infty".into()
    } else if v == f64::NEG_INFINITY {
        "-\\infty".into()
    } else {
        v.to_string()
    }
}

/// `expr` has the worksheet's symbolic definitions applied; it is missing for rows that are
/// not one scalar expression (matrix programs, sets).
pub fn run(
    op_id: i32,
    source: &str,
    expr: Option<&Expr>,
    numbers: &HashMap<String, f64>,
    var: &str,
    point: f64,
    order: usize,
) -> Result<Answer, String> {
    let scalar = || expr.ok_or_else(|| "Sembolik ifade çözümlenemedi".to_string());
    let answer = |title: String, latex: String| Ok((title, latex, String::new()));
    match op_id {
        25 => {
            let e = scalar()?;
            let joined = rustmath_core::algebra::together(e).ok_or("Tek kesirde birleştirilemedi")?;
            answer("Tek Kesir".into(), expr_to_latex(&joined))
        }
        26 | 27 => {
            let parts = parts(source);
            let equation = parts.first().ok_or("Diferansiyel denklem girin (ör. y' = y, y(0) = 1)")?;
            let ast = parse_auto(equation);
            if matches!(&ast.nodes[..], [rustmath_core::Node::Matrix { .. }]) {
                let conditions: Vec<_> = parts[1..].iter().map(String::as_str).collect();
                let system = rustmath_core::ode::systems::LinearSystem::parse(equation, None, &conditions, numbers)?;
                let solved = if op_id == 26 {
                    system.solve(None, order)?
                } else {
                    system.series(Some(point), order)?
                };
                return Ok(("Diferansiyel Denklem Sistemi".into(), solved.to_latex(), solved.result.method));
            }
            let e = mathlist_to_expr(&ast)?;
            let (func, x) = rustmath_core::infer_ode_func_and_var(&ast, &e);
            let conditions = parts[1..]
                .iter()
                .map(|c| rustmath_core::parse_ic(c, Some(&func)).map(|(_, x0, k, v)| (x0, k, v)))
                .collect::<Result<Vec<_>, _>>()?;
            if op_id == 26 {
                let solved = rustmath_core::dsolve(&e, &func, &x, &conditions)?;
                Ok(("Diferansiyel Denklem".into(), solved.to_latex(), solved.method))
            } else {
                let solved = if conditions.is_empty() {
                    rustmath_core::ode::series::frobenius(&e, &func, &x, point, order)?
                } else {
                    rustmath_core::ode::series::taylor(&e, &func, &x, &conditions, order)?
                };
                Ok(("Seri Çözümü".into(), solved.to_latex().to_string(), solved.method))
            }
        }
        28 => {
            let parts = parts(source);
            let equation = parts.first().ok_or("Kısmi diferansiyel denklem girin (ör. u_t = u_{xx}, u(x,0) = \\sin(x))")?;
            let conditions: Vec<&str> = parts[1..].iter().map(String::as_str).collect();
            let solved = rustmath_core::pde::pdsolve(equation, &conditions)?;
            Ok(("Kısmi Diferansiyel Denklem".into(), solved.to_latex(), solved.method))
        }
        29..=34 => {
            let e = scalar()?;
            type Transform = fn(&Expr, &str, &str) -> Result<Expr, String>;
            let (title, usual, to, transform): (&str, &str, &str, Transform) = match op_id {
                29 => ("Laplace", "t", "s", rustmath_core::laplace),
                30 => ("Ters Laplace", "s", "t", rustmath_core::inverse_laplace),
                31 => ("Fourier", "t", "ω", rustmath_core::fourier),
                32 => ("Ters Fourier", "ω", "t", rustmath_core::inverse_fourier),
                33 => ("Z Dönüşümü", "n", "z", rustmath_core::z_transform),
                _ => ("Ters Z Dönüşümü", "z", "n", rustmath_core::inverse_z_transform),
            };
            let from = pick_variable(e, var, usual);
            answer(format!("{title} ({from} → {to})"), expr_to_latex(&transform(e, &from, to)?))
        }
        35 => {
            let e = scalar()?;
            let from = pick_variable(e, var, "x");
            let m = rustmath_core::transforms_mellin::mellin(e, &from, "s")?;
            let strip = format!("{} < \\operatorname{{Re}}\\left(s\\right) < {}", bound(m.strip.0), bound(m.strip.1));
            answer(format!("Mellin ({from} → s)"), format!("{},\\quad {strip}", expr_to_latex(&m.transform)))
        }
        36 => {
            let e = scalar()?;
            let from = pick_variable(e, var, "r");
            let h = rustmath_core::transforms_mellin::hankel(e, &from, "k", 0.0)?;
            answer(format!("Hankel (ν = 0, {from} → k)"), expr_to_latex(&h))
        }
        37 => match rustmath_core::calculus::closed_form::closed_form(scalar()?) {
            Some(form) => {
                let note = if form.recognised { "Sayısal tanıma (1e-12 göreli doğruluk)" } else { "Kesin sonuç" };
                Ok(("Kapalı Form".into(), form.latex, format!("{note} | ≈ {}", form.value)))
            }
            None => Err("Kapalı form bulunamadı".into()),
        },
        38 => {
            let value = rustmath_core::matrix_expr::evaluate_matrix_program(source, numbers)?;
            answer("Matris İşlemi".into(), value.to_latex())
        }
        39 => answer("Küme".into(), rustmath_core::sets::evaluate_set_latex(source)?),
        40 => {
            let numbers = numbers.iter().map(|(k, v)| (k.clone(), v.to_string())).collect();
            let digits = rustmath_core::precision::evaluate_decimal_certified(source, &numbers, 30, rustmath_core::Rounding::HalfAway)?;
            answer("30 Basamak (sertifikalı)".into(), digits)
        }
        _ => Err("Bilinmeyen işlem".into()),
    }
}
