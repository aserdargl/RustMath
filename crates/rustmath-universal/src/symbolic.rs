//! Exact algebraic commands for the universal solver.
use super::*;
mod advanced;
mod algebraic;
mod projection;
mod sparse;
mod cad;
mod expansions;
pub(super) use expansions::weighted_limit;
mod elliptic;
use Task::*;
pub use algebraic::RealAlgebraic;
pub(super) use elliptic::legendre;
use rm::{
    Rational as R,
    poly::{MultiPoly as M, UniPoly as P},
};

pub(super) fn handles(t: Task) -> bool {
    matches!(
        t,
        Algebra | F4 | F5 | Groebner | Eliminate | RootOf | Asymptotic | Cad | Continuation
    )
}
fn syntax() -> Fault {
    fail(Reason::Syntax, "Sembolik işlem argümanları geçersiz")
}
fn limit() -> Fault {
    fail(
        Reason::ResourceLimit,
        "Kesin aritmetik veya derece sınırı aşıldı",
    )
}
fn variable(v: &str) -> Run {
    if v.chars().count() != 1 || !v.starts_with(char::is_alphabetic) || matches!(v, "e" | "π" | "i")
    {
        return Err(syntax());
    }
    rm::evaluation_scope::check_variable_binding(v).map_err(|_| syntax())
}
fn inexact_literals(s: &str) -> bool {
    s.contains('.')
        || s.split(|c: char| !c.is_ascii_digit()).any(|v| v.len() > 15)
        || s.as_bytes()
            .windows(2)
            .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
}
fn exact_input(s: &str) -> Run<Expr> {
    if inexact_literals(s) {
        return Err(fail(
            Reason::UnsupportedForm,
            "Tam sayı veya kesir katsayıları kullanın",
        ));
    }
    parse(s)
}
fn polynomial(s: &str, v: &str) -> Run<P> {
    variable(v)?;
    let p = exact::univariate(&exact_input(s)?, v)
        .ok_or_else(|| missing("Tek değişkenli rasyonel polinom gerekli".into()))?;
    if p.degree() > 32 {
        return Err(limit());
    }
    Ok(p)
}
fn basis(args: &[&str], a: &mut Answer) -> Run {
    let [system, vars @ ..] = args else {
        return Err(syntax());
    };
    if !(1..=6).contains(&vars.len())
        || (a.task == Eliminate && vars.len() < 2)
        || system.split(';').count() > 12
    {
        return Err(syntax());
    }
    for &v in vars {
        variable(v)?;
    }
    if vars.iter().collect::<BTreeSet<_>>().len() != vars.len() {
        return Err(syntax());
    }
    let polys = system
        .split(';')
        .map(|s| {
            let e = match exact_input(s.trim())? {
                Expr::Equation(l, r) => Expr::Sub(l, r),
                e => e,
            };
            if names(&e).iter().any(|v| !vars.contains(&v.as_str())) {
                return Err(syntax());
            }
            let p = M::from_expr(&e).ok_or_else(syntax)?;
            if p.terms.len() > 128
                || p.terms
                    .keys()
                    .any(|m| m.values().copied().map(u64::from).sum::<u64>() > 16)
            {
                return Err(limit());
            }
            Ok(p)
        })
        .collect::<Run<Vec<_>>>()?;
    a.variables = vars.iter().map(|x| x.to_string()).collect();
    let mut basis = if matches!(a.task, F4 | F5) {
        let result = sparse::basis(&polys, &a.variables, a.task == F5).ok_or_else(limit)?;
        a.step(format!("{:?} sparse reduction", a.task));
        result
    } else {
        rm::groebner_basis(&polys, &a.variables).ok_or_else(limit)?
    };
    a.step("Lex Gröbner tabanı ve her üretecin sıfır kalanı");
    if a.task == Eliminate {
        basis.retain(|p| p.terms.keys().all(|m| !m.contains_key(vars[0])));
        a.step(format!("{} değişkenini eleme", vars[0]));
    }
    let display: Vec<_> = basis.iter().map(|p| tex(&p.to_expr())).collect();
    a.components = display.iter().map(|t| vec![t.clone()]).collect();
    a.success(format!("{{{}}}", display.join(", ")), Evidence::Exact);
    Ok(())
}

pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    match q.task {
        Algebra => advanced::command(&args, a),
        F4 | F5 | Groebner | Eliminate => basis(&args, a),
        RootOf => algebraic::command(&args, a),
        Asymptotic => expansions::series(&args, a),
        Cad => cad::solve(&args, a),
        Continuation => continuation(&args, a),
        _ => Err(syntax()),
    }
}

fn continuation(args: &[&str], a: &mut Answer) -> Run {
    let (path, power) = match args {
        ["ln" | "log", path] => (*path, None),
        ["sqrt", path] => (*path, Some(0.5)),
        ["pow", path, p] => (
            *path,
            Some(
                rm::eval_exact_rational(&exact_input(p)?, &HashMap::new())
                    .ok_or_else(syntax)?
                    .to_f64(),
            ),
        ),
        _ => return Err(syntax()),
    };
    let real = |s: &str| s.trim().parse::<f64>().map_err(|_| syntax());
    let points = path
        .split(';')
        .map(|p| {
            let (x, y) = p.split_once(':').ok_or_else(syntax)?;
            Ok(rm::Complex::new(real(x)?, real(y)?))
        })
        .collect::<Run<Vec<_>>>()?;
    let branch = rm::complex::continue_log(&points).map_err(|s| fail(Reason::Domain, s))?;
    let z = match power {
        Some(p) => branch.power(p).ok_or_else(limit)?,
        None => branch.value,
    };
    a.domain = Domain::Complex;
    a.step("Negatif gerçek eksen geçişleriyle sürekli argüman takibi");
    a.components = vec![vec![
        z.re.to_string(),
        z.im.to_string(),
        branch.sheet.to_string(),
    ]];
    a.success(format!("{} {:+}i", z.re, z.im), Evidence::Numeric);
    Ok(())
}
