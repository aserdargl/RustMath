//! Initial and boundary value problems for the universal text/JSON interface.
use super::*;
use Task::*;
use rm::{Rational as R, poly::MultiPoly};

fn syntax() -> Fault {
    fail(Reason::Syntax, "Fizik komutunun argümanlarını kontrol edin")
}
fn domain() -> Fault {
    fail(
        Reason::Domain,
        "Geçersiz başlangıç, sınır veya katsayı değeri",
    )
}
fn limit() -> Fault {
    fail(
        Reason::ResourceLimit,
        "Derece, aritmetik veya ağ sınırı aşıldı",
    )
}
fn failed() -> Fault {
    fail(
        Reason::NoConvergence,
        "Sayısal çözüm yakınsamadı veya tekil sistem",
    )
}
fn finite(x: f64) -> Run<f64> {
    x.is_finite().then_some(x).ok_or_else(domain)
}
fn num(s: &str) -> Run<f64> {
    finite(rm::eval(&expr(s, &[])?, &HashMap::new()).map_err(|_| domain())?)
}
fn count(s: &str, max: usize) -> Run<usize> {
    let n = s.parse().map_err(|_| syntax())?;
    if !(1..=max).contains(&n) {
        return Err(limit());
    }
    Ok(n)
}
fn expr(s: &str, allowed: &[&str]) -> Run<Expr> {
    let e = parse(s)?;
    if names(&e).iter().any(|x| !allowed.contains(&x.as_str())) {
        return Err(syntax());
    }
    Ok(e)
}
fn val(e: &Expr, vars: &[(&str, f64)]) -> Run<f64> {
    let env = vars.iter().map(|&(s, x)| (s.to_owned(), x)).collect();
    finite(rm::eval(e, &env).map_err(|_| domain())?)
}
fn grid(end: &str, n: &str, max: usize) -> Run<(usize, f64)> {
    let n = count(n, max)?;
    let h = num(end)? / n as f64;
    if h <= 0. {
        return Err(domain());
    }
    Ok((n, h))
}
fn table(a: &mut Answer, cols: &[&str], rows: Vec<Vec<f64>>, method: &str) -> Run {
    let last = rows.last().ok_or_else(failed)?;
    if rows
        .iter()
        .any(|r| r.len() != cols.len() || r.iter().any(|v| !v.is_finite()))
    {
        return Err(failed());
    }
    let result = cols
        .iter()
        .zip(last)
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join(", ");
    a.variable = cols[0].into();
    a.variables = cols.iter().map(|x| x.to_string()).collect();
    a.components = rows
        .iter()
        .map(|r| r.iter().map(ToString::to_string).collect())
        .collect();
    a.step(method);
    a.form = Some(SolutionForm::Numerical);
    a.success(result, Evidence::Numeric);
    Ok(())
}

fn literals(s: &str) -> Run {
    if s.contains('.')
        || s.split(|c: char| !c.is_ascii_digit()).any(|v| v.len() > 15)
        || s.as_bytes()
            .windows(2)
            .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
    {
        return Err(syntax());
    }
    Ok(())
}
fn polynomial(s: &str, v: &str) -> Run<MultiPoly> {
    literals(s)?;
    let p = MultiPoly::from_expr(&expr(s, &["x", v])?).ok_or_else(syntax)?;
    if p.terms.keys().any(|m| m.keys().any(|k| k != "x" && k != v)) {
        return Err(syntax());
    }
    Ok(p)
}
fn rational(s: &str) -> Run<R> {
    literals(s)?;
    rm::eval_exact_rational(&expr(s, &[])?, &HashMap::new()).ok_or_else(syntax)
}
// Restrict the polynomial vector field to the ray through the initial point.
// Both components must agree identically with u' = b u + c u².
fn exact_flow(args: &[&str], out: &mut Answer) -> Run {
    let &[f, g, x, y] = args else {
        return Err(syntax());
    };
    let (x, y) = (rational(x)?, rational(y)?);
    let zero = R::from_int(0);
    let mut coeff = None;
    for (src, initial) in [(f, x), (g, y)] {
        let p = polynomial(src, "y")?;
        let mut row = [zero; 3];
        for (m, v) in p.terms {
            let i = *m.get("x").unwrap_or(&0);
            let j = *m.get("y").unwrap_or(&0);
            if i > 2 || j > 2 || i + j > 2 || m.keys().any(|k| k != "x" && k != "y") {
                return Err(limit());
            }
            let k = (i + j) as usize;
            row[k] = (|| row[k] + ((v * x.pow_i32(i as i32)?)? * y.pow_i32(j as i32)?)?)()
                .ok_or_else(limit)?;
        }
        let no = || {
            fail(
                Reason::UnsupportedForm,
                "Başlangıç doğrusu üzerinde ortak Riccati indirgemesi yok",
            )
        };
        if !row[0].is_zero() {
            return Err(no());
        }
        if initial.is_zero() {
            if row.iter().any(|r| !r.is_zero()) {
                return Err(no());
            }
            continue;
        }
        let pair = (
            (row[1] / initial).ok_or_else(limit)?,
            (row[2] / initial).ok_or_else(limit)?,
        );
        if coeff.is_some_and(|p| p != pair) {
            return Err(no());
        }
        coeff = Some(pair);
    }
    let (b, c) = coeff.unwrap_or((zero, zero));
    let den = if b.is_zero() {
        format!("1-({c})*t")
    } else {
        format!("1-({})*(exp(({b})*t)-1)", (c / b).ok_or_else(limit)?)
    };
    let factor = if b.is_zero() {
        format!("1/({den})")
    } else {
        format!("exp(({b})*t)/({den})")
    };
    out.variable = "t".into();
    out.variables = vec!["x".into(), "y".into()];
    out.components = [x, y]
        .iter()
        .map(|v| vec![format!("({v})*({factor})")])
        .collect();
    out.condition(format!("{den} > 0"));
    out.step(format!(
        "x={x}u, y={y}u için katsayı eşitliği, u'=({b})u+({c})u² ve u(0)=1"
    ));
    out.form = Some(SolutionForm::Closed);
    out.success(
        format!("x={}, y={}", out.components[0][0], out.components[1][0]),
        Evidence::Exact,
    );
    Ok(())
}

mod dynamics;
mod phase;
mod space;
mod time;
pub(crate) use time::Noise;
pub(super) fn handles(t: Task) -> bool {
    matches!(
        t,
        Dynamics
            | ExactFlow
            | Bdf
            | Radau
            | IndexOne
            | Dde
            | Sde
            | Parabolic
            | Parabolic2d
            | SpectralBvp
            | AdaptiveFem
            | Phase
            | Bifurcation
    )
}
pub(super) fn compute(q: &Request, out: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    match q.task {
        Dynamics => dynamics::compute(&args, out),
        ExactFlow => match exact_flow(&args, out) {
            Err(e) if e.0 == Reason::UnsupportedForm => phase::affine(&args, out),
            result => result,
        },
        Bdf | Radau => time::stiff(&args, out),
        IndexOne => time::dae(&args, out),
        AdaptiveFem | SpectralBvp => space::bvp(&args, out),
        Parabolic2d => space::rectangle(&args, out),
        Parabolic => space::parabolic(&args, out),
        Phase => phase::phase(&args, out),
        Bifurcation => phase::bifurcation(&args, out),
        Dde => time::delay(&args, out),
        Sde => time::stochastic(&args, out),
        _ => Err(syntax()),
    }
}
