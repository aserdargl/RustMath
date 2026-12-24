use super::*;
use crate::analysis::bounds;
// Compare endpoints and all stationary points only after proving completeness.
fn exact_extremum(
    e: &Expr,
    var: &str,
    l: f64,
    h: f64,
    max: bool,
) -> Option<(rm::Rational, rm::Rational)> {
    use rm::Rational as R;
    let p = rm::poly::UniPoly::from_expr(e, var)?;
    if p.degree() > 13 {
        return None;
    }
    let (lo, hi) = (R::from_f64_exact(l)?, R::from_f64_exact(h)?);
    let mut points = vec![lo, hi];
    if p.degree() > 2 {
        points.extend(exact::critical(&p, l, h)?);
    }
    if p.degree() == 2 {
        let x = (-p.coeffs[1] / (R::from_int(2) * p.coeffs[2])?)?;
        if (lo..=hi).contains(&x) {
            points.push(x);
        }
    }
    let mut best = (lo, p.eval_rational(lo)?);
    for x in points {
        let y = p.eval_rational(x)?;
        if if max { y > best.1 } else { y < best.1 } {
            best = (x, y);
        }
    }
    Some(best)
}
pub(super) fn global(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let [l, h] = bounds(q)?;
    if l >= h || !(h - l).is_finite() {
        return Err(fail(Reason::Domain, "Sonlu ve artan sınırlar gerekli"));
    }
    let v = a.variable.clone();
    let max = q.task == Task::Maximize;
    if let Some((x, y)) = exact_extremum(e, &v, l, h, max) {
        a.step("Uç noktalar ve tüm durağan noktaların kesin karşılaştırması");
        a.value = Some(y.to_f64());
        a.assignments.insert(v.clone(), x.to_string());
        a.success(format!("{v} = {x}, f = {y}"), Evidence::Exact);
        return Ok(());
    }
    a.step("Diferansiyel evrim, uç noktalar ve aralık daraltma");
    let sign = if max { -1. } else { 1. };
    let eval = |x: f64| {
        rm::eval(e, &HashMap::from([(v.clone(), x)]))
            .ok()
            .filter(|y| y.is_finite())
            .map_or(f64::INFINITY, |y| sign * y)
    };
    let result = rm::search::differential_evolution(|x| eval(x[0]), &[(l, h)], 36, 90, 42);
    let mut candidates = checks::extrema(e, &v, l, h, max, a).unwrap_or_else(|| vec![l, h]);
    candidates.push(l.midpoint(h));
    if let Ok(m) = result {
        candidates.push(m.x[0]);
    }
    let (mut x, mut y) = candidates
        .into_iter()
        .map(|x| (x, eval(x)))
        .filter(|(_, y)| y.is_finite())
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .ok_or_else(|| fail(Reason::NoConvergence, "Sonlu aday bulunamadı"))?;
    let mut step = (h - l) / 128.;
    for _ in 0..48 {
        for t in [(x - step).max(l), (x + step).min(h)] {
            let z = eval(t);
            if z < y {
                x = t;
                y = z;
            }
        }
        step *= 0.5;
    }
    if let Some([lo, hi]) = a.enclosure {
        let tol = 1e-9 * (1. + y.abs());
        if sign * y < lo - tol || sign * y > hi + tol {
            return Err(fail(
                Reason::FailedCheck,
                "Aday durağan nokta sınırları dışında",
            ));
        }
    }
    a.value = Some(sign * y);
    a.assignments.insert(v.clone(), x.to_string());
    a.success(format!("{v} ≈ {x}, f ≈ {}", sign * y), Evidence::Numeric);
    a.partial(
        Reason::IncompleteSearch,
        "Küresel arama adayı, optimum olduğu kanıtlanmadı",
    );
    Ok(())
}
