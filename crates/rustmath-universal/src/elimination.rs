//! A real solution set in rational univariate representation. Gröbner relations
//! give necessity; polynomial remainders establish sufficiency independently.
use super::*;
use rm::{
    Rational as R,
    poly::{MultiPoly as M, UniPoly as P},
};
fn int(k: i128) -> R {
    R::from_int(k)
}

// Read either h(t), or c*x + h(t) with c a nonzero constant.
fn relation(g: &M, t: &str, x: Option<&str>) -> Option<P> {
    let mut c = None;
    let mut coeff = vec![int(0); 33];
    for (mon, &r) in &g.terms {
        if let Some(v) = x
            && mon.len() == 1
            && mon.get(v) == Some(&1)
        {
            c = Some(r);
            continue;
        }
        if mon.keys().any(|v| v != t) {
            return None;
        }
        *coeff.get_mut(mon.get(t).copied().unwrap_or(0) as usize)? = r;
    }
    let p = P::from_coeffs(coeff);
    if x.is_some() {
        p.scale((int(-1) / c?)?)
    } else {
        Some(p)
    }
}
fn vanishes(g: &M, map: &BTreeMap<String, P>, p: &P) -> Option<bool> {
    let mut sum = P::zero();
    for (mon, &r) in &g.terms {
        let mut term = P::constant(r);
        for (v, &d) in mon {
            for _ in 0..d {
                term = term.mul(map.get(v)?)?.div_rem(p)?.1;
            }
        }
        sum = sum.add(&term)?;
    }
    Some(sum.is_zero())
}
fn empty(a: &mut Answer) {
    a.step("Eleme polinomu gerçel çözüm olasılığını dışladı");
    a.success("∅".into(), Evidence::Exact);
    a.status = Status::NoSolution;
}
pub(super) fn complete(polys: &[M], vars: &[String], es: &[Expr], a: &mut Answer) -> Option<()> {
    solve(polys, vars, es, None, a)
}
pub(super) fn bounded(
    es: &[Expr],
    vars: &[String],
    region: &[rm::interval::Interval],
    a: &mut Answer,
) -> Option<()> {
    let polys = es
        .iter()
        .map(|e| {
            let Expr::Equation(l, r) = e else { return None };
            M::from_expr(l)?.sub(&M::from_expr(r)?)
        })
        .collect::<Option<Vec<_>>>()?;
    solve(&polys, vars, es, Some(region), a)
}
fn solve(
    polys: &[M],
    vars: &[String],
    es: &[Expr],
    bounds: Option<&[rm::interval::Interval]>,
    a: &mut Answer,
) -> Option<()> {
    if polys.len() < vars.len() || polys.iter().map(|p| p.terms.len()).sum::<usize>() > 128 {
        return None;
    }
    // A univariate generator may be replaced by its square-free part
    // without changing its zeros, including at a singular intersection.
    let mut reduced = polys.to_vec();
    for g in &mut reduced {
        for v in vars {
            if let Some(p) = relation(g, v, None)
                && p.degree() > 1
                && let Some(d) = p.derivative()
                && let Some(gcd) = p.gcd(&d)
                && gcd.degree() > 0
                && let Some((simple, rem)) = p.div_rem(&gcd)
                && rem.is_zero()
            {
                let mut h = M::zero();
                for (i, &c) in simple.coeffs.iter().enumerate() {
                    if !c.is_zero() {
                        h = h.add(&M::constant(c).mul(&M::var(v).pow(i as u32)?)?)?;
                    }
                }
                *g = h;
                break;
            }
        }
    }
    let mut aux = "u".to_string();
    while vars.contains(&aux) {
        aux.push('u')
    }
    // A single coordinate may not distinguish solutions. In that case
    // introduce t=x+αy+α²z+... and require an inverse for every coordinate.
    for alpha in [0_i128, 2, 3, 5] {
        let mut system = reduced.clone();
        let mut order = vars.to_vec();
        if alpha != 0 {
            if vars.len() > 4 {
                break;
            }
            let mut link = M::var(&aux);
            for (i, v) in vars.iter().enumerate() {
                link = link.sub(&M::constant(int(alpha.pow(i as u32))).mul(&M::var(v))?)?;
            }
            system.push(link);
            order.push(aux.clone());
        }
        let t = order.last()?;
        let basis = rm::groebner::groebner_basis(&system, &order)?;
        let Some(p) = basis
            .iter()
            .filter_map(|g| relation(g, t, None))
            .find(|p| !p.is_zero())
        else {
            continue;
        };
        if p.degree() == 0 {
            empty(a);
            return Some(());
        }
        let mut map = BTreeMap::from([(t.clone(), P::var())]);
        for v in vars.iter().filter(|v| *v != t) {
            if let Some(poly) = basis.iter().find_map(|g| relation(g, t, Some(v))) {
                map.insert(v.clone(), poly);
            }
        }
        if map.len() != order.len() {
            continue;
        }
        let gcd = p.gcd(&p.derivative()?)?;
        let (square, rem) = p.div_rem(&gcd)?;
        if !rem.is_zero()
            || !system
                .iter()
                .chain(polys)
                .all(|g| vanishes(g, &map, &square) == Some(true))
        {
            continue;
        }
        let intervals = exact::isolate(&square, None)?;
        if intervals.is_empty() {
            empty(a);
            return Some(());
        }
        let roots = exact::refine(&square, &intervals)?;
        let mut rows = Vec::new();
        let mut enclosures = vec![];
        for (i, (value, _)) in roots.into_iter().enumerate() {
            let mut point: HashMap<_, _> = vars
                .iter()
                .map(|v| (v.clone(), map[v].eval_f64(value)))
                .collect();
            if let Some(region) = bounds {
                // Only compare the exact coordinates directly to machine
                // bounds when every coordinate is exactly representable.
                let (l, h) = intervals[i];
                if l != h {
                    return None;
                }
                let mut row = vec![];
                for v in vars {
                    let coord = map[v].eval_rational(l)?;
                    if coord.num.unsigned_abs() > (1u128 << 53)
                        || !(coord.den as u128).is_power_of_two()
                    {
                        return None;
                    }
                    let x = coord.to_f64();
                    point.insert(v.clone(), x);
                    row.push([x, x]);
                }
                if row.iter().zip(region).any(|(x, b)| !b.contains(x[0])) {
                    continue;
                }
                enclosures.push(row);
            }
            if point.values().any(|x| !x.is_finite()) {
                return None;
            }
            for e in es {
                let Expr::Equation(l, r) = e else { return None };
                let (y, z) = (rm::eval(l, &point).ok()?, rm::eval(r, &point).ok()?);
                if !y.is_finite()
                    || !z.is_finite()
                    || (y - z).abs() > 1e-9 * (1. + y.abs().max(z.abs()))
                {
                    return None;
                }
            }
            let row = vars
                .iter()
                .map(|v| point[v].to_string())
                .collect::<Vec<_>>();
            if rows.contains(&row) {
                return None;
            }
            rows.push(row);
        }
        a.step(format!("Gröbner elemesi: {} = 0", tex(&square.to_expr(t))));
        for v in vars.iter().filter(|v| *v != t) {
            a.step(format!("{v} = {}", tex(&map[v].to_expr(t))));
        }
        a.step(format!(
            "Tüm denklemlerin polinom kalanları sıfır. Sturm ile {} ayrı gerçel çözüm.",
            rows.len()
        ));
        a.step(format!(
            "{t} aralıkları: {}",
            intervals
                .iter()
                .map(|(l, h)| format!("[{l},{h}]"))
                .collect::<Vec<_>>()
                .join(", ")
        ));
        a.variables = vars.to_vec();
        if rows.is_empty() {
            a.success("∅".into(), Evidence::Exact);
            a.status = Status::NoSolution;
            return Some(());
        }
        a.solution_boxes = enclosures;
        a.components = rows;
        a.success(
            format!(
                "({}) ≈ {}",
                vars.join(", "),
                a.components
                    .iter()
                    .map(|r| format!("({})", r.join(", ")))
                    .collect::<Vec<_>>()
                    .join("; ")
            ),
            Evidence::Certified,
        );
        return Some(());
    }
    None
}
