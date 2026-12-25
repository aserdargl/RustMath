use super::*;
use rm::CmpOp::*;
fn unsupported() -> Fault {
    fail(Reason::UnsupportedForm, "Unsupported projection")
}
fn constraint(s: &str) -> Run<(M, bool)> {
    let Expr::Compare(l, op, r) = exact_input(s)? else {
        return Err(syntax());
    };
    let e = match op {
        Lt | Le => Expr::Sub(l, r),
        Gt | Ge => Expr::Sub(r, l),
        _ => return Err(unsupported()),
    };
    plan::check_power_budget(&e)?;
    Ok((
        M::from_expr(&e).ok_or_else(unsupported)?,
        matches!(op, Lt | Gt),
    ))
}
fn eliminate(rows: Vec<(M, bool)>, x: &str) -> Run<Vec<(M, bool)>> {
    variable(x)?;
    let (mut pos, mut neg, mut rest) = (vec![], vec![], vec![]);
    for (mut p, strict) in rows {
        let k = p
            .terms
            .remove(&BTreeMap::from([(x.into(), 1)]))
            .unwrap_or(R::from_int(0));
        if p.terms.keys().any(|t| t.contains_key(x)) {
            return Err(unsupported());
        }
        if k.is_zero() {
            rest.push((p, strict));
            continue;
        }
        let c = (R::from_int(1) / k.abs().ok_or_else(limit)?).ok_or_else(limit)?;
        let row = (p.mul(&M::constant(c)).ok_or_else(limit)?, strict);
        if k.signum() > 0 {
            pos.push(row)
        } else {
            neg.push(row)
        }
    }
    if pos.len() * neg.len() + rest.len() > 256 {
        return Err(limit());
    }
    for (p, s) in &pos {
        for (q, t) in &neg {
            let r = (p.add(q).ok_or_else(limit)?, *s || *t);
            if !rest.contains(&r) {
                rest.push(r)
            }
        }
    }
    Ok(rest)
}
fn display(rows: &[(M, bool)]) -> String {
    let mut terms = vec![];
    for (p, s) in rows {
        if p.terms.keys().all(|m| m.is_empty()) {
            let k = p.terms.values().next().map_or(0, |x| x.signum());
            if k > 0 || k == 0 && *s {
                return "false".into();
            }
        } else {
            terms.push(format!(
                "{} {} 0",
                tex(&p.to_expr()),
                if *s { "<" } else { "≤" }
            ))
        }
    }
    if terms.is_empty() {
        "true".into()
    } else {
        terms.join(" ∧ ")
    }
}
fn cells(rows: &[(M, bool)], v: &str, a: &mut Answer) -> Run {
    variable(v)?;
    let mut product = P::constant(R::from_int(1));
    let mut tests = vec![];
    for (m, s) in rows {
        let p = P::from_expr(&m.to_expr(), v).ok_or_else(unsupported)?;
        if p.degree() > 0 {
            product = product.mul(&p).ok_or_else(limit)?;
            if product.degree() > 24 {
                return Err(limit());
            }
        }
        tests.push((p, *s))
    }
    let cuts = if product.degree() == 0 {
        vec![]
    } else {
        RealAlgebraic::roots(&product).ok_or_else(limit)?
    };
    let labels = cuts.iter().map(|c| c.label(v)).collect::<Vec<_>>();
    let mut emit = |label: String, sign: &dyn Fn(&P) -> Option<i128>| -> Run {
        for (p, s) in &tests {
            let k = sign(p).ok_or_else(limit)?;
            if k > 0 || k == 0 && *s {
                return Ok(());
            }
        }
        a.components.push(vec![label]);
        Ok(())
    };
    for i in 0..=cuts.len() {
        let prev = i.checked_sub(1);
        let x = match (
            prev.map(|j| cuts[j].interval().1),
            cuts.get(i).map(|c| c.interval().0),
        ) {
            (None, None) => R::from_int(0),
            (Some(l), None) => (l + R::from_int(1)).ok_or_else(limit)?,
            (None, Some(h)) => (h - R::from_int(1)).ok_or_else(limit)?,
            (Some(l), Some(h)) => {
                ((l + h).ok_or_else(limit)? / R::from_int(2)).ok_or_else(limit)?
            }
        };
        let l = prev.map_or("-∞", |j| labels[j].as_str());
        let h = labels.get(i).map_or("+∞", String::as_str);
        emit(format!("({l}, {h})"), &|p| {
            Some(p.eval_rational(x)?.signum())
        })?;
        if let Some(c) = cuts.get(i) {
            emit(format!("{{{h}}}"), &|p| c.sign_of(p))?
        }
    }
    let result = if a.components.is_empty() {
        "∅".into()
    } else {
        a.components
            .iter()
            .map(|r| r[0].clone())
            .collect::<Vec<_>>()
            .join(" ∪ ")
    };
    a.success(result, Evidence::Exact);
    Ok(())
}
// For a parameter-dependent leading coefficient, do not divide before
// resolving its sign. Every active lower bound must meet every upper bound.
fn parametric(s: &str, x: &str, all: bool, a: &mut Answer) -> Run {
    variable(x)?;
    let mut linear = vec![];
    let mut clauses = vec![];
    if s.split(';').count() > 12 {
        return Err(limit());
    }
    for term in s.split(';') {
        let (p, strict) = constraint(term)?;
        let mut parts = [M::zero(), M::zero(), M::zero()];
        for (mut t, c) in p.terms {
            let k = t.remove(x).unwrap_or(0);
            parts
                .get_mut(k as usize)
                .ok_or_else(unsupported)?
                .terms
                .insert(t, c);
        }
        let [c, b, q] = parts;
        let rel = if strict { "<" } else { "≤" };
        let (l, r) = (tex(&b.to_expr()), tex(&c.to_expr()));
        if !q.terms.is_empty() {
            if !all && s.contains(';') {
                return Err(unsupported());
            }
            let d = b
                .mul(&b)
                .and_then(|u| u.sub(&q.mul(&c)?.mul(&M::constant(R::from_int(4)))?))
                .ok_or_else(limit)?;
            let (u, d) = (tex(&q.to_expr()), tex(&d.to_expr()));
            clauses.push(if all {
                format!("(({u} < 0 ∧ {d} {rel} 0) ∨ ({u} = 0 ∧ {l} = 0 ∧ {r} {rel} 0))")
            } else {
                let cmp = if strict { ">" } else { "≥" };
                format!("({u} < 0 ∨ ({u} = 0 ∧ ({l} ≠ 0 ∨ {r} {rel} 0)) ∨ ({u} > 0 ∧ {d} {cmp} 0))")
            });
        } else if all {
            clauses.push(format!("({l} = 0 ∧ {r} {rel} 0)"))
        } else {
            clauses.push(format!("({l} ≠ 0 ∨ {r} {rel} 0)"));
            linear.push((b, c, strict));
        }
    }
    for (i, (b, c, s)) in linear.iter().enumerate() {
        for (j, (d, e, t)) in linear.iter().enumerate() {
            if i == j {
                continue;
            }
            let cross = b.mul(e).and_then(|u| u.sub(&d.mul(c)?)).ok_or_else(limit)?;
            clauses.push(format!(
                "({} ≤ 0 ∨ {} ≥ 0 ∨ {} {} 0)",
                tex(&b.to_expr()),
                tex(&d.to_expr()),
                tex(&cross.to_expr()),
                if *s || *t { "<" } else { "≤" }
            ));
        }
    }
    a.success(clauses.join(" ∧ "), Evidence::Exact);
    Ok(())
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    match args {
        ["qe", op @ ("exists" | "forall"), s, x, t] => {
            cad::solve(&[s, x, t], a)?;
            a.components.retain(|r| {
                if *op == "exists" {
                    r[1] != "∅"
                } else {
                    r[1] == "ℝ"
                }
            });
            for r in &mut a.components {
                r.truncate(1)
            }
            let result = a
                .components
                .iter()
                .map(|r| r[0].clone())
                .collect::<Vec<_>>()
                .join(" ∪ ");
            a.success(
                if result.is_empty() {
                    "∅".into()
                } else {
                    result
                },
                Evidence::Exact,
            );
            Ok(())
        }
        ["qe", op @ ("exists" | "forall"), s, x] => parametric(s, x, *op == "forall", a),
        [op @ ("exists" | "cells"), s, vars @ ..] if (1..=8).contains(&vars.len()) => {
            let mut rows = s.split(';').map(constraint).collect::<Run<Vec<_>>>()?;
            if rows.len() > 32 {
                return Err(limit());
            }
            let n = vars.len() - usize::from(*op == "cells");
            for x in &vars[..n] {
                rows = eliminate(rows, x)?
            }
            if *op == "cells" {
                return cells(&rows, vars[n], a);
            }
            a.success(display(&rows), Evidence::Exact);
            Ok(())
        }
        ["piece", cond, yes, no, rest @ ..] if rest.len() <= 1 => {
            let (p, strict) = constraint(cond)?;
            let branches = [exact_input(yes)?, exact_input(no)?];
            for branch in &branches {
                plan::check_power_budget(branch)?;
            }
            let pred = display(&[(p.clone(), strict)]);
            if let Some(env) = rest.first() {
                let mut map = HashMap::new();
                for pair in env.split(';') {
                    let (x, s) = pair.split_once(':').ok_or_else(syntax)?;
                    variable(x)?;
                    map.insert(x.to_string(), proof::rational(s)?);
                }
                let k = rm::eval_exact_rational(&p.to_expr(), &map)
                    .ok_or_else(unsupported)?
                    .signum();
                let e = &branches[usize::from(k > 0 || k == 0 && strict)];
                let value = rm::eval_exact_rational(e, &map).ok_or_else(unsupported)?;
                a.success(value.to_string(), Evidence::Exact)
            } else {
                a.components = vec![
                    vec![pred.clone(), tex(&branches[0])],
                    vec![format!("¬({pred})"), tex(&branches[1])],
                ];
                a.success(
                    format!(
                        "{} if {pred}, {} otherwise",
                        tex(&branches[0]),
                        tex(&branches[1])
                    ),
                    Evidence::Symbolic,
                )
            }
            Ok(())
        }
        _ => Err(syntax()),
    }
}
