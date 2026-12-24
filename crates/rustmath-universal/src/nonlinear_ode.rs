use super::*;
// Explicit first-order systems with a common initial time. Preserve the
// original equations for both integrations, without linearizing the field.
pub(super) fn integrate(q: &Request, a: &mut Answer) -> Run {
    let bad = || {
        fail(
            Reason::Syntax,
            "Her bileşen için bir türev ve aynı noktada bir başlangıç değeri gerekli",
        )
    };
    let t = q.variable.as_deref().unwrap_or("t");
    rm::evaluation_scope::check_variable_binding(t).map_err(|_| bad())?;
    let end = q.point.ok_or_else(bad)?;
    let mut rhs = vec![];
    for row in q.input.split(';') {
        let (left, right) = row.split_once('=').ok_or_else(bad)?;
        let key = left.trim().strip_suffix('\'').ok_or_else(bad)?.trim();
        if key == t
            || key.chars().count() != 1
            || !key.starts_with(char::is_alphabetic)
            || matches!(key, "e" | "π")
            || a.variables.iter().any(|k| k == key)
            || q.bindings.contains_key(key)
        {
            return Err(bad());
        }
        let e = parse(right.trim())?;
        if matches!(e, Expr::Equation(..) | Expr::Compare(..)) {
            return Err(bad());
        }
        a.variables.push(key.into());
        rhs.push(e);
    }
    let all: BTreeSet<_> = rhs.iter().flat_map(names).collect();
    if all
        .iter()
        .any(|v| v != t && !a.variables.contains(v) && !q.bindings.contains_key(v))
        || q.bindings
            .iter()
            .any(|(v, x)| v == t || !all.contains(v) || !x.is_finite())
    {
        return Err(bad());
    }
    let mut init = HashMap::new();
    let mut start = None;
    for spec in &q.initial_conditions {
        let (k, x, n, y) = rm::ode::parse_ic(spec, None).map_err(|_| bad())?;
        if n != 0
            || !x.is_finite()
            || !y.is_finite()
            || start.is_some_and(|s| s != x)
            || !a.variables.contains(&k)
            || init.insert(k, y).is_some()
        {
            return Err(bad());
        }
        start = Some(x);
    }
    let start = start.ok_or_else(bad)?;
    let initial = a
        .variables
        .iter()
        .map(|v| init.get(v).copied().ok_or_else(bad))
        .collect::<Run<Vec<_>>>()?;
    let integrate = |tol: f64| -> Run<Vec<f64>> {
        if end == start {
            return Ok(initial.clone());
        }
        let mut env: HashMap<_, _> = q.bindings.clone().into_iter().collect();
        let f = |x: f64, y: &[f64]| {
            env.insert(t.to_string(), x);
            for (key, &v) in a.variables.iter().zip(y) {
                env.insert(key.clone(), v);
            }
            rhs.iter()
                .map(|e| rm::eval(e, &env).unwrap_or(f64::NAN))
                .collect()
        };
        let mut path = rm::solve_ode_rk45(f, start, end, &initial, tol, tol * 0.01, 50000)
            .map_err(|s| fail(Reason::NoConvergence, s))?;
        if path
            .ts
            .last()
            .is_none_or(|x| (*x - end).abs() > 1e-12 * (1. + end.abs()))
        {
            return Err(fail(Reason::NoConvergence, "Hedef zamana ulaşılamadı"));
        }
        path.ys.pop().ok_or_else(bad)
    };
    let coarse = integrate(1e-7)?;
    let fine = integrate(1e-10)?;
    let mut output = vec![];
    let mut gap = 0_f64;
    for ((key, &lo), &hi) in a.variables.iter().zip(&coarse).zip(&fine) {
        let d = (hi - lo).abs();
        if !d.is_finite() || d > 1e-5 * (1. + hi.abs()) {
            return Err(fail(Reason::NoConvergence, "RK45 çözümleri uyuşmadı"));
        }
        gap = gap.max(d);
        a.assignments.insert(key.clone(), hi.to_string());
        output.push(format!("{key}({end}) ≈ {hi}"));
    }
    a.variable = t.into();
    a.estimated_error = Some(gap);
    a.form = Some(SolutionForm::Numerical);
    a.step("Açık sistem için iki toleransta RK45");
    a.success(output.join(", "), Evidence::Numeric);
    Ok(())
}
