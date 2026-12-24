use super::*;

pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    let ics: Vec<_> = q.initial_conditions.iter().map(String::as_str).collect();
    if ics.len() > 16 || ics.iter().any(|s| s.len() > 256) {
        return Err(fail(
            Reason::ResourceLimit,
            "En fazla 16 başlangıç veya sınır koşulu",
        ));
    }
    for s in &ics {
        a.condition(s.to_string());
    }
    if q.task == Task::Pde {
        if q.variable.is_some() || !q.bindings.is_empty() {
            return Err(fail(
                Reason::Syntax,
                "PDE değişkenleri denklemde belirtilir",
            ));
        }
        let s = rm::pde::pdsolve(&q.input, &ics).map_err(missing)?;
        a.step(s.method.clone());
        a.form = Some(
            if s.method.contains("seri") || s.to_latex().contains(r"\sum") {
                SolutionForm::Series
            } else {
                SolutionForm::Closed
            },
        );
        a.success(s.to_latex(), Evidence::Symbolic);
        return Ok(());
    }
    let input = if q.input.contains(r"\begin") {
        q.input.clone()
    } else {
        let eqs: Vec<_> = q.input.split(';').map(str::trim).collect();
        if !(2..=8).contains(&eqs.len()) || eqs.iter().any(|e| e.is_empty()) {
            return Err(fail(Reason::Syntax, "2–8 denklem gerekli"));
        }
        format!(r"\begin{{cases}}{}\end{{cases}}", eqs.join(r"\\"))
    };
    let vars = q.bindings.clone().into_iter().collect();
    let sys = rm::ode::systems::LinearSystem::parse(&input, q.variable.as_deref(), &ics, &vars)
        .map_err(|s| fail(Reason::Syntax, s))?;
    a.variables = sys.names().to_vec();
    if let Some(end) = q.point {
        if q.order.is_some() {
            return Err(fail(
                Reason::Syntax,
                "Nokta ve seri derecesi aynı anda verilemez",
            ));
        }
        let path = sys.integrate(end).map_err(missing)?;
        let ys = path
            .ys
            .last()
            .ok_or_else(|| missing("Boş yörünge".into()))?;
        if path
            .ts
            .last()
            .is_none_or(|x| (*x - end).abs() > 1e-10 * (1. + end.abs()))
            || ys.iter().any(|x| !x.is_finite())
        {
            return Err(fail(Reason::NoConvergence, "Hedefe ulaşılamadı"));
        }
        let mut output = vec![];
        for (k, v) in a.variables.iter().zip(ys) {
            a.assignments.insert(k.clone(), v.to_string());
            output.push(format!("{k}({end}) ≈ {v}"));
        }
        a.step(format!("RK45, {} kabul edilen adım", path.accepted_steps));
        a.form = Some(SolutionForm::Numerical);
        a.success(output.join(", "), Evidence::Numeric);
        return Ok(());
    }
    let s = if let Some(k) = q.order {
        sys.series(None, k as usize)
    } else {
        sys.solve(None, 8)
    }
    .map_err(missing)?;
    a.variable = s.variable.clone();
    if !s.domain.is_empty() {
        a.condition(s.domain.clone());
    }
    a.step(s.result.method.clone());
    for (k, e) in s.names.iter().zip(&s.result.solutions) {
        a.assignments.insert(k.clone(), tex(e));
    }
    a.success(s.to_latex(), Evidence::Symbolic);
    a.form = Some(if s.remainder.is_some() {
        a.partial(
            Reason::Unverified,
            "Yerel Taylor açılımı, kalan için sayısal sınır yok",
        );
        SolutionForm::Series
    } else {
        SolutionForm::Closed
    });
    Ok(())
}
