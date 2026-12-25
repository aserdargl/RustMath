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
    let sys =
        match rm::ode::systems::LinearSystem::parse(&input, q.variable.as_deref(), &ics, &vars) {
            Ok(s) => s,
            Err(_) if q.point.is_some() && !q.input.contains(r"\begin") && q.order.is_none() => {
                return nonlinear_ode::integrate(q, a);
            }
            Err(s) => return Err(fail(Reason::Syntax, s)),
        };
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

pub(super) fn scalar(q: &Request, a: &mut Answer) -> Run {
    if !q.bindings.is_empty() {
        return Err(fail(
            Reason::UnsupportedForm,
            "ODE bağlaması desteklenmiyor",
        ));
    }
    if q.initial_conditions.len() > 16 || q.initial_conditions.iter().any(|s| s.len() > 256) {
        return Err(fail(
            Reason::ResourceLimit,
            "Başlangıç koşulu sınırı aşıldı",
        ));
    }
    let ast = rm::parse_auto(&q.input);
    let expr = rm::mathlist_to_expr(&ast).map_err(|s| fail(Reason::Syntax, s))?;
    let (func, inferred) = rm::ode::infer_ode_func_and_var(&ast, &expr);
    let var = q.variable.as_ref().unwrap_or(&inferred);
    a.variable = var.clone();
    let mut ics = vec![];
    for spec in &q.initial_conditions {
        let (_, x, n, y) =
            rm::ode::parse_ic(spec, Some(&func)).map_err(|s| fail(Reason::Syntax, s))?;
        if n > 16 || !x.is_finite() || !y.is_finite() {
            return Err(fail(Reason::Domain, "Geçersiz başlangıç koşulu"));
        }
        if ics.iter().any(|&(t, k, b)| t == x && k == n && b != y) {
            return Err(fail(Reason::Contradiction, "Çelişen başlangıç koşulları"));
        }
        if !ics.contains(&(x, n, y)) {
            ics.push((x, n, y));
        }
        a.condition(spec.clone());
    }
    let sol = rm::ode::dsolve(&expr, &func, var, &ics).map_err(missing)?;
    a.step(sol.method.clone());
    a.form = Some(if sol.is_implicit {
        SolutionForm::Implicit
    } else {
        SolutionForm::Closed
    });
    let symbolic = if sol.is_implicit {
        a.step("Örtük dalda y′ = −F_x/F_y ve başlangıç koşulları");
        a.condition(format!("∂F/∂{func} ≠ 0"));
        rm::ode::check_implicit_identity(&expr, &func, var, &sol, &ics)
    } else {
        rm::ode::check_polynomial_solution(&expr, &func, var, &sol, &ics)
    };
    if symbolic == Some(false) {
        return Err(fail(
            Reason::FailedCheck,
            "Polinom dalı denklemi veya başlangıç koşulunu sağlamadı",
        ));
    }
    if symbolic == Some(true) && !sol.is_implicit {
        a.step("Ana çözümün polinom kalanı ve başlangıç koşulları kesin denetlendi");
    }
    let verified =
        symbolic == Some(true) || rm::ode::check_solution_samples(&expr, &func, var, &sol, &ics);
    a.step("Ana dalın türevlerini denklemde ve başlangıç koşullarında denetleme");
    let mut evidence = if sol.is_implicit && symbolic == Some(true) {
        Evidence::Symbolic
    } else if symbolic == Some(true) {
        Evidence::Exact
    } else if verified {
        Evidence::Sampled
    } else {
        Evidence::Unchecked
    };
    for (i, other) in sol.alternatives.iter().enumerate() {
        let branch = rm::ode::OdeSolution {
            solution: other.solution.clone(),
            method: sol.method.clone(),
            constants: vec![],
            is_implicit: false,
            alternatives: vec![],
        };
        let mut kind = "doğrulanmadı";
        if other.condition.is_none() {
            match rm::ode::check_polynomial_solution(&expr, &func, var, &branch, &ics) {
                Some(false) => {
                    return Err(fail(
                        Reason::FailedCheck,
                        format!("Ek dal {} sağlanmadı", i + 1),
                    ));
                }
                Some(true) => kind = "kesin",
                None if rm::ode::check_solution_samples(&expr, &func, var, &branch, &ics) => {
                    kind = "örneklerle denetlendi";
                    if evidence == Evidence::Exact {
                        evidence = Evidence::Sampled;
                    }
                }
                _ => evidence = Evidence::Unchecked,
            }
        } else {
            evidence = Evidence::Unchecked;
        }
        a.step(format!("Ek dal {}: {kind}", i + 1));
    }
    if !sol.is_implicit && sol.alternatives.is_empty() && sol.constants.is_empty() {
        a.expression = sol.rhs().cloned();
    }
    a.success(sol.to_latex(), evidence);
    if evidence == Evidence::Unchecked {
        a.partial(Reason::Unverified, "Tüm çözüm dalları doğrulanamadı");
    } else if ics.is_empty() || !sol.constants.is_empty() || !sol.alternatives.is_empty() {
        a.partial(
            Reason::IncompleteSearch,
            "Dallar kontrol edildi, çözüm ailesinin eksiksizliği kanıtlanmadı",
        );
    }
    Ok(())
}
