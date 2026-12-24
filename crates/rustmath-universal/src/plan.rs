use super::*;
use Assumption::*;

fn arguments(s: &str) -> Run<Vec<&str>> {
    let mut depth = 0;
    let mut start = 0;
    let mut parts = vec![];
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(s[start..i].trim());
                start = i + 1
            }
            _ => {}
        }
        if !(0..=64).contains(&depth) {
            return Err(fail(Reason::Syntax, "Parantez derinliği geçersiz"));
        }
    }
    parts.push(s[start..].trim());
    if depth != 0 || parts.iter().any(|p| p.is_empty()) {
        return Err(fail(Reason::Syntax, "Eksik argüman veya parantez"));
    }
    Ok(parts)
}
fn unpack(q: &mut Request) -> Run {
    let s = q.input.trim();
    if s.chars().filter(|c| "+-*/".contains(*c)).count() > 128
        || s.len() > 4096
        || s.matches('^').count() > 64
        || s.matches('!').count() > 8
    {
        return Err(fail(Reason::ResourceLimit, "İfade sınırı aşıldı"));
    }
    if s.is_empty() {
        return Err(fail(Reason::Syntax, "Boş girdi"));
    }
    if !s.contains('\\') {
        arguments(s)?;
    }
    if q.task != Task::Auto {
        return Ok(());
    }
    if let Some((op, body)) = s
        .split_once('(')
        .and_then(|(a, b)| b.strip_suffix(')').map(|b| (a.trim(), b)))
    {
        let task = match op {
            "solve" => Task::Equation,
            "diff" => Task::Derivative,
            "integrate" => Task::Integral,
            "limit" => Task::Limit,
            "simplify" => Task::Simplify,
            "minimize" => Task::Minimize,
            "ode" => Task::Ode,
            _ => return Ok(()),
        };
        let args = arguments(body)?;
        let num = |s: &str| {
            s.parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .ok_or_else(|| fail(Reason::Syntax, "Sonlu sayı gerekli"))
        };
        let mut t = task;
        match (task, args.len()) {
            (Task::Integral, 4) | (Task::Minimize, 4) => {
                if q.bounds.is_some() {
                    return Err(fail(Reason::Syntax, "İki kez sınır girildi"));
                }
                q.bounds = Some([num(args[2])?, num(args[3])?]);
                if task == Task::Integral {
                    t = Task::Definite
                }
            }
            (Task::Limit, 3) => {
                if q.point.is_some() {
                    return Err(fail(Reason::Syntax, "İki limit noktası"));
                }
                q.point = Some(num(args[2])?)
            }
            (Task::Ode, 1)
            | (Task::Equation | Task::Simplify | Task::Derivative | Task::Integral, 1..=2) => {}
            _ => return Err(fail(Reason::Syntax, "İşlem argümanları geçersiz")),
        }
        if args.len() >= 2 {
            if q.variable.as_ref().is_some_and(|v| v != args[1]) {
                return Err(fail(Reason::Contradiction, "Değişkenler çelişiyor"));
            }
            q.variable = Some(args[1].into());
        }
        q.task = t;
        q.input = args[0].into();
    }
    if q.input.contains(';') && matches!(q.task, Task::Auto | Task::Equation) {
        q.task = Task::System
    } else if q.input.contains('\'') && q.input.contains('=') && q.task == Task::Auto {
        q.task = Task::Ode
    }
    Ok(())
}

pub fn classify(input: &str) -> Result<Task, String> {
    let mut q = Request {
        input: input.into(),
        ..Default::default()
    };
    let mut a = Answer::new(&q);
    prepare(&mut q, &mut a).map_err(|e| e.1)?;
    Ok(q.task)
}
fn prepare(q: &mut Request, a: &mut Answer) -> Run<Vec<Expr>> {
    unpack(q)?;
    a.task = q.task;
    if q.task == Task::Ode {
        return Ok(vec![]);
    }
    let exprs = if q.task == Task::System {
        q.input.split(';').map(parse).collect::<Run<Vec<_>>>()?
    } else {
        vec![parse(&q.input)?]
    };
    prepare_trees(q, a, exprs)
}
fn prepare_trees(q: &mut Request, a: &mut Answer, mut exprs: Vec<Expr>) -> Run<Vec<Expr>> {
    let all: BTreeSet<_> = exprs.iter().flat_map(names).collect();
    for (name, &v) in &q.bindings {
        rm::evaluation_scope::check_variable_binding(name).map_err(|s| fail(Reason::Syntax, s))?;
        if !all.contains(name) || !v.is_finite() {
            return Err(fail(Reason::Syntax, "Geçersiz değişken değeri"));
        }
        for e in &mut exprs {
            *e = rm::calculus::substitute(e, name, &Expr::Num(v))
        }
        a.condition(format!("{name} = {v}"));
    }
    let vars: BTreeSet<_> = exprs.iter().flat_map(names).collect();
    let v = q.variable.clone().unwrap_or_else(|| {
        if vars.len() == 1 {
            vars.first().unwrap().clone()
        } else {
            "x".into()
        }
    });
    if v.is_empty()
        || !v.starts_with(char::is_alphabetic)
        || !v.chars().all(|c| c.is_alphanumeric() || c == '_')
        || matches!(v.as_str(), "pi" | "π" | "e")
    {
        return Err(fail(Reason::Syntax, "Geçersiz değişken adı"));
    }
    rm::evaluation_scope::check_variable_binding(&v).map_err(|s| fail(Reason::Syntax, s))?;
    if (q.variable.is_some()
        || matches!(
            q.task,
            Task::Derivative | Task::Integral | Task::Definite | Task::Minimize | Task::Limit
        ))
        && q.bindings.contains_key(&v)
    {
        return Err(fail(
            Reason::Contradiction,
            "Bilinmeyene sabit değer atanmış",
        ));
    }
    a.variable = v;
    if q.task == Task::Auto || q.task == Task::Equation && matches!(exprs[0], Expr::Compare(..)) {
        q.task = match &exprs[0] {
            Expr::Equation(..) => Task::Equation,
            Expr::Compare(..) => Task::Inequality,
            _ if vars.is_empty() => Task::Evaluate,
            _ => Task::Simplify,
        };
    }
    a.task = q.task;
    if !matches!(q.task, Task::Equation | Task::Inequality | Task::System)
        && matches!(exprs[0], Expr::Compare(..) | Expr::Equation(..))
    {
        return Err(fail(Reason::UnsupportedForm, "Skaler ifade gerekli"));
    }
    if matches!(
        q.task,
        Task::Equation | Task::Minimize | Task::Definite | Task::Limit | Task::Inequality
    ) && vars.iter().any(|v| *v != a.variable)
    {
        return Err(fail(
            Reason::MissingParameter,
            "Serbest parametreleri bindings ile belirtin",
        ));
    }
    if q.task == Task::Evaluate && !vars.is_empty() {
        return Err(fail(Reason::MissingParameter, "Değişken değeri gerekli"));
    }
    if q.variable.is_none() && vars.len() > 1 && matches!(q.task, Task::Derivative | Task::Integral)
    {
        return Err(fail(Reason::MissingParameter, "İşlem değişkenini belirtin"));
    }
    Ok(exprs)
}
pub(super) fn accepts(set: &[Assumption], x: f64) -> bool {
    set.iter().all(|p| match p {
        Real => x.is_finite(),
        Positive => x > 0.,
        Negative => x < 0.,
        NonNegative => x >= 0.,
        NonZero => x != 0.,
        Integer => x.fract() == 0.,
        Even => x % 2. == 0.,
        Odd => x.abs() % 2. == 1.,
    })
}
fn context(q: &Request, a: &mut Answer, es: &[Expr]) -> Run<AssumptionContext> {
    let mut ctx = AssumptionContext::new();
    if q.domain != Domain::Real && q.task != Task::Equation {
        return Err(fail(
            Reason::UnsupportedDomain,
            "Bu işlem gerçel sayılarda destekleniyor",
        ));
    }
    if q.domain == Domain::Complex && !q.assumptions.is_empty() {
        return Err(fail(
            Reason::UnsupportedDomain,
            "Karmaşık köklerde işaret varsayımı desteklenmiyor",
        ));
    }
    for (v, props) in &q.assumptions {
        if !q.bindings.contains_key(v)
            && !es.iter().any(|e| names(e).contains(v))
            && v != &a.variable
        {
            return Err(fail(Reason::Syntax, "İfadede olmayan değişken"));
        }
        for &p in props {
            ctx.assume(v, p);
            a.condition(format!("{v}: {p:?}"));
        }
        if ctx.has(v, Even) && ctx.has(v, Odd)
            || ctx.has(v, Negative) && ctx.has(v, NonNegative)
            || q.bindings.get(v).is_some_and(|&x| !accepts(props, x))
        {
            return Err(fail(Reason::Contradiction, "Çelişkili varsayım veya değer"));
        }
        if !q.bindings.contains_key(v)
            && !matches!(
                q.task,
                Task::Simplify | Task::Equation | Task::Integral | Task::Derivative
            )
        {
            return Err(fail(
                Reason::UnsupportedDomain,
                "Bu yöntemde varsayım uygulanamıyor",
            ));
        }
    }
    if q.bounds.is_some() && !matches!(q.task, Task::Definite | Task::Minimize)
        || q.point.is_some() && q.task != Task::Limit
    {
        return Err(fail(
            Reason::Syntax,
            "Bu işlem için fazladan sınır veya nokta",
        ));
    }
    for e in es {
        check_power_budget(e)?;
        restrictions(e, a)?
    }
    Ok(ctx)
}
pub(super) fn restrictions(e: &Expr, a: &mut Answer) -> Run {
    use Expr::*;
    match e {
        Div(u, v) => {
            if rm::eval_exact_big_rational(v, &HashMap::new()).is_some_and(|x| x.is_zero())
                || rm::poly::UniPoly::from_expr(v, &a.variable).is_some_and(|p| p.is_zero())
            {
                return Err(fail(Reason::Domain, "Sıfıra bölme"));
            }
            if !names(v).is_empty() {
                a.condition(format!("{} ≠ 0", tex(v)))
            }
            restrictions(u, a)?;
            restrictions(v, a)?
        }
        Call(f, x) => {
            let cond = match f.as_str() {
                "ln" | "log" => Some(format!("{} > 0", tex(x))),
                "sqrt" => Some(format!("{} ≥ 0", tex(x))),
                "tan" => Some(format!("cos({}) ≠ 0", tex(x))),
                "arcsin" | "arccos" => Some(format!("|{}| ≤ 1", tex(x))),
                _ => None,
            };
            if let Some(c) = cond {
                if names(x).is_empty() && rm::eval(e, &HashMap::new()).is_err() {
                    return Err(fail(Reason::Domain, c));
                }
                if !names(x).is_empty() {
                    a.condition(c)
                }
            }
            restrictions(x, a)?
        }
        Pow(x, y) => {
            if let Expr::Num(n) = **y {
                if n < 0. {
                    a.condition(format!("{} ≠ 0", tex(x)))
                }
                if n.fract() != 0. && a.domain == Domain::Real {
                    a.condition(format!("{} ≥ 0", tex(x)))
                }
            }
            restrictions(x, a)?;
            restrictions(y, a)?
        }
        Add(u, v) | Sub(u, v) | Mul(u, v) | Equation(u, v) | Compare(u, _, v) => {
            restrictions(u, a)?;
            restrictions(v, a)?
        }
        Neg(x) | Abs(x) | Factorial(x) => restrictions(x, a)?,
        CallMulti(_, xs) => {
            for x in xs {
                restrictions(x, a)?
            }
        }
        Var(_) | Num(_) | ExactInt(_) => {}
        _ => {
            return Err(fail(
                Reason::UnsupportedForm,
                "Bu ifade türü henüz yönlendirilemiyor",
            ));
        }
    }
    Ok(())
}
pub(super) fn dispatch(q: &mut Request, a: &mut Answer, tree: Option<Expr>) -> Run {
    let es = if let Some(e) = tree {
        prepare_trees(q, a, vec![e])?
    } else {
        prepare(q, a)?
    };
    a.step(format!("Sınıflandırma: {:?}", a.task));
    let ctx = context(q, a, &es)?;
    match q.task {
        Task::Equation => roots::equation(&es[0], q, a),
        Task::Inequality => {
            let Expr::Compare(l, op, r) = &es[0] else {
                return Err(fail(Reason::Syntax, "Eşitsizlik gerekli"));
            };
            if let Some(s) = linear_comparison(l, *op, r, &a.variable) {
                a.step("Doğrusal eşitsizlik, tam kesirle sınır ve işaret");
                a.success(s, Evidence::Exact);
                return Ok(());
            }
            a.step("İşaret tablosu");
            let result =
                rm::solve_exact::solve_inequality_chart(l, *op, r, &a.variable).map_err(missing)?;
            a.success(result, Evidence::Unchecked);
            a.partial(Reason::Unverified, "Aralık uçları bağımsız doğrulanmadı");
            Ok(())
        }
        Task::System => {
            if !es.iter().all(|e| matches!(e, Expr::Equation(..))) {
                return Err(fail(Reason::Syntax, "Denklem sistemi gerekli"));
            }
            a.step("Denklem sistemi");
            if let Some(values) = linear_system(&es) {
                a.step("Rasyonel eliminasyon ve her denklemde kesin yerine koyma");
                for e in &es {
                    let Expr::Equation(l, r) = e else {
                        unreachable!()
                    };
                    let lhs = rm::eval_exact_big_rational(l, &values);
                    if lhs.is_none() || lhs != rm::eval_exact_big_rational(r, &values) {
                        return Err(fail(Reason::FailedCheck, "Sistem sağlanmadı"));
                    }
                }
                a.assignments = values
                    .into_iter()
                    .map(|(k, v)| (k, v.to_string()))
                    .collect();
                let text = a
                    .assignments
                    .iter()
                    .map(|(k, v)| format!("{k} = {v}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                a.success(text, Evidence::Exact);
                return Ok(());
            }
            let s = rm::solve_exact::solve_system(&es).map_err(missing)?;
            a.success(s, Evidence::Unchecked);
            a.partial(Reason::Unverified, "Sistem sonucu ayrıca doğrulanmalı");
            Ok(())
        }
        Task::Ode => {
            if !q.bindings.is_empty() {
                return Err(fail(
                    Reason::UnsupportedForm,
                    "ODE bağlaması desteklenmiyor",
                ));
            }
            let sol =
                rm::dsolve_latex(&q.input, None, q.variable.as_deref(), &[]).map_err(missing)?;
            a.step(sol.method);
            a.success(tex(&sol.solution), Evidence::Unchecked);
            a.partial(
                Reason::Unverified,
                "Genel çözümün eksiksizliği doğrulanmadı",
            );
            Ok(())
        }
        _ => analysis::compute(&es[0], q, a, &ctx),
    }
}

fn linear_comparison(l: &Expr, op: rm::CmpOp, r: &Expr, var: &str) -> Option<String> {
    let p =
        rm::poly::UniPoly::from_expr(&Expr::Sub(Box::new(l.clone()), Box::new(r.clone())), var)?;
    if p.degree() != 1 {
        return None;
    }
    let boundary = (-p.coeffs[0] / p.coeffs[1])?;
    let sign = if p.coeffs[1].num < 0 {
        match op {
            rm::CmpOp::Lt => ">",
            rm::CmpOp::Le => ">=",
            rm::CmpOp::Gt => "<",
            rm::CmpOp::Ge => "<=",
            _ => op.code_op(),
        }
    } else {
        op.code_op()
    };
    Some(format!("{var} {sign} {boundary}"))
}
fn linear_system(es: &[Expr]) -> Option<HashMap<String, rm::BigRational>> {
    let vars: BTreeSet<_> = es.iter().flat_map(names).collect();
    if vars.len() != es.len() || vars.len() > 32 {
        return None;
    }
    let mut rows = vec![];
    let mut rhs = vec![];
    for e in es {
        let Expr::Equation(l, r) = e else { return None };
        let p = rm::poly::MultiPoly::from_expr(&Expr::Sub(l.clone(), r.clone()))?;
        if p.terms
            .keys()
            .any(|term| term.len() > 1 || term.values().any(|&n| n > 1))
        {
            return None;
        }
        let coeff = |key| {
            p.terms
                .get(&key)
                .copied()
                .unwrap_or(rm::Rational::from_int(0))
        };
        rows.push(
            vars.iter()
                .map(|v| coeff(BTreeMap::from([(v.clone(), 1)])))
                .collect(),
        );
        rhs.push(-coeff(BTreeMap::new()));
    }
    let m = rm::linalg::RationalMatrix::new(rows).ok()?;
    let values = m.solve_linear_system(&rhs).ok()?;
    Some(
        vars.into_iter()
            .zip(values.into_iter().map(rm::BigRational::from_rational))
            .collect(),
    )
}

/// Avoid expanding nested powers before the polynomial solver can inspect the degree.
fn check_power_budget(e: &Expr) -> Run<u32> {
    use Expr::*;
    let size = match e {
        Pow(x, y) => {
            check_power_budget(y)?;
            let base = check_power_budget(x)?;
            match **y {
                Num(n) if (0.0..=24.).contains(&n) => base.saturating_mul(n as u32),
                _ => base,
            }
        }
        Add(x, y) | Sub(x, y) | Equation(x, y) | Compare(x, _, y) => {
            check_power_budget(x)?.max(check_power_budget(y)?)
        }
        Div(x, y) | Mul(x, y) => check_power_budget(x)?.saturating_add(check_power_budget(y)?),
        Abs(x) | Neg(x) | Factorial(x) | Call(_, x) => check_power_budget(x)?,
        CallMulti(_, xs) => {
            for x in xs {
                check_power_budget(x)?;
            }
            1
        }
        _ => 1,
    };
    if size > 512 {
        return Err(fail(
            Reason::ResourceLimit,
            "İç içe üsler işlem sınırını aşıyor",
        ));
    }
    Ok(size)
}
