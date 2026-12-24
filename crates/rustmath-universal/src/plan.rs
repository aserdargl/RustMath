use super::*;
use Assumption::*;

pub(super) fn arguments(s: &str) -> Run<Vec<&str>> {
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
        if matches!(op, "optimize" | "certified") {
            let mut parsed = q.clone();
            optimization::unpack(op, &arguments(body)?, &mut parsed)?;
            *q = parsed;
            return Ok(());
        }
        if let Some(task) = data::operation(op) {
            q.task = task;
            return Ok(());
        }
        if let Some(task) = advanced::operation(op) {
            let args = arguments(body)?;
            let mut parsed = q.clone();
            advanced::unpack(&mut parsed, task, &args)?;
            *q = parsed;
            return Ok(());
        }
        let task = match op {
            "solve" => Task::Equation,
            "diff" => Task::Derivative,
            "integrate" => Task::Integral,
            "limit" => Task::Limit,
            "simplify" => Task::Simplify,
            "minimize" => Task::Minimize,
            "global_minimize" => Task::GlobalMinimize,
            "maximize" => Task::Maximize,
            "ode" => Task::Ode,
            "ode_system" => Task::OdeSystem,
            "pdsolve" | "pde" => Task::Pde,
            _ => return Ok(()),
        };
        let args = arguments(body)?;
        let num = |s: &str| {
            s.parse::<f64>()
                .ok()
                .filter(|x| x.is_finite())
                .ok_or_else(|| fail(Reason::Syntax, "Sonlu sayı gerekli"))
        };
        let extended = |s: &str| match s {
            "inf" | "+inf" | "∞" | "+∞" => Ok(f64::INFINITY),
            "-inf" | "-∞" => Ok(f64::NEG_INFINITY),
            _ => num(s),
        };
        let mut t = task;
        match (task, args.len()) {
            (Task::Equation, 4)
            | (Task::Integral, 4)
            | (Task::Minimize | Task::GlobalMinimize | Task::Maximize, 4) => {
                if q.bounds.is_some() {
                    return Err(fail(Reason::Syntax, "İki kez sınır girildi"));
                }
                q.bounds = Some(if task == Task::Integral {
                    [extended(args[2])?, extended(args[3])?]
                } else {
                    [num(args[2])?, num(args[3])?]
                });
                if task == Task::Integral {
                    t = Task::Definite
                }
            }
            (Task::Limit, 3) => {
                if q.point.is_some() {
                    return Err(fail(Reason::Syntax, "İki limit noktası"));
                }
                let (at, dir) = if let Some(p) = args[2].strip_suffix('+') {
                    (p, Direction::Right)
                } else if let Some(p) = args[2].strip_suffix('-') {
                    (p, Direction::Left)
                } else {
                    (args[2], Direction::Both)
                };
                if dir != Direction::Both {
                    if q.direction != Direction::Both && q.direction != dir {
                        return Err(fail(Reason::Contradiction, "Limit yönleri çelişiyor"));
                    }
                    q.direction = dir;
                }
                q.point = Some(extended(at)?);
            }
            (Task::Ode | Task::OdeSystem | Task::Pde, 1..=17) => {
                if args.len() > 1 {
                    if !q.initial_conditions.is_empty() {
                        return Err(fail(Reason::Syntax, "Başlangıç koşulları iki kez girildi"));
                    }
                    q.initial_conditions = args[1..].iter().map(|s| s.to_string()).collect();
                }
            }
            (Task::Equation | Task::Simplify | Task::Derivative | Task::Integral, 1..=2) => {}
            _ => return Err(fail(Reason::Syntax, "İşlem argümanları geçersiz")),
        }
        if args.len() >= 2 && !matches!(task, Task::Ode | Task::OdeSystem | Task::Pde) {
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
    if q.optimization.is_some() && matches!(q.task, Task::Minimize | Task::Auto) {
        q.task = Task::Optimize;
    }
    if q.task != Task::Optimize && q.optimization.is_some()
        || q.task != Task::Certified && q.rounding.is_some()
    {
        return Err(fail(Reason::Syntax, "İşlem seçenekleri uyumsuz"));
    }
    a.task = q.task;
    advanced::validate(q)?;
    if matches!(
        q.task,
        Task::Ode
            | Task::Certified
            | Task::OdeSystem
            | Task::Pde
            | Task::Matrix
            | Task::Sets
            | Task::Units
            | Task::Nabla
            | Task::Random
            | Task::Probability
            | Task::Statistics
    ) {
        return Ok(vec![]);
    }
    let exprs = if matches!(
        q.task,
        Task::System | Task::Jacobian | Task::Divergence | Task::Curl
    ) {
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
            Task::Derivative
                | Task::Integral
                | Task::Definite
                | Task::Minimize
                | Task::GlobalMinimize
                | Task::Maximize
                | Task::Limit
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
        Task::Equation
            | Task::Minimize
            | Task::GlobalMinimize
            | Task::Maximize
            | Task::Definite
            | Task::Limit
            | Task::Inequality
    ) && vars.iter().any(|v| *v != a.variable)
        && !(q.task == Task::Equation && q.variable.is_some() && vars.contains(&a.variable))
    {
        return Err(fail(
            Reason::MissingParameter,
            "Serbest parametreleri bindings ile belirtin",
        ));
    }
    if q.task == Task::Evaluate && !vars.is_empty() {
        return Err(fail(Reason::MissingParameter, "Değişken değeri gerekli"));
    }
    if q.variable.is_none()
        && vars.len() > 1
        && matches!(q.task, Task::Derivative | Task::Integral | Task::Apart)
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
    if !q.initial_conditions.is_empty()
        && !matches!(q.task, Task::Ode | Task::OdeSystem | Task::Pde)
        || q.direction != Direction::Both && q.task != Task::Limit
    {
        return Err(fail(
            Reason::Syntax,
            "İşlemle uyumsuz yön veya başlangıç koşulu",
        ));
    }
    if q.bounds.is_some()
        && !matches!(
            q.task,
            Task::Definite
                | Task::Minimize
                | Task::GlobalMinimize
                | Task::Maximize
                | Task::Equation
        )
        || q.point.is_some()
            && !matches!(
                q.task,
                Task::OdeSystem | Task::Limit | Task::Taylor | Task::Laurent
            )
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
            let exponent = match y.as_ref() {
                Num(n) => Some(*n),
                Neg(arg) => {
                    if let Num(n) = **arg {
                        Some(-n)
                    } else {
                        None
                    }
                }
                _ => None,
            };
            if let Some(n) = exponent {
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
    if advanced::handles(q.task) {
        return advanced::compute(q, a, &es);
    }
    match q.task {
        Task::Equation => {
            let result = roots::equation(&es[0], q, a);
            if q.domain == Domain::Real
                && !q.assumptions.contains_key(&a.variable)
                && (result.is_ok() || matches!(result, Err((Reason::IncompleteSearch, _))))
                && exact::certify_roots(&es[0], q, a)?
            {
                return Ok(());
            }
            result
        }
        Task::Inequality => {
            let Expr::Compare(l, op, r) = &es[0] else {
                return Err(fail(Reason::Syntax, "Eşitsizlik gerekli"));
            };
            if let Some(s) = linear_comparison(l, *op, r, &a.variable) {
                a.step("Doğrusal eşitsizlik, tam kesirle sınır ve işaret");
                a.success(s, Evidence::Exact);
                return Ok(());
            }
            if let Some(s) = exact::signs(l, *op, r, &a.variable) {
                a.step("Tam çarpanlara ayırma ve kök katlılıklarından işaret denetimi");
                let empty = s == r"\emptyset";
                a.success(s, Evidence::Exact);
                if empty {
                    a.status = Status::NoSolution;
                }
                return Ok(());
            }
            a.step("İşaret tablosu");
            checks::inequality(l, *op, r, a)
        }
        Task::System if es.iter().any(|e| matches!(e, Expr::Compare(..))) => {
            if es.len() > 32 {
                return Err(fail(Reason::ResourceLimit, "En fazla 32 kısıt"));
            }
            if es.iter().any(|e| match e {
                Expr::Compare(l, _, r) | Expr::Equation(l, r) => {
                    rm::poly::MultiPoly::from_expr(&Expr::Sub(l.clone(), r.clone())).is_none()
                }
                _ => true,
            }) {
                return Err(fail(Reason::UnsupportedForm, "Polinom kısıtları gerekli"));
            }
            if let Some((var, result)) = linear_intersection(&es) {
                a.variable = var;
                a.step("Kesin doğrusal sınırların ve açık uçların kesişimi");
                let empty = result == r"\emptyset";
                a.success(result, Evidence::Exact);
                if empty {
                    a.status = Status::NoSolution;
                }
                return Ok(());
            }
            a.step("Eşitsizlik kesişimi ve polinom bölge ayrıştırması");
            let result = rm::cad::solve_inequalities(&es).map_err(missing)?;
            a.success(result, Evidence::Unchecked);
            a.partial(Reason::Unverified, "Bölge sınırları bağımsız doğrulanmadı");
            Ok(())
        }
        Task::System => {
            if !es.iter().all(|e| matches!(e, Expr::Equation(..))) {
                return Err(fail(Reason::Syntax, "Denklem sistemi gerekli"));
            }
            a.step("Denklem sistemi");
            if let Some(solution) = linear_system(&es) {
                let values = match solution {
                    Linear::Unique(values) => values,
                    Linear::Empty => {
                        a.step("Genişletilmiş matris çelişkisi büyük rasyonellerle doğrulandı");
                        a.success("∅".into(), Evidence::Exact);
                        a.status = Status::NoSolution;
                        return Ok(());
                    }
                    Linear::Family(pivots, free) => {
                        a.step("Serbest değişkenler için başlangıç noktası ve baz vektörlerinde kesin sağlama");
                        a.condition(format!("{} ∈ ℝ", free.join(", ")));
                        a.assignments = pivots;
                        let mut rows: Vec<_> = a
                            .assignments
                            .iter()
                            .map(|(v, s)| format!("{v} = {s}"))
                            .collect();
                        rows.push(format!("{} ∈ ℝ", free.join(", ")));
                        a.success(rows.join(", "), Evidence::Exact);
                        return Ok(());
                    }
                };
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
            if checks::nonlinear(&es, a)? {
                return Ok(());
            }
            let s = rm::solve_exact::solve_system(&es).map_err(missing)?;
            a.success(s, Evidence::Unchecked);
            a.partial(Reason::Unverified, "Sistem sonucu ayrıca doğrulanmalı");
            Ok(())
        }
        Task::Optimize => optimization::compute(q, a, &es[0]),
        Task::Certified => optimization::certify(q, a),
        Task::OdeSystem | Task::Pde => differential::compute(q, a),
        Task::Ode => {
            if !q.bindings.is_empty() {
                return Err(fail(
                    Reason::UnsupportedForm,
                    "ODE bağlaması desteklenmiyor",
                ));
            }
            if q.initial_conditions.len() > 16 || q.initial_conditions.iter().any(|s| s.len() > 256)
            {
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
            let verified = symbolic == Some(true)
                || rm::ode::check_solution_samples(&expr, &func, var, &sol, &ics);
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
                        None if rm::ode::check_solution_samples(
                            &expr, &func, var, &branch, &ics,
                        ) =>
                        {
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
        _ => analysis::compute(&es[0], q, a, &ctx),
    }
}

fn linear_intersection(es: &[Expr]) -> Option<(String, String)> {
    use rm::CmpOp::*;
    let vars: BTreeSet<_> = es.iter().flat_map(names).collect();
    if vars.len() != 1 {
        return None;
    }
    let v = vars.into_iter().next()?;
    let mut lo = None;
    let mut hi = None;
    for e in es {
        let (l, op, r) = match e {
            Expr::Compare(l, op, r) => (l, *op, r),
            Expr::Equation(l, r) => (l, Eq, r),
            _ => return None,
        };
        let p = rm::poly::UniPoly::from_expr(&Expr::Sub(l.clone(), r.clone()), &v)?;
        if p.degree() != 1 || op == Ne {
            return None;
        }
        let x = (-p.coeffs[0] / p.coeffs[1])?;
        let strict = matches!(op, Lt | Gt);
        let upper = matches!(op, Lt | Le) == (p.coeffs[1].num > 0);
        if (upper || op == Eq) && hi.is_none_or(|(b, _)| x < b || x == b && strict) {
            hi = Some((x, strict));
        }
        if (!upper || op == Eq) && lo.is_none_or(|(b, _)| x > b || x == b && strict) {
            lo = Some((x, strict));
        }
    }
    let sign = |strict| if strict { "<" } else { "<=" };
    let result = match (lo, hi) {
        (Some((l, a)), Some((h, b))) if l > h || l == h && (a || b) => r"\emptyset".into(),
        (Some((l, _)), Some((h, _))) if l == h => format!("{v} = {l}"),
        (Some((l, a)), Some((h, b))) => format!("{l} {} {v} {} {h}", sign(a), sign(b)),
        (Some((l, a)), None) => format!("{l} {} {v}", sign(a)),
        (None, Some((h, b))) => format!("{v} {} {h}", sign(b)),
        _ => return None,
    };
    Some((v, result))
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
enum Linear {
    Unique(HashMap<String, rm::BigRational>),
    Empty,
    Family(BTreeMap<String, String>, Vec<String>),
}
fn linear_system(es: &[Expr]) -> Option<Linear> {
    let vars: BTreeSet<_> = es.iter().flat_map(names).collect();
    if vars.is_empty() || es.len() > 64 || vars.len() > 32 {
        return None;
    }
    let mut rows: Vec<Vec<rm::Rational>> = vec![];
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
    for (row, y) in rows.iter_mut().zip(rhs) {
        row.push(y);
    }
    let (reduced, _) = rm::linalg::RationalMatrix::new(rows.clone())
        .ok()?
        .rref()
        .ok()?;
    let n = vars.len();
    if reduced
        .data
        .iter()
        .any(|r| r[..n].iter().all(|x| x.is_zero()) && !r[n].is_zero())
    {
        let big = rows
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(rm::BigRational::from_rational)
                    .collect()
            })
            .collect();
        let (check, _) = rm::linalg::BigRationalMatrix::new(big).ok()?.rref().ok()?;
        return check
            .data
            .iter()
            .any(|r| r[..n].iter().all(|x| x.is_zero()) && !r[n].is_zero())
            .then_some(Linear::Empty);
    }
    if !exact::affine(&rows, &reduced.data, n)? {
        return None;
    }
    let vars: Vec<_> = vars.into_iter().collect();
    let mut values = HashMap::new();
    let mut pivots = BTreeMap::new();
    for row in reduced.data {
        let Some(j) = row.iter().position(|k| !k.is_zero()) else {
            continue;
        };
        if j == n {
            return Some(Linear::Empty);
        }
        let mut rhs = row[n].to_string();
        for i in j + 1..n {
            if !row[i].is_zero() {
                rhs.push_str(&format!(" - ({})*{}", row[i], vars[i]));
            }
        }
        values.insert(vars[j].clone(), rm::BigRational::from_rational(row[n]));
        pivots.insert(vars[j].clone(), rhs);
    }
    if values.len() == n {
        return Some(Linear::Unique(values));
    }
    let free = vars
        .into_iter()
        .filter(|v| !values.contains_key(v))
        .collect();
    Some(Linear::Family(pivots, free))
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
