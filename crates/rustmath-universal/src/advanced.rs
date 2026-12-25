use super::*;
use Task::*;
use rm::{calculus as calc, matrix_expr::MatValue, transforms as tr, verify::Certainty};

const OPS: &[(&str, Task)] = &[
    ("ask", Question),
    ("eng", Engineering),
    ("control", Control),
    ("learn", Learning),
    ("signal", Signal),
    ("tensor", TensorOps),
    ("field", FieldSolve),
    ("dynamics", Dynamics),
    ("quad", Quadrature),
    ("algebra", Algebra),
    ("f4", F4),
    ("f5", F5),
    ("audit", Audit),
    ("enclose", Enclose),
    ("smart", Smart),
    ("explain", Explain),
    ("proof", Proof),
    ("science", Science),
    ("numeric", Numerics),
    ("global", GlobalSearch),
    ("flow_exact", ExactFlow),
    ("bdf", Bdf),
    ("radau", Radau),
    ("dae_index1", IndexOne),
    ("dde", Dde),
    ("sde", Sde),
    ("parabolic", Parabolic),
    ("parabolic2d", Parabolic2d),
    ("chebyshev_bvp", SpectralBvp),
    ("adaptive_fem", AdaptiveFem),
    ("phase", Phase),
    ("bifurcation", Bifurcation),
    ("groebner", Groebner),
    ("eliminate", Eliminate),
    ("rootof", RootOf),
    ("asymptotic", Asymptotic),
    ("cad", Cad),
    ("continue_complex", Continuation),
    ("factor", Factor),
    ("expand", Expand),
    ("apart", Apart),
    ("sets", Sets),
    ("units", Units),
    ("divergence", Divergence),
    ("curl", Curl),
    ("laplacian", Laplacian),
    ("nabla", Nabla),
    ("random", Random),
    ("probability", Probability),
    ("statistics", Statistics),
    ("matrix", Matrix),
    ("gradient", Gradient),
    ("jacobian", Jacobian),
    ("hessian", Hessian),
    ("mlimit", MultiLimit),
    ("taylor", Taylor),
    ("laurent", Laurent),
    ("laplace", Laplace),
    ("ilaplace", InverseLaplace),
    ("fourier", Fourier),
    ("ifourier", InverseFourier),
    ("ztrans", ZTransform),
    ("iztrans", InverseZTransform),
    ("mellin", Mellin),
    ("hankel", Hankel),
];
pub(super) fn operation(name: &str) -> Option<Task> {
    OPS.iter().find(|(n, _)| *n == name).map(|(_, t)| *t)
}
pub(super) fn handles(t: Task) -> bool {
    OPS.iter().any(|(_, k)| *k == t)
}
pub(super) fn raw(t: Task) -> bool {
    symbolic::handles(t)
        || physics::handles(t)
        || matches!(
            t,
            Question
                | Engineering
                | Control
                | Learning
                | Signal
                | TensorOps
                | FieldSolve
                | Quadrature
                | Numerics
                | GlobalSearch
                | Explain
                | Proof
                | Science
                | Audit
                | Enclose
                | Smart
        )
}
fn syntax() -> Fault {
    fail(
        Reason::Syntax,
        "İşlem argümanlarını ve boyutlarını kontrol edin",
    )
}
pub(super) fn unpack(q: &mut Request, task: Task, args: &[&str]) -> Run {
    if !q.variables.is_empty()
        || !q.coordinates.is_empty()
        || q.order.is_some()
        || q.point.is_some()
    {
        return Err(syntax());
    }
    q.task = task;
    if raw(task) {
        q.input = args.join(",");
        return Ok(());
    }
    q.input = args[0].into();
    let number = |s: &str| {
        s.parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(syntax)
    };
    match (task, args.len()) {
        (
            Matrix | Sets | Units | Nabla | Random | Probability | Statistics | Factor | Expand
            | Apart,
            1,
        ) => {}
        (Factor | Expand | Apart, 2) => {
            if q.variable.as_deref().is_some_and(|v| v != args[1]) {
                return Err(syntax());
            }
            q.variable = Some(args[1].into());
        }
        (Gradient | Jacobian | Hessian | Divergence | Curl | Laplacian, 2..=9) => {
            q.variables = args[1..].iter().map(|s| s.to_string()).collect()
        }
        (MultiLimit, 5..=17) if args.len() % 2 == 1 => {
            for pair in args[1..].as_chunks::<2>().0 {
                q.variables.push(pair[0].into());
                q.coordinates.push(number(pair[1])?);
            }
        }
        (Taylor | Laurent, 4) => {
            if q.variable.as_deref().is_some_and(|v| v != args[1]) {
                return Err(syntax());
            }
            q.variable = Some(args[1].into());
            q.point = Some(number(args[2])?);
            q.order = Some(args[3].parse().map_err(|_| syntax())?);
        }
        (
            Laplace | InverseLaplace | Fourier | InverseFourier | ZTransform | InverseZTransform
            | Mellin,
            3,
        )
        | (Hankel, 4) => {
            q.variables = vec![args[1].into(), args[2].into()];
            if task == Hankel {
                q.order = Some(args[3].parse().map_err(|_| syntax())?);
            }
        }
        _ => return Err(syntax()),
    }
    Ok(())
}
pub(super) fn validate(q: &Request) -> Run {
    if q.task != MultiLimit && !q.coordinates.is_empty()
        || !matches!(q.task, OdeSystem | Taylor | Laurent | Hankel) && q.order.is_some()
    {
        return Err(syntax());
    }
    let n = q.variables.len();
    let valid = match q.task {
        t if raw(t) => {
            n == 0
                && q.variable.is_none()
                && q.bindings.is_empty()
                && q.assumptions.is_empty()
                && q.bounds.is_none()
                && q.initial_conditions.is_empty()
                && q.point.is_none()
                && q.direction == Direction::Both
        }
        Divergence | Curl => {
            (1..=8).contains(&n) && (q.task != Curl || n == 3) && q.input.split(';').count() == n
        }
        Optimize => (1..=16).contains(&n) && q.bindings.is_empty(),
        Certified => n == 0 && q.variable.is_none() && q.bindings.is_empty(),
        Laplacian => (1..=8).contains(&n),
        OdeSystem => {
            n == 0
                && q.order.is_none_or(|k| (1..=16).contains(&k))
                && q.point.is_none_or(f64::is_finite)
        }
        Factor | Expand | Apart => n == 0,
        Matrix | Sets | Units | Nabla | Random | Probability | Statistics => {
            n == 0 && q.variable.is_none() && q.bindings.is_empty()
        }
        Gradient | Jacobian | Hessian => {
            (1..=8).contains(&n) && (q.task != Jacobian || q.input.matches(';').count() < 8)
        }
        MultiLimit => {
            (2..=8).contains(&n)
                && q.coordinates.len() == n
                && q.coordinates.iter().all(|x| x.is_finite())
        }
        Taylor | Laurent => {
            n == 0 && q.order.is_some_and(|k| k <= 16) && q.point.is_none_or(f64::is_finite)
        }
        Hankel => n == 2 && q.order.is_some_and(|k| k <= 16),
        t if handles(t) => n == 2,
        _ => n == 0,
    };
    if !valid
        || n > 0 && q.variable.is_some()
        || q.variables.iter().collect::<BTreeSet<_>>().len() != n
    {
        return Err(syntax());
    }
    for v in &q.variables {
        if !v.starts_with(char::is_alphabetic)
            || !v.chars().all(|c| c.is_alphanumeric() || c == '_')
            || matches!(v.as_str(), "e" | "pi" | "π")
            || q.bindings.contains_key(v)
            || rm::evaluation_scope::check_variable_binding(v).is_err()
        {
            return Err(syntax());
        }
    }
    Ok(())
}
fn matrix(q: &Request, a: &mut Answer) -> Run {
    a.step("Matris programı ve boyut denetimi");
    let result =
        rm::matrix_expr::evaluate_matrix_program(&q.input, &HashMap::new()).map_err(missing)?;
    match &result {
        MatValue::Scalar(e) => {
            a.value = rm::eval(e, &HashMap::new()).ok().filter(|v| v.is_finite());
            a.expression = Some(e.clone());
        }
        MatValue::Matrix(rows) => a.components = entries(rows),
        MatValue::Named(_) => {}
    }
    let mut verified = checks::matrix(&q.input, &result, a)?;
    if !verified && a.value == Some(0.) && singular_integer_matrix(&q.input) == Some(true) {
        a.step("Küçük tamsayı determinantı kofaktörlerle sıfır olarak doğrulandı");
        verified = true;
    }
    a.success(
        result.to_latex(),
        if verified {
            Evidence::Numeric
        } else {
            Evidence::Unchecked
        },
    );
    if !verified {
        a.partial(Reason::Unverified, "Matris sonucu bağımsız doğrulanmadı");
    }
    Ok(())
}
// A zero floating determinant alone is not evidence of singularity.
fn singular_integer_matrix(input: &str) -> Option<bool> {
    let body = input
        .trim()
        .strip_prefix(r"\det\begin{pmatrix}")?
        .strip_suffix(r"\end{pmatrix}")?;
    let rows: Vec<Vec<i128>> = body
        .split(r"\\")
        .map(|r| {
            r.split('&')
                .map(|x| {
                    x.trim()
                        .parse::<i64>()
                        .ok()
                        .filter(|x| x.unsigned_abs() <= 1_000_000_000)
                        .map(i128::from)
                })
                .collect()
        })
        .collect::<Option<_>>()?;
    let det = match rows.as_slice() {
        [a, b] if a.len() == 2 && b.len() == 2 => a[0] * b[1] - a[1] * b[0],
        [a, b, c] if rows.iter().all(|r| r.len() == 3) => {
            a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0])
        }
        _ => return None,
    };
    Some(det == 0)
}
fn entries(rows: &[Vec<Expr>]) -> Vec<Vec<String>> {
    rows.iter().map(|r| r.iter().map(tex).collect()).collect()
}
fn derivatives(q: &Request, a: &mut Answer, es: &[Expr]) -> Run {
    let names: Vec<_> = q.variables.iter().map(String::as_str).collect();
    let mut sources = es.to_vec();
    let rows = match q.task {
        Gradient => vec![calc::gradient(&es[0], &names).map_err(missing)?],
        Jacobian => calc::jacobian(es, &names).map_err(missing)?,
        Hessian => {
            sources = calc::gradient(&es[0], &names).map_err(missing)?;
            calc::jacobian(&sources, &names).map_err(missing)?
        }
        _ => unreachable!(),
    };
    a.step("Her kısmi türevi iki adımlı merkezî farkla kontrol etme");
    let mut checked = true;
    for (e, row) in sources.iter().zip(&rows) {
        for (v, f) in names.iter().zip(row) {
            checked &= verification::samples(e, f, q, v, true)? >= 3;
        }
    }
    if q.task == Gradient {
        a.components = rows[0].iter().map(|e| vec![tex(e)]).collect();
        a.success(calc::gradient_to_latex(&rows[0]), Evidence::Sampled);
    } else {
        a.components = entries(&rows);
        a.success(calc::symbolic_matrix_to_latex(&rows), Evidence::Sampled);
    }
    if !checked {
        a.evidence = Evidence::Unchecked;
        a.partial(Reason::Unverified, "Yeterli örnek bulunamadı");
    }
    Ok(())
}
pub(super) fn compute(q: &Request, a: &mut Answer, es: &[Expr]) -> Run {
    if q.task == Question {
        return questions::answer(&q.input, a);
    }
    if q.task == Engineering {
        return engineering::command(q, a);
    }
    if matches!(q.task, Control | Learning) {
        return science::models(q, a);
    }
    if q.task == Signal {
        return signal::command(q, a);
    }
    if q.task == TensorOps {
        return tensor::command(q, a);
    }
    if q.task == FieldSolve {
        return pde::command(q, a);
    }
    if q.task == Quadrature {
        return quadrature::command(q, a);
    }
    if matches!(q.task, Audit | Enclose | Smart) {
        return assurance::command(q, a);
    }
    if matches!(q.task, Explain | Proof) {
        return proof::compute(q, a);
    }
    if q.task == Science {
        return science::compute(q, a);
    }
    if matches!(q.task, Numerics | GlobalSearch) {
        return numerics::compute(q, a);
    }
    if physics::handles(q.task) {
        return physics::compute(q, a);
    }
    if symbolic::handles(q.task) {
        return symbolic::compute(q, a);
    }
    a.variables = q.variables.clone();
    if let Some(v) = q.variables.first() {
        a.variable = v.clone();
    }
    match q.task {
        Matrix => return matrix(q, a),
        Sets | Units => return operations::physical_or_set(q, a),
        Nabla => return operations::nabla(q, a),
        Random => return data::random(q, a),
        Probability | Statistics => return data::compute(q, a),
        _ => {}
    }
    if es
        .iter()
        .any(|e| matches!(e, Expr::Equation(..) | Expr::Compare(..)))
    {
        return Err(syntax());
    }
    let e = &es[0];
    match q.task {
        Factor | Expand | Apart => return operations::algebra(q, a, e),
        Divergence | Laplacian | Curl => return operations::vector(q, a, es),
        Gradient | Jacobian | Hessian => return derivatives(q, a, es),
        MultiLimit => {
            a.step("Çok değişkenli limit ve yaklaşım yolları");
            if rm::poly::MultiPoly::from_expr(e).is_some()
                && names(e).iter().all(|v| q.variables.contains(v))
            {
                let env: Option<HashMap<_, _>> = q
                    .variables
                    .iter()
                    .zip(&q.coordinates)
                    .map(|(v, x)| Some((v.clone(), rm::BigRational::from_f64_exact(*x)?)))
                    .collect();
                if let Some(y) = env
                    .and_then(|values| rm::eval_exact_big_rational(e, &values))
                    .and_then(|r| r.to_rational())
                {
                    a.step("Polinom sürekliliği ve kesin yerine koyma");
                    exact::scalar(a, y);
                    return Ok(());
                }
            }
            if let Some(y) = symbolic::weighted_limit(q, e) {
                a.step("Ağırlıklı derecelerle tüm yaklaşım yollarında kalan sıfıra gider");
                exact::scalar(a, y);
                return Ok(());
            }
            let path = checks::paths(q, e, a)?;
            if a.status == Status::NoSolution {
                return Ok(());
            }
            let limit = calc::multivariable_limit(e, &q.variables, &q.coordinates);
            a.value = match &limit {
                calc::LimitResult::Finite(v) => Some(*v),
                calc::LimitResult::Symbolic(x) => rm::eval(x, &HashMap::new()).ok(),
                calc::LimitResult::Undefined(s) => return Err(missing(s.clone())),
                _ => None,
            };
            if let Some(expected) = path
                && a.value
                    .is_none_or(|z| (expected.to_f64() - z).abs() > 1e-8 * (1. + z.abs()))
            {
                return Err(fail(
                    Reason::FailedCheck,
                    "Yol limitleri ile sonuç uyuşmadı",
                ));
            }
            a.success(
                limit.to_latex(),
                if path.is_some() {
                    Evidence::Sampled
                } else {
                    Evidence::Unchecked
                },
            );
            a.partial(
                Reason::Unverified,
                "Tüm yaklaşım yolları için bağımsız ispat yok",
            );
            return Ok(());
        }
        Taylor | Laurent => {
            let order = q.order.ok_or_else(syntax)?;
            let at = q.point.unwrap_or(0.);
            if q.bindings.contains_key(&a.variable) {
                return Err(syntax());
            }
            let poly = if q.task == Taylor {
                calc::taylor_series(e, &a.variable, at, order as usize)
            } else {
                calc::laurent_series(e, &a.variable, at, order as i32)
            }
            .map_err(missing)?;
            a.step(format!("Merkez {at}, kesme derecesi {order}"));
            a.success(tex(&poly), Evidence::Symbolic);
            checks::series(e, &poly, order, at, a);
            a.expression = Some(poly);
            return Ok(());
        }
        _ => {}
    }
    let (v, w) = (&q.variables[0], &q.variables[1]);
    if names(e).contains(w) {
        return Err(fail(
            Reason::Contradiction,
            "Dönüşüm hedefi girdide kullanılmış",
        ));
    }
    let mut strip = None;
    let image = match q.task {
        Laplace => tr::laplace(e, v, w),
        InverseLaplace => tr::inverse_laplace(e, v, w),
        Fourier => tr::fourier(e, v, w),
        InverseFourier => tr::inverse_fourier(e, v, w),
        ZTransform => tr::z_transform(e, v, w),
        InverseZTransform => tr::inverse_z_transform(e, v, w),
        Mellin => {
            let m = rm::transforms_mellin::mellin(e, v, w).map_err(missing)?;
            strip = Some(m.strip);
            a.condition(format!("{} < Re({w}) < {}", m.strip.0, m.strip.1));
            Ok(m.transform)
        }
        Hankel => rm::transforms_mellin::hankel(e, v, w, q.order.unwrap_or_default() as f64),
        _ => unreachable!(),
    }
    .map_err(missing)?;
    let check = match q.task {
        Laplace => rm::verify::laplace(e, &image, v, w).map_err(checked)?,
        InverseLaplace => rm::verify::laplace(&image, e, w, v).map_err(checked)?,
        _ => checks::transform(q, e, &image, strip, a)?,
    };
    let verified = matches!(check, Certainty::Checked | Certainty::Proven);
    a.step(format!("Dönüşüm {v} → {w}"));
    a.success(
        tex(&image),
        if verified {
            Evidence::Sampled
        } else {
            Evidence::Unchecked
        },
    );
    a.expression = Some(image);
    if !verified {
        a.partial(Reason::Unverified, "Dönüşüm bağımsız doğrulanmadı");
    }
    Ok(())
}
