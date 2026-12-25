use super::*;
use rm::search::{self, Outcome};

#[derive(Debug, Default, Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Algorithm {
    Bfgs,
    #[default]
    Lbfgs,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Optimization {
    pub initial: Vec<f64>,
    pub bounds: Vec<[f64; 2]>,
    pub constraints: Vec<String>,
    pub method: Algorithm,
    pub scale: bool,
    pub starts: usize,
    pub seed: u64,
    pub max_iterations: usize,
}
impl Default for Optimization {
    fn default() -> Self {
        Self {
            initial: vec![],
            bounds: vec![],
            constraints: vec![],
            method: Algorithm::Lbfgs,
            scale: true,
            starts: 1,
            seed: 42,
            max_iterations: 500,
        }
    }
}
#[derive(Debug, Serialize)]
pub struct OptimizationReport {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub global_certificate: Option<GlobalCertificate>,
    pub method: Algorithm,
    pub converged: bool,
    pub stop: String,
    pub projected_gradient_norm: f64,
    pub max_violation: f64,
    pub scaled_violation: f64,
    pub residuals: Vec<f64>,
    pub variable_scales: Vec<f64>,
    pub starts: usize,
    pub converged_starts: usize,
    pub best_start: usize,
    pub iterations: usize,
    pub evaluations: usize,
}
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RoundMode {
    HalfAway,
    #[default]
    HalfEven,
}
#[derive(Debug, Serialize)]
pub struct RoundReport {
    pub mode: RoundMode,
    pub digits: u32,
    pub certified: bool,
}
fn syntax() -> Fault {
    fail(
        Reason::Syntax,
        "Başlangıç değerlerini, sınırları veya işlem seçeneklerini kontrol edin",
    )
}
pub(super) fn unpack(op: &str, args: &[&str], q: &mut Request) -> Run {
    q.input = args[0].to_string();
    if op == "certified" {
        q.task = Task::Certified;
        if args.len() > 3 {
            return Err(syntax());
        }
        if let Some(n) = args.get(1) {
            q.digits = n.parse().map_err(|_| syntax())?;
        }
        if let Some(mode) = args.get(2) {
            if q.rounding.is_some() {
                return Err(syntax());
            }
            q.rounding = Some(match *mode {
                "half_even" => RoundMode::HalfEven,
                "half_away" => RoundMode::HalfAway,
                _ => return Err(syntax()),
            });
        }
    } else {
        q.task = Task::Optimize;
        if !q.variables.is_empty() || q.optimization.is_some() {
            return Err(syntax());
        }
        let mut opts = Optimization::default();
        for &arg in &args[1..] {
            if let Some(c) = arg
                .strip_prefix("constraint(")
                .and_then(|x| x.strip_suffix(')'))
            {
                opts.constraints.push(c.into());
            } else {
                let (v, x) = arg.split_once('=').ok_or_else(syntax)?;
                q.variables.push(v.trim().into());
                opts.initial.push(x.trim().parse().map_err(|_| syntax())?);
            }
        }
        q.optimization = Some(opts);
    }
    Ok(())
}

pub(super) fn certify(q: &Request, a: &mut Answer) -> Run {
    if q.digits > 1000 {
        return Err(fail(Reason::ResourceLimit, "En çok 1000 basamak"));
    }
    let mode = q.rounding.unwrap_or_default();
    a.step("Aralık uçlarında aynı ondalık yuvarlamayı zorunlu tutma");
    let result = rm::precision::evaluate_decimal_traced(
        &q.input,
        &HashMap::new(),
        q.digits,
        match mode {
            RoundMode::HalfAway => rm::Rounding::HalfAway,
            RoundMode::HalfEven => rm::Rounding::HalfEven,
        },
        &mut a.assurance.working_digits,
    );
    a.rounding = Some(RoundReport {
        mode,
        digits: q.digits,
        certified: result.is_ok(),
    });
    let text = result.map_err(|s| fail(Reason::Unverified, s))?;
    a.value = text.parse::<f64>().ok().filter(|v| v.is_finite());
    a.success(text, Evidence::Certified);
    Ok(())
}

pub(super) fn compute(q: &Request, a: &mut Answer, e: &Expr) -> Run {
    let opts = q.optimization.as_ref().ok_or_else(syntax)?;
    let n = q.variables.len();
    if opts.initial.len() != n
        || opts.initial.iter().any(|x| !x.is_finite())
        || !opts.bounds.is_empty() && opts.bounds.len() != n
        || opts.starts > 1 && opts.bounds.is_empty()
        || opts
            .bounds
            .iter()
            .zip(&opts.initial)
            .any(|([l, h], x)| !(*h - *l).is_finite() || l >= h || x < l || x > h)
        || !names(e).iter().all(|k| q.variables.contains(k))
    {
        return Err(syntax());
    }
    if !(1..=64).contains(&opts.starts)
        || !(1..=5000).contains(&opts.max_iterations)
        || opts.constraints.len() > 32
        || opts.constraints.iter().any(|s| s.len() > 512)
    {
        return Err(fail(
            Reason::ResourceLimit,
            "Başlatma, iterasyon veya kısıt sınırı aşıldı",
        ));
    }
    let config = rm::OptimizeOptions {
        method: match opts.method {
            Algorithm::Bfgs => rm::Method::Bfgs,
            Algorithm::Lbfgs => rm::Method::Lbfgs(10),
        },
        bounds: opts.bounds.iter().map(|[l, h]| (*l, *h)).collect(),
        max_iterations: opts.max_iterations,
        ..Default::default()
    };
    let mut points = vec![opts.initial.clone()];
    if opts.starts > 1 {
        points.extend(search::sample(&config.bounds, opts.starts - 1, opts.seed).map_err(missing)?);
    }
    a.step(format!(
        "{:?}, {} başlangıç, ölçekleme: {}",
        opts.method, opts.starts, opts.scale
    ));
    for c in &opts.constraints {
        a.condition(c.clone());
    }
    for (v, [l, h]) in q.variables.iter().zip(&opts.bounds) {
        a.condition(format!("{l} ≤ {v} ≤ {h}"));
    }
    // Run on this thread to retain the solver's cooperative cancellation scope.
    let report = search::multi_start(
        &q.input,
        &q.variables,
        &points,
        &opts.constraints,
        &config,
        opts.scale,
        1,
    )
    .map_err(|s| fail(Reason::Domain, s))?;
    let best = report.minimum();
    let (x, grad, scaled, residuals, stop, iters, evals) = match best {
        Outcome::Free(m) => (
            &m.x,
            m.projected_gradient_norm,
            0.,
            vec![],
            format!("{:?}", m.reason),
            m.iterations,
            m.evaluations,
        ),
        Outcome::Constrained(m) => (
            &m.x,
            m.projected_gradient_norm,
            m.max_violation,
            m.residuals.clone(),
            format!("{:?}", m.reason),
            m.inner_iterations,
            m.evaluations,
        ),
    };
    let env = q.variables.iter().cloned().zip(x.iter().copied()).collect();
    let value = rm::eval(e, &env).map_err(checked)?;
    if !value.is_finite()
        || !best.value().is_finite()
        || !grad.is_finite()
        || !scaled.is_finite()
        || residuals.iter().chain(x).any(|v| !v.is_finite())
        || (value - best.value()).abs() > 1e-8 * (1. + value.abs())
    {
        return Err(checked("Amaç fonksiyonu tekrar hesaplanamadı".into()));
    }
    let mut violation = 0_f64;
    for (s, r) in opts.constraints.iter().zip(&residuals) {
        let inequality = s.contains(['<', '>', '≤', '≥']);
        violation = violation.max(if inequality { r.max(0.) } else { r.abs() });
    }
    for ([l, h], v) in opts.bounds.iter().zip(x) {
        violation = violation.max(l - v).max(v - h);
    }
    let converged = best.converged();
    a.variables = q.variables.clone();
    a.assignments = q
        .variables
        .iter()
        .cloned()
        .zip(x.iter().map(f64::to_string))
        .collect();
    let certificate = convex::certify(q, e, opts, x);
    let method = certificate.as_ref().map(|c| c.method);
    a.optimization = Some(OptimizationReport {
        global_certificate: certificate,
        method: opts.method,
        converged,
        stop,
        projected_gradient_norm: grad,
        max_violation: violation,
        scaled_violation: scaled,
        residuals,
        variable_scales: report.variable_scales[report.best].clone(),
        starts: points.len(),
        converged_starts: report
            .trials
            .iter()
            .flatten()
            .filter(|r| r.converged())
            .count(),
        best_start: report.best,
        iterations: iters,
        evaluations: evals,
    });
    a.value = Some(value);
    a.form = Some(SolutionForm::Numerical);
    a.success(
        format!(
            "f ≈ {value}, {}",
            a.assignments
                .iter()
                .map(|(k, v)| format!("{k} ≈ {v}"))
                .collect::<Vec<_>>()
                .join(", ")
        ),
        Evidence::Numeric,
    );
    if let Some(method) = method {
        a.step(format!(
            "Küresel minimum denetimi ({method}), kesin nokta global_certificate alanında"
        ));
    } else {
        a.condition("Yerel aday, küresel eniyilik kanıtlanmadı".into());
    }
    if !converged {
        a.partial(Reason::NoConvergence, "Yakınsama sağlanamadı");
    } else if violation > 1e-6 {
        a.partial(Reason::Unverified, "Özgün ölçekte kısıt ihlali yüksek");
    }
    Ok(())
}
