use super::*;

/// Deterministic multistart, after exact elimination. A converged tuple is
/// evidence for that tuple only, including for positive-dimensional systems.
pub(super) fn search(es: &[Expr], a: &mut Answer) -> bool {
    let vars: Vec<_> = es
        .iter()
        .flat_map(names)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let n = vars.len();
    if !(1..=8).contains(&n) || es.len() > 16 {
        return false;
    }
    let residuals: Vec<_> = es
        .iter()
        .map(|e| match e {
            Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
            _ => unreachable!(),
        })
        .collect();
    let jac = rm::calculus::jacobian(
        &residuals,
        &vars.iter().map(String::as_str).collect::<Vec<_>>(),
    )
    .ok();
    let env = |x: &[f64]| {
        vars.iter()
            .cloned()
            .zip(x.iter().copied())
            .collect::<HashMap<_, _>>()
    };
    let eval = |x: &[f64]| {
        let point = env(x);
        residuals
            .iter()
            .map(|e| rm::eval(e, &point).unwrap_or(f64::NAN))
            .collect::<Vec<_>>()
    };
    let derivative = |x: &[f64]| {
        let point = env(x);
        jac.as_ref()?
            .iter()
            .map(|row| {
                row.iter()
                    .map(|e| rm::eval(e, &point).ok().filter(|d| d.is_finite()))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()
    };
    let mut starts = vec![vec![0.; n], vec![1.; n], vec![-1.; n]];
    for i in 0..n {
        for s in [-2., 2.] {
            let mut x = vec![0.5; n];
            x[i] = s;
            starts.push(x);
        }
    }
    let mut solutions = Vec::<Vec<f64>>::new();
    for start in &starts {
        let Ok(ans) = rm::solvers::solve_trust_region(eval, derivative, start, 1e-12, 1e-12, 64)
        else {
            continue;
        };
        if !ans.converged {
            continue;
        }
        let point = env(&ans.x);
        if !es.iter().all(|e| {
            let Expr::Equation(l, r) = e else {
                return false;
            };
            let (Ok(y), Ok(z)) = (rm::eval(l, &point), rm::eval(r, &point)) else {
                return false;
            };
            y.is_finite() && z.is_finite() && (y - z).abs() <= 1e-10 * (1. + y.abs().max(z.abs()))
        }) {
            continue;
        }
        if !solutions.iter().any(|row| {
            row.iter()
                .zip(&ans.x)
                .all(|(x, y)| (x - y).abs() <= 1e-9 * (1. + x.abs()))
        }) {
            a.step(format!(
                "Başlangıç {start:?}, {} adım, özgün sistem kalan normu {:.3e}",
                ans.iterations, ans.residual_norm
            ));
            solutions.push(ans.x);
        }
    }
    if solutions.is_empty() {
        return false;
    }
    a.variables = vars;
    a.components = solutions
        .iter()
        .map(|row| row.iter().map(f64::to_string).collect())
        .collect();
    let text = a
        .components
        .iter()
        .map(|row| format!("({}) ≈ ({})", a.variables.join(", "), row.join(", ")))
        .collect::<Vec<_>>()
        .join("; ");
    a.success(text, Evidence::Numeric);
    a.partial(
        Reason::IncompleteSearch,
        "Sayısal örnekler tüm dalları veya tekliği kanıtlamaz",
    );
    true
}
