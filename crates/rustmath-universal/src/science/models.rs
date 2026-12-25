use super::*;
fn metrics(y: &[f64], fit: &[f64]) -> Run<Vec<f64>> {
    let (mean, _) = moments(y)?;
    let sst = y.iter().map(|v| (v - mean).powi(2)).sum::<f64>();
    let sse = y.iter().zip(fit).map(|(u, v)| (u - v).powi(2)).sum::<f64>();
    let mut row = vec![(sse / y.len() as f64).sqrt()];
    if sst > 0. {
        row.push(1. - sse / sst)
    }
    Ok(row)
}
// Augment the design matrix, leaving the intercept unpenalized.
pub(super) fn ridge(args: &[&str], a: &mut Answer) -> Run {
    let &[src, target, lambda] = args else {
        return Err(syntax());
    };
    let mut x = matrix(src)?;
    let mut y = vector(target)?;
    let l = num(lambda)?;
    let n = x.len();
    let p = x[0].len();
    if n != y.len() || l < 0. || n < 2 {
        return Err(domain());
    }
    for r in &mut x {
        r.insert(0, 1.)
    }
    if l > 0. {
        for j in 1..=p {
            let mut r = vec![0.; p + 1];
            r[j] = l.sqrt();
            x.push(r);
            y.push(0.)
        }
    }
    let m = rm::Matrix::new(x).map_err(|_| failed())?;
    let b = m.solve_least_squares(&y).map_err(|_| failed())?;
    let fitted = m
        .data
        .iter()
        .take(n)
        .map(|r| dot(&b, r))
        .collect::<Vec<_>>();
    rows(
        a,
        "Ridge, SVD",
        "Sabit ve eğimler / RMSE ve tanımlıysa R² / tahminler",
        vec![b, metrics(&y[..n], &fitted)?, fitted],
    )
}
pub(super) fn fit(args: &[&str], a: &mut Answer) -> Run {
    let &[model, x, y, start] = args else {
        return Err(syntax());
    };
    let (xs, ys) = (vector(x)?, vector(y)?);
    let (mut vars, b) = numerics::tape::bounds(start)?;
    if vars.iter().any(|v| v == "x")
        || b.iter().any(|v| v.lo != v.hi)
        || xs.len() != ys.len()
        || xs.len() <= b.len()
    {
        return Err(syntax());
    }
    let initial = b.iter().map(|v| v.lo).collect::<Vec<_>>();
    vars.insert(0, "x".into());
    let f = Tape::new(model, &vars)?;
    let predict = |x: f64, b: &[f64]| f.value(&[&[x][..], b].concat());
    for &x in &xs {
        predict(x, &initial)?;
    }
    let r = rm::fit_nonlinear_least_squares(
        |x, b| predict(x, b).unwrap_or(f64::NAN),
        &xs,
        &ys,
        &initial,
        150,
    )
    .map_err(|_| failed())?;
    let fitted = xs
        .iter()
        .map(|&x| predict(x, &r.params))
        .collect::<Run<Vec<_>>>()?;
    let score = metrics(&ys, &fitted)?;
    let converged = r.converged || score[0] == 0.;
    a.variables = vars[1..].to_vec();
    a.step(format!("{} iterasyon", r.iterations));
    rows(
        a,
        "Levenberg–Marquardt",
        "Parametreler / RMSE ve tanımlıysa R² / tahminler",
        vec![r.params, score, fitted],
    )?;
    if !converged {
        a.partial(Reason::NoConvergence, "Yakınsama sağlanmadı")
    }
    Ok(())
}
// Normalize to a correlation matrix before checking semidefiniteness.
// A zero pivot in a PSD Schur complement requires a zero residual column.
fn covariance(m: &[Vec<f64>]) -> Run {
    let n = m.len();
    if m[0].len() != n {
        return Err(syntax());
    }
    let mut h = vec![vec![0.; n]; n];
    for i in 0..n {
        for j in 0..n {
            if m[i][i] < 0. || m[i][j] != m[j][i] {
                return Err(domain());
            }
            if m[i][i] == 0. || m[j][j] == 0. {
                if m[i][j] != 0. {
                    return Err(domain());
                }
            } else {
                h[i][j] = finite(m[i][j] / m[i][i].sqrt() / m[j][j].sqrt())?
            }
        }
    }
    for j in 0..n {
        let p = h[j][j];
        if p < -1e-12 {
            return Err(domain());
        }
        if p <= 0. {
            if h[j][j + 1..].iter().any(|v| v.abs() > 1e-12) {
                return Err(domain());
            }
            continue;
        }
        for i in j + 1..n {
            for k in j + 1..n {
                h[i][k] = finite(h[i][k] - h[i][j] * h[j][k] / p)?
            }
        }
    }
    Ok(())
}
pub(super) fn delta(args: &[&str], a: &mut Answer) -> Run {
    let &[s, at, cov] = args else {
        return Err(syntax());
    };
    let (vars, means) = numerics::tape::bounds(at)?;
    let cov = matrix(cov)?;
    if vars.len() != cov.len() || means.iter().any(|v| v.lo != v.hi) {
        return Err(syntax());
    }
    covariance(&cov)?;
    let f = Tape::new(s, &vars)?;
    let gradient = f.gradient(&means.iter().map(|v| v.lo).collect::<Vec<_>>(), true)?;
    let g = &gradient[1..];
    let contributions = cov
        .iter()
        .zip(g)
        .map(|(r, d)| dot(r, g) * d)
        .collect::<Vec<_>>();
    let var = finite(contributions.iter().sum())?;
    if var < -1e-12 * contributions.iter().map(|v| v.abs()).sum::<f64>() {
        return Err(domain());
    }
    let var = var.max(0.);
    a.variables = vars;
    a.step("Birinci derece yaklaşım, varyans ∇fᵀΣ∇f");
    rows(
        a,
        "Delta yöntemi",
        "Merkez, standart belirsizlik, varyans / duyarlılıklar / işaretli varyans katkıları",
        vec![
            vec![gradient[0], var.sqrt(), var],
            g.to_vec(),
            contributions,
        ],
    )
}
