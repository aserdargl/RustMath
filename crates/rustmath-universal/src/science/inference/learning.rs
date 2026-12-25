use super::*;
mod experiments;
mod sampler;
mod trees;
// Multivariate Gaussian posterior for y = X beta + independent noise.
fn bayes(args: &[&str]) -> Run<Table> {
    let &[x, y, mu, cov, var] = args else {
        return Err(syntax());
    };
    let x = mat(x)?;
    let (m, n) = x.shape();
    let (y, mu, cov, var) = (vecn(y, m)?, vecn(mu, n)?, mat(cov)?, num(var)?);
    require(var > 0. && cov.shape() == (n, n) && cov == cov.transpose())?;
    let p = cov.cholesky().ok_or_else(domain)?.inverse();
    let rhs = &p * mu + x.transpose() * y / var;
    let post = (p + x.transpose() * x / var)
        .cholesky()
        .ok_or_else(failed)?;
    let mut out = vec![post.solve(&rhs).as_slice().to_vec()];
    out.extend(table(&post.inverse()));
    Ok(out)
}
fn gp(args: &[&str]) -> Run<Table> {
    let &[x, y, test, length, scale, noise] = args else {
        return Err(syntax());
    };
    let (x, t, l, s, v) = (mat(x)?, mat(test)?, num(length)?, num(scale)?, num(noise)?);
    let n = x.nrows();
    require(
        n <= 384 && t.ncols() == x.ncols() && t.nrows() <= 1024 && l > 0. && s > 0. && v >= 0.,
    )?;
    let kernel = |i, j: usize, z: &M| s * (-0.5 * ((x.row(i) - z.row(j)) / l).norm_squared()).exp();
    let k = M::from_fn(n, n, |i, j| kernel(i, j, &x) + if i == j { v } else { 0. });
    let chol = k.cholesky().ok_or_else(failed)?;
    let alpha = chol.solve(&vecn(y, n)?);
    let mut out = vec![];
    for j in 0..t.nrows() {
        rm::limits::tick();
        let k = V::from_fn(n, |i, _| kernel(i, j, &t));
        let var = s - k.dot(&chol.solve(&k));
        require(var >= -1e-9 * s)?;
        out.push(vec![alpha.dot(&k), var.max(0.)])
    }
    Ok(out)
}
pub(super) fn compute(op: &str, args: &[&str]) -> Run<(&'static str, Table)> {
    Ok(match op {
        "bayes" => ("posterior mean / covariance", bayes(args)?),
        "hmc" | "nuts" => ("draws after warm-up", sampler::sample(op, args)?),
        "gp" => ("GP latent mean, variance", gp(args)?),
        "forest" | "boost" => ("regression predictions", trees::predict(op, args)?),
        "kmeans" => ("cluster, squared distance", kmeans(args)?),
        "pca" => ("variances / scores", pca(args)?),
        "anomaly" => ("robust z, flag", anomaly(args)?),
        "change" => ("segment start, end, mean", change(args)?),
        "ccd" | "surface" | "cv" => experiments::compute(op, args)?,
        _ => return Err(syntax()),
    })
}

fn kmeans(args: &[&str]) -> Run<Table> {
    let &[x, k, seed] = args else {
        return Err(syntax());
    };
    let x = mat(x)?;
    let (n, d) = x.shape();
    let k = nat(k, 1, n.min(64))?;
    let mut rng = noise(seed)?;
    let mut centers = M::zeros(k, d);
    let mut dist = vec![f64::INFINITY; n];
    let mut next = (rng.uniform() * n as f64) as usize;
    for j in 0..k {
        centers.row_mut(j).copy_from(&x.row(next));
        for (i, v) in dist.iter_mut().enumerate() {
            *v = v.min((x.row(i) - centers.row(j)).norm_squared())
        }
        if j + 1 < k {
            let mut target = dist.iter().sum::<f64>() * rng.uniform();
            next = dist
                .iter()
                .position(|v| {
                    target -= v;
                    target < 0.
                })
                .ok_or_else(failed)?;
        }
    }
    let mut labels = vec![k; n];
    for _ in 0..200 {
        rm::limits::tick();
        let mut sums = M::zeros(k, d);
        let mut counts = vec![0usize; k];
        let mut changed = false;
        for i in 0..n {
            let (j, v) = (0..k)
                .map(|j| (j, (x.row(i) - centers.row(j)).norm_squared()))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .ok_or_else(failed)?;
            changed |= labels[i] != j;
            labels[i] = j;
            dist[i] = v;
            counts[j] += 1;
            for a in 0..d {
                sums[(j, a)] += x[(i, a)]
            }
        }
        if !changed {
            return Ok(labels
                .iter()
                .zip(dist)
                .map(|(&i, v)| vec![i as f64, v])
                .collect());
        }
        for (j, &count) in counts.iter().enumerate() {
            require(count > 0)?;
            sums.row_mut(j).scale_mut(1. / count as f64)
        }
        centers = sums;
    }
    Err(failed())
}
fn pca(args: &[&str]) -> Run<Table> {
    let &[x, k] = args else { return Err(syntax()) };
    let mut x = mat(x)?;
    let n = x.nrows();
    require(n > 1)?;
    let k = nat(k, 1, x.ncols().min(n - 1))?;
    for mut col in x.column_iter_mut() {
        let m = col.mean();
        col.add_scalar_mut(-m)
    }
    let svd =
        nalgebra::linalg::SVD::try_new(x.clone(), false, true, 1e-14, 1000).ok_or_else(failed)?;
    let mut out = vec![
        svd.singular_values
            .iter()
            .take(k)
            .map(|v| v * v / (n - 1) as f64)
            .collect(),
    ];
    out.extend(table(
        &(x * svd.v_t.ok_or_else(failed)?.rows(0, k).transpose()),
    ));
    Ok(out)
}
fn median(mut x: Vec<f64>) -> f64 {
    x.sort_by(f64::total_cmp);
    x[x.len() / 2].midpoint(x[(x.len() - 1) / 2])
}
fn anomaly(args: &[&str]) -> Run<Table> {
    let &[x, t] = args else { return Err(syntax()) };
    let (x, t) = (vector(x)?, num(t)?);
    let m = median(x.clone());
    let mad = median(x.iter().map(|v| (v - m).abs()).collect());
    require(mad > 0. && t > 0.)?;
    Ok(x.iter()
        .map(|v| {
            let z = 0.6744897501960817 * (v - m) / mad;
            vec![z, f64::from(z.abs() >= t)]
        })
        .collect())
}
// Optimal partition under a constant penalty per change, Welford SSE.
fn change(args: &[&str]) -> Run<Table> {
    let &[x, penalty, min] = args else {
        return Err(syntax());
    };
    let (x, p) = (vector(x)?, num(penalty)?);
    let n = x.len();
    let min = nat(min, 1, n)?;
    require(p > 0. && n <= 4096)?;
    let mut cost = vec![f64::INFINITY; n + 1];
    cost[0] = -p;
    let mut prev = vec![(0, 0.); n + 1];
    for end in min..=n {
        rm::limits::tick();
        let (mut mean, mut sse) = (0., 0.);
        for i in (0..end).rev() {
            let delta = x[i] - mean;
            mean += delta / (end - i) as f64;
            sse += delta * (x[i] - mean);
            let c = cost[i] + sse + p;
            if end - i >= min && c < cost[end] {
                cost[end] = c;
                prev[end] = (i, mean)
            }
        }
    }
    require(cost[n].is_finite())?;
    let mut out = vec![];
    let mut j = n;
    while j > 0 {
        let (i, m) = prev[j];
        out.push(vec![i as f64, j as f64, m]);
        j = i
    }
    out.reverse();
    Ok(out)
}
