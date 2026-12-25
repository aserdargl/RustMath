use super::*;
pub(super) fn kalman(args: &[&str], a: &mut Answer) -> Run {
    let &[data, init, var, q, r] = args else {
        return Err(syntax());
    };
    let (mut x, mut p, q, r) = (num(init)?, num(var)?, num(q)?, num(r)?);
    if p < 0. || q < 0. || r <= 0. {
        return Err(domain());
    }
    let mut results = vec![];
    for (i, z) in data.split(';').enumerate() {
        p = finite(p + q)?;
        let mut k = 0.;
        if z.trim() != "?" {
            k = p / finite(p + r)?;
            x += k * (num(z)? - x);
            p = (1. - k).powi(2) * p + k * k * r;
        }
        results.push(vec![i as f64, x, p, k]);
    }
    rows(
        a,
        "Kalman, rastgele yürüyüş",
        "İndis, durum, varyans, kazanç",
        results,
    )
}
// Conditional innovations. Initial errors are zero. The coefficients
// are intercept, p AR lags and q MA lags, in that order.
fn errors(y: &[f64], b: &[f64], p: usize) -> Run<Vec<f64>> {
    let mut e = vec![0.; y.len()];
    for i in p..y.len() {
        let mut fit = b[0];
        for j in 0..p {
            fit += b[1 + j] * y[i - j - 1]
        }
        for (j, c) in b[1 + p..].iter().take(i).enumerate() {
            fit += c * e[i - j - 1]
        }
        e[i] = finite(y[i] - fit)?;
    }
    Ok(e)
}
fn fit(y: &[f64], p: usize, q: usize) -> Run<Vec<f64>> {
    // Without MA terms the conditional objective is linear least squares.
    // Avoid a spurious convergence failure when the cost stops changing
    // within one floating-point ulp.
    if q == 0 {
        if p == 0 {
            return Ok(vec![moments(y)?.0]);
        }
        let design = (p..y.len())
            .map(|i| {
                std::iter::once(1.)
                    .chain((0..p).map(|j| y[i - 1 - j]))
                    .collect()
            })
            .collect();
        return rm::Matrix::new(design)
            .and_then(|m| m.solve_least_squares(&y[p..]))
            .map_err(|_| failed());
    }
    let n = 1 + p + q;
    let mut b = vec![0.; n];
    b[0] = moments(y)?.0;
    let mut lambda = 1e-4;
    for _ in 0..120 {
        rm::limits::tick();
        let e = errors(y, &b, p)?;
        let cost = finite(dot(&e, &e))?;
        let mut h = rm::Matrix::zeros(n, n);
        let mut g = vec![0.; n];
        let mut jac = vec![vec![0.; n]; y.len()];
        for i in p..y.len() {
            let mut row = vec![-1.];
            row.extend((0..p).map(|j| -y[i - j - 1]));
            row.extend((0..q).map(|j| if i > j { -e[i - j - 1] } else { 0. }));
            for j in 0..q.min(i) {
                for (r, d) in row.iter_mut().zip(&jac[i - j - 1]) {
                    *r -= b[1 + p + j] * d
                }
            }
            for j in 0..n {
                g[j] -= e[i] * row[j];
                for k in 0..n {
                    h.data[j][k] += row[j] * row[k]
                }
            }
            jac[i] = row;
        }
        if dot(&g, &g).sqrt() <= 1e-9 * (1. + cost) {
            return Ok(b);
        }
        for (j, row) in h.data.iter_mut().enumerate() {
            row[j] += lambda * (1. + row[j])
        }
        let d = h.solve_linear_system(&g).map_err(|_| failed())?;
        let test = b.iter().zip(&d).map(|(x, k)| x + k).collect::<Vec<_>>();
        if let Ok(next) = errors(y, &test, p) {
            let loss = dot(&next, &next);
            if loss < cost {
                b = test;
                if cost - loss <= 1e-12 * (1. + cost) {
                    return Ok(b);
                }
                lambda *= 0.3;
                continue;
            }
        }
        lambda *= 10.;
        if lambda > 1e14 {
            break;
        }
    }
    Err(failed())
}
pub(super) fn arima(args: &[&str], a: &mut Answer) -> Run {
    let &[s, p, d, q, h] = args else {
        return Err(syntax());
    };
    let (p, d, q, h) = (nat(p, 0, 6)?, nat(d, 0, 2)?, nat(q, 0, 4)?, nat(h, 1, 256)?);
    let mut y = vector(s)?;
    if y.len() <= d + 2 * p + q + 2 {
        return Err(syntax());
    }
    let mut levels = vec![];
    for _ in 0..d {
        levels.push(*y.last().unwrap());
        y = y.windows(2).map(|r| r[1] - r[0]).collect();
    }
    let b = fit(&y, p, q)?;
    let mut e = errors(&y, &b, p)?;
    let rmse = (dot(&e, &e) / (y.len() - p) as f64).sqrt();
    let mut forecast = vec![];
    for _ in 0..h {
        let mut z = b[0];
        for j in 0..p {
            z += b[1 + j] * y[y.len() - j - 1]
        }
        for j in 0..q {
            z += b[1 + p + j] * e[e.len() - j - 1]
        }
        y.push(z);
        e.push(0.);
        for l in levels.iter_mut().rev() {
            *l += z;
            z = *l
        }
        forecast.push(z)
    }
    rows(
        a,
        "ARIMA, koşullu kareler toplamı",
        "Tahminler / sabit, AR ve MA katsayıları / RMSE",
        vec![forecast, b, vec![rmse]],
    )
}
