use super::*;
use rm::Matrix;
fn valid(a: &Matrix) -> bool {
    a.rows > 0
        && a.cols > 0
        && a.data.len() == a.rows
        && a.data
            .iter()
            .all(|r| r.len() == a.cols && r.iter().all(|x| x.is_finite()))
}
/// Cache-blocked matrix multiplication with disjoint output row ownership.
pub fn blocked_mul(a: &Matrix, b: &Matrix, tile: usize, jobs: usize) -> Option<Matrix> {
    if !valid(a)
        || !valid(b)
        || a.cols != b.rows
        || !(1..=256).contains(&tile)
        || !(1..=32).contains(&jobs)
        || a.rows.checked_mul(b.cols)? > 32_000_000
    {
        return None;
    }
    let mut out = Matrix::zeros(a.rows, b.cols);
    let work = |start: usize, dst: &mut [Vec<f64>]| {
        for (block, rs) in dst.chunks_mut(tile).enumerate() {
            for k0 in (0..a.cols).step_by(tile) {
                for j in (0..b.cols).step_by(tile) {
                    let end = (j + tile).min(b.cols);
                    for (i, row) in rs.iter_mut().enumerate() {
                        let left = &a.data[start + block * tile + i];
                        for (k, &x) in left.iter().enumerate().skip(k0).take(tile) {
                            for (y, v) in row[j..end].iter_mut().zip(&b.data[k][j..end]) {
                                *y += x * v
                            }
                        }
                    }
                }
            }
        }
    };
    #[cfg(not(target_family = "wasm"))]
    if jobs > 1 {
        let chunk = a.rows.div_ceil(jobs);
        std::thread::scope(|scope| {
            for (i, rs) in out.data.chunks_mut(chunk).enumerate() {
                let f = &work;
                scope.spawn(move || f(i * chunk, rs));
            }
        })
    } else {
        work(0, &mut out.data)
    }
    #[cfg(target_family = "wasm")]
    work(0, &mut out.data);
    valid(&out).then_some(out)
}
fn matrix(s: &str) -> Run<Matrix> {
    let data = s.split('|').map(vector).collect::<Run<Vec<_>>>()?;
    Matrix::new(data).map_err(|_| syntax())
}

pub(super) fn jacobi(a: &mut [Vec<f64>], k: usize) -> Vec<Vec<f64>> {
    let mut v = vec![vec![0.; k]; k];
    for (i, r) in v.iter_mut().enumerate() {
        r[i] = 1.
    }
    // Diagonalize only the small symmetric projected problem.
    for _ in 0..40 {
        rm::limits::tick();
        let mut changed = false;
        for i in 0..k {
            for j in i + 1..k {
                let z = a[i][j];
                if z.abs() <= 1e-15 * (a[i][i].abs() + a[j][j].abs()) {
                    continue;
                }
                changed = true;
                let theta = 0.5 * (2. * z).atan2(a[j][j] - a[i][i]);
                let (s, c) = theta.sin_cos();
                for row in a.iter_mut().take(k).chain(v.iter_mut()) {
                    (row[i], row[j]) = (c * row[i] - s * row[j], s * row[i] + c * row[j]);
                }
                for l in 0..k {
                    (a[i][l], a[j][l]) = (c * a[i][l] - s * a[j][l], s * a[i][l] + c * a[j][l])
                }
                a[i][j] = 0.;
                a[j][i] = 0.;
            }
        }
        if !changed {
            break;
        }
    }

    v
}
/// Symmetric A, symmetric positive definite B. Return (λ, B-normalized x, residual).
pub fn generalized_eigen(a: &Matrix, b: &Matrix) -> Option<Vec<(f64, Vec<f64>, f64)>> {
    let n = a.rows;
    if n > 128
        || [a, b].iter().any(|m| {
            !valid(m)
                || m.rows != n
                || m.cols != n
                || (0..n).any(|i| (0..i).any(|j| m.data[i][j] != m.data[j][i]))
        })
    {
        return None;
    }
    let l = b.cholesky().ok()?;
    // Two triangular solves form L^-1 A L^-T without constructing an inverse.
    let forward = |mut x: Matrix| {
        for i in 0..n {
            for j in 0..n {
                let sum = (0..i).map(|k| l.data[i][k] * x.data[k][j]).sum::<f64>();
                x.data[i][j] = (x.data[i][j] - sum) / l.data[i][i];
            }
        }
        x
    };
    let mut h = forward(forward(a.clone()).transpose());
    if !valid(&h) {
        return None;
    }
    let q = jacobi(&mut h.data, n);
    let mut pairs = Vec::with_capacity(n);
    for k in 0..n {
        let lambda = h.data[k][k];
        let mut x = vec![0.; n];
        for i in (0..n).rev() {
            x[i] = (q[i][k] - (i + 1..n).map(|j| l.data[j][i] * x[j]).sum::<f64>()) / l.data[i][i];
        }
        let mut residual = 0f64;
        let mut scale = 0f64;
        for i in 0..n {
            let (p, r) = (
                batch::dot(&a.data[i], &x),
                lambda * batch::dot(&b.data[i], &x),
            );
            residual = residual.hypot(p - r);
            scale = scale.hypot(p.abs() + r.abs());
        }
        if !residual.is_finite() || residual > 1e-9 * (1. + scale) {
            return None;
        }
        pairs.push((lambda, x, residual))
    }
    pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
    Some(pairs)
}
pub struct LowRank {
    pub u: Matrix,
    pub singular: Vec<f64>,
    pub vt: Matrix,
    pub error: f64,
}
fn orthogonal(x: Matrix) -> Option<Matrix> {
    let mut cols: Vec<Vec<f64>> = vec![];
    for mut w in x.transpose().data {
        let norm = |w: &[f64]| w.iter().fold(0f64, |r, x| r.hypot(*x));
        let initial = norm(&w);
        for _ in 0..2 {
            for q in &cols {
                let c = batch::dot(q, &w);
                for (y, v) in w.iter_mut().zip(q) {
                    *y -= c * v
                }
            }
        }
        let r = norm(&w);
        if !r.is_finite() {
            return None;
        }
        if r <= 1e-13 * initial {
            continue;
        }
        for y in &mut w {
            *y /= r
        }
        cols.push(w)
    }
    Some(Matrix::new(cols).ok()?.transpose())
}
/// Gaussian range finder with oversampling and stabilized power iterations.
pub fn randomized_svd(a: &Matrix, rank: usize, powers: usize, seed: u64) -> Option<LowRank> {
    if !valid(a) || rank == 0 || rank > a.rows.min(a.cols) || rank > 128 || powers > 8 {
        return None;
    }
    let k = (rank + 6).min(a.rows).min(a.cols);
    if a.rows.max(a.cols).checked_mul(k)? > 8_000_000 {
        return None;
    }
    if a.data.iter().flatten().all(|v| *v == 0.) {
        let mut u = Matrix::zeros(a.rows, rank);
        let mut vt = Matrix::zeros(rank, a.cols);
        for i in 0..rank {
            u.data[i][i] = 1.;
            vt.data[i][i] = 1.
        }
        return Some(LowRank {
            u,
            vt,
            singular: vec![0.; rank],
            error: 0.,
        });
    }
    let mut rng = physics::Noise(seed);
    let mut omega = Matrix::zeros(a.cols, k);
    for x in omega.data.iter_mut().flatten() {
        *x = rng.normal()
    }
    let mut q = orthogonal(blocked_mul(a, &omega, 32, 1)?)?;
    for _ in 0..powers {
        rm::limits::tick();
        let z = orthogonal(blocked_mul(&q.transpose(), a, 32, 1)?.transpose())?;
        q = orthogonal(blocked_mul(a, &z, 32, 1)?)?
    }
    let small = blocked_mul(&q.transpose(), a, 32, 1)?;
    let (mut left, mut singular, mut vt) = small.svd().ok()?;
    let r = rank.min(singular.len());
    singular.truncate(r);
    vt.data.truncate(r);
    vt.rows = r;
    for row in &mut left.data {
        row.truncate(r)
    }
    left.cols = r;
    let u = blocked_mul(&q, &left, 32, 1)?;
    let mut error = 0f64;
    for (i, row) in a.data.iter().enumerate() {
        rm::limits::tick();
        for (j, value) in row.iter().enumerate() {
            let approx = (0..r)
                .map(|k| u.data[i][k] * singular[k] * vt.data[k][j])
                .sum::<f64>();
            error = error.hypot(value - approx)
        }
    }
    error.is_finite().then_some(LowRank {
        u,
        singular,
        vt,
        error,
    })
}
pub(super) fn command(op: &str, args: &[&str], out: &mut Answer) -> Run {
    let data = match (op, args) {
        ("blocked", [a, b, t, j]) => {
            blocked_mul(&matrix(a)?, &matrix(b)?, size(t, 256)?, size(j, 32)?)
                .ok_or_else(failed)?
                .data
        }
        ("geigen", [a, b]) => generalized_eigen(&matrix(a)?, &matrix(b)?)
            .ok_or_else(failed)?
            .into_iter()
            .map(|(v, x, r)| [vec![v, r], x].concat())
            .collect(),
        ("rsvd", [a, k, p, s]) => {
            let f = randomized_svd(
                &matrix(a)?,
                size(k, 128)?,
                p.parse().map_err(|_| syntax())?,
                s.parse().map_err(|_| syntax())?,
            )
            .ok_or_else(failed)?;
            out.estimated_error = Some(f.error);
            out.step(format!("σ, {} U rows, {} Vᵀ rows", f.u.rows, f.vt.rows));
            std::iter::once(f.singular)
                .chain(f.u.data)
                .chain(f.vt.data)
                .collect()
        }
        _ => return Err(syntax()),
    };
    rows(out, data, op)
}
