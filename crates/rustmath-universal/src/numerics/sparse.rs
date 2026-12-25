use super::batch::dot;
use super::*;
/// Canonical square CSR. Input triples are zero-based. Duplicate entries are summed.
pub struct Sparse {
    offset: Vec<usize>,
    col: Vec<usize>,
    data: Vec<f64>,
}
#[derive(Debug)]
pub struct Iteration {
    pub vector: Vec<f64>,
    pub residual: f64,
    pub iterations: usize,
}
fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0f64, |r, v| r.hypot(*v))
}
fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (v, w) in y.iter_mut().zip(x) {
        *v += a * w
    }
}
impl Sparse {
    pub fn new(n: usize, entries: impl IntoIterator<Item = (usize, usize, f64)>) -> Option<Self> {
        if !(1..=2_000_000).contains(&n) {
            return None;
        }
        let mut t = BTreeMap::new();
        for (i, j, v) in entries {
            if i >= n || j >= n || !v.is_finite() {
                return None;
            }
            *t.entry((i, j)).or_insert(0.) += v;
        }
        let mut offset = vec![0; n + 1];
        let mut col = vec![];
        let mut data = vec![];
        for ((i, j), v) in t {
            if !v.is_finite() {
                return None;
            }
            if v != 0. {
                offset[i + 1] += 1;
                col.push(j);
                data.push(v)
            }
        }
        for i in 0..n {
            offset[i + 1] += offset[i]
        }
        Some(Self { offset, col, data })
    }
    fn n(&self) -> usize {
        self.offset.len() - 1
    }
    fn at(&self, i: usize, j: usize) -> f64 {
        let l = self.offset[i];
        self.col[l..self.offset[i + 1]]
            .binary_search(&j)
            .map_or(0., |p| self.data[l + p])
    }
    fn symmetric(&self) -> bool {
        (0..self.n()).all(|i| {
            (self.offset[i]..self.offset[i + 1]).all(|k| self.at(self.col[k], i) == self.data[k])
        })
    }
    fn mv(&self, x: &[f64]) -> Vec<f64> {
        self.offset
            .windows(2)
            .map(|r| (r[0]..r[1]).map(|k| self.data[k] * x[self.col[k]]).sum())
            .collect()
    }
    /// Jacobi-preconditioned CG for symmetric positive definite systems.
    pub fn cg(&self, b: &[f64], tol: f64, max: usize) -> Option<Iteration> {
        if !self.symmetric() {
            return None;
        }
        let diag = (0..self.n()).map(|i| self.at(i, i)).collect::<Vec<_>>();
        if diag.iter().any(|&v| v <= 0.) {
            return None;
        }
        self.solve(b, tol, max, Some(diag))
    }
    pub fn bicgstab(&self, b: &[f64], tol: f64, max: usize) -> Option<Iteration> {
        self.solve(b, tol, max, None)
    }
    fn solve(&self, b: &[f64], tol: f64, max: usize, diag: Option<Vec<f64>>) -> Option<Iteration> {
        let n = self.n();
        if b.len() != n || !tol.is_finite() || tol <= 0. || !norm(b).is_finite() {
            return None;
        }
        let goal = tol * (1. + norm(b));
        if !goal.is_finite() {
            return None;
        }
        let mut x = vec![0.; n];
        let mut r = b.to_vec();
        let mut p = x.clone();
        let mut v = x.clone();
        let (mut prev, mut alpha, mut omega) = (1., 1., 1.);
        for it in 0..=max {
            rm::limits::tick();
            if norm(&r) <= goal {
                let mut check = self.mv(&x);
                axpy(&mut check, -1., b);
                let residual = norm(&check);
                return (residual <= goal).then_some(Iteration {
                    vector: x,
                    residual,
                    iterations: it,
                });
            }
            if it == max {
                break;
            }
            if let Some(d) = &diag {
                let z = r.iter().zip(d).map(|(v, w)| v / w).collect::<Vec<_>>();
                let rho = dot(&r, &z);
                for i in 0..n {
                    p[i] = z[i] + rho / prev * p[i]
                }
                v = self.mv(&p);
                let denom = dot(&p, &v);
                if denom <= 0. {
                    return None;
                }
                alpha = rho / denom;
                axpy(&mut x, alpha, &p);
                axpy(&mut r, -alpha, &v);
                prev = rho;
            } else {
                let rho = dot(b, &r);
                if rho == 0. || omega == 0. {
                    return None;
                }
                let beta = rho / prev * alpha / omega;
                for i in 0..n {
                    p[i] = r[i] + beta * (p[i] - omega * v[i])
                }
                v = self.mv(&p);
                alpha = rho / dot(b, &v);
                axpy(&mut x, alpha, &p);
                axpy(&mut r, -alpha, &v);
                if norm(&r) > goal {
                    let t = self.mv(&r);
                    omega = dot(&t, &r) / dot(&t, &t);
                    axpy(&mut x, omega, &r);
                    axpy(&mut r, -omega, &t);
                }
                prev = rho
            }
            if !prev.is_finite() || !alpha.is_finite() || !omega.is_finite() {
                return None;
            }
        }
        None
    }
    /// Largest algebraic Ritz pair in a seeded Krylov subspace. The residual
    /// verifies an eigenpair, not that no larger eigenvalue was missed.
    pub fn lanczos(&self, steps: usize) -> Option<(f64, Iteration)> {
        let n = self.n();
        let m = steps.min(n);
        if m == 0 || m > 128 || n.checked_mul(m)? > 16_000_000 || !self.symmetric() {
            return None;
        }
        let mut q = (1..=n)
            .map(|i| ((i as f64) * ((1. + 5f64.sqrt()) / 2.)).sin())
            .collect::<Vec<_>>();
        let mut basis = vec![];
        let mut a = vec![vec![0.; m]; m];
        for k in 0..m {
            rm::limits::tick();
            let beta = norm(&q);
            if !beta.is_finite() {
                return None;
            }
            if beta == 0. {
                break;
            }
            for v in &mut q {
                *v /= beta
            }
            if k > 0 {
                a[k - 1][k] = beta;
                a[k][k - 1] = beta
            }
            let mut w = self.mv(&q);
            let d = dot(&w, &q);
            a[k][k] = d;
            basis.push(q);
            for _ in 0..2 {
                for u in &basis {
                    let t = dot(&w, u);
                    axpy(&mut w, -t, u)
                }
            }
            if norm(&w) <= 1e-14 * d.abs() {
                break;
            }
            q = w;
        }
        let k = basis.len();
        let mut v = vec![vec![0.; k]; k];
        for (i, r) in v.iter_mut().enumerate() {
            r[i] = 1.
        }
        // Diagonalize only the small symmetric projected problem.
        for _ in 0..40 {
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
        let i = (0..k).max_by(|&i, &j| a[i][i].total_cmp(&a[j][j]))?;
        let mut x = vec![0.; n];
        for (row, u) in v.iter().zip(basis) {
            axpy(&mut x, row[i], &u)
        }
        let scale = norm(&x);
        for y in &mut x {
            *y /= scale
        }
        let mut r = self.mv(&x);
        let lambda = dot(&r, &x);
        axpy(&mut r, -lambda, &x);
        let residual = norm(&r);
        (residual.is_finite() && lambda.is_finite()).then_some((
            lambda,
            Iteration {
                vector: x,
                residual,
                iterations: k,
            },
        ))
    }
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[n, entries, param] = args else {
        return Err(syntax());
    };
    let n = size(n, 10000)?;
    let mut triples = vec![];
    for s in entries.split(';') {
        let row = s.split(':').collect::<Vec<_>>();
        let [i, j, v] = row.as_slice() else {
            return Err(syntax());
        };
        triples.push((
            i.parse().map_err(|_| syntax())?,
            j.parse().map_err(|_| syntax())?,
            num(v)?,
        ))
    }
    let m = Sparse::new(n, triples).ok_or_else(syntax)?;
    if op == "lanczos" {
        let (lambda, r) = m.lanczos(size(param, 128)?).ok_or_else(failed)?;
        rows(
            a,
            vec![vec![lambda, r.residual], r.vector],
            "Lanczos, Ritz değeri ve artık normu",
        )?;
        a.value = Some(lambda);
        if r.residual > 1e-8 * (1. + lambda.abs()) {
            a.partial(Reason::NoConvergence, "Krylov altuzayını büyütün")
        }
    } else {
        let b = vector(param)?;
        let r = if op == "cg" {
            m.cg(&b, 1e-10, 4096)
        } else {
            m.bicgstab(&b, 1e-10, 4096)
        }
        .ok_or_else(failed)?;
        rows(a, vec![r.vector, vec![r.residual, r.iterations as f64]], op)?;
    }
    Ok(())
}
