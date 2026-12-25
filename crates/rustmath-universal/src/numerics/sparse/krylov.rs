use super::*;
/// Q is stored by columns. A Q_m = Q H with a possible extra column in Q.
pub struct Arnoldi {
    pub q: Vec<Vec<f64>>,
    pub h: Vec<Vec<f64>>,
}
fn unit(mut v: Vec<f64>) -> Option<Vec<f64>> {
    let b = norm(&v);
    if b == 0. || !b.is_finite() {
        return None;
    }
    for x in &mut v {
        *x /= b
    }
    Some(v)
}
fn orthogonalize(q: &[Vec<f64>], w: &mut [f64]) -> Vec<f64> {
    let mut h = vec![0.; q.len() + 1];
    for _ in 0..2 {
        for (i, v) in q.iter().enumerate() {
            let c = dot(w, v);
            h[i] += c;
            axpy(w, -c, v)
        }
    }
    h[q.len()] = norm(w);
    h
}
impl Sparse {
    fn goal(&self, b: &[f64], tol: f64, max: usize) -> Option<f64> {
        let target = tol * (1. + norm(b));
        (b.len() == self.n() && tol > 0. && target.is_finite() && (1..=100000).contains(&max))
            .then_some(target)
    }
    pub(super) fn residual(&self, x: &[f64], b: &[f64]) -> Vec<f64> {
        let mut r = b.to_vec();
        axpy(&mut r, -1., &self.mv(x));
        r
    }
    /// Restarted right-preconditioned GMRES. Acceptance always uses b-Ax.
    pub fn gmres(
        &self,
        b: &[f64],
        tol: f64,
        max: usize,
        restart: usize,
        pre: Preconditioner,
    ) -> Option<Iteration> {
        let goal = self.goal(b, tol, max)?;
        let m = restart.min(self.n()).min(max);
        if m == 0 || m > 256 || m.checked_mul(self.n())? > 8_000_000 {
            return None;
        }
        let solver = self.precondition(pre)?;
        let mut x = vec![0.; self.n()];
        let mut iterations = 0;
        loop {
            let r = self.residual(&x, b);
            let beta = norm(&r);
            if beta <= goal {
                return Some(Iteration {
                    vector: x,
                    residual: beta,
                    iterations,
                });
            }
            if iterations >= max {
                return None;
            }
            let mut q = vec![unit(r)?];
            let mut z = vec![];
            let mut rotations: Vec<(f64, f64)> = vec![];
            let mut cols: Vec<Vec<f64>> = vec![];
            let mut rhs = vec![0.; m + 1];
            rhs[0] = beta;
            for j in 0..m.min(max - iterations) {
                rm::limits::tick();
                z.push(solver.solve(self, &q[j])?);
                let mut w = self.mv(&z[j]);
                let mut h = orthogonalize(&q, &mut w);
                let sub = h[j + 1];
                for (i, &(c, s)) in rotations.iter().enumerate() {
                    (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], -s * h[i] + c * h[i + 1]);
                }
                let d = h[j].hypot(sub);
                if d == 0. || !d.is_finite() {
                    return None;
                }
                let (c, s) = (h[j] / d, sub / d);
                h[j] = d;
                rotations.push((c, s));
                cols.push(h);
                rhs[j + 1] = -s * rhs[j];
                rhs[j] *= c;
                iterations += 1;
                if rhs[j + 1].abs() <= goal || sub == 0. {
                    break;
                }
                q.push(unit(w)?)
            }
            for i in (0..cols.len()).rev() {
                let y = rhs[i] / cols[i][i];
                for (k, r) in rhs[..i].iter_mut().enumerate() {
                    *r -= cols[i][k] * y
                }
                axpy(&mut x, y, &z[i]);
            }
        }
    }
    /// Symmetric indefinite systems, Lanczos recurrence with three search directions.
    pub fn minres(&self, b: &[f64], tol: f64, max: usize) -> Option<Iteration> {
        let goal = self.goal(b, tol, max)?;
        if !self.symmetric() {
            return None;
        }
        let mut x = vec![0.; self.n()];
        let mut r = b.to_vec();
        let mut previous = x.clone();
        let (mut old, mut last) = (x.clone(), x.clone());
        let (mut c, mut s, mut d, mut eps, mut prev_beta) = (-1., 0., 0., 0., 1.);
        let mut beta = norm(b);
        let mut phi = beta;
        if beta <= goal {
            return Some(Iteration {
                vector: x,
                residual: beta,
                iterations: 0,
            });
        }
        for iterations in 1..=max {
            rm::limits::tick();
            let mut v = unit(r.clone())?;
            let mut y = self.mv(&v);
            if iterations > 1 {
                axpy(&mut y, -beta / prev_beta, &previous)
            }
            let alpha = dot(&v, &y);
            axpy(&mut y, -alpha, &v);
            previous = r;
            r = y;
            prev_beta = beta;
            beta = norm(&r);
            let delta = c * d + s * alpha;
            let g = s * d - c * alpha;
            let gamma = g.hypot(beta);
            if gamma == 0. || !gamma.is_finite() {
                return None;
            }
            axpy(&mut v, -eps, &old);
            axpy(&mut v, -delta, &last);
            for t in &mut v {
                *t /= gamma
            }
            eps = s * beta;
            d = -c * beta;
            c = g / gamma;
            s = beta / gamma;
            axpy(&mut x, c * phi, &v);
            phi *= s;
            old = last;
            last = v;
            if phi.abs() <= goal || iterations == max || beta == 0. {
                let residual = norm(&self.residual(&x, b));
                if residual <= goal {
                    return Some(Iteration {
                        vector: x,
                        residual,
                        iterations,
                    });
                }
            }
        }
        None
    }
    pub fn arnoldi(&self, start: &[f64], steps: usize) -> Option<Arnoldi> {
        let m = steps.min(self.n());
        if start.len() != self.n() || m == 0 || m > 256 || m.checked_mul(self.n())? > 16_000_000 {
            return None;
        }
        let mut q = vec![unit(start.to_vec())?];
        let mut h = vec![vec![0.; m]; m + 1];
        for j in 0..m {
            rm::limits::tick();
            let mut w = self.mv(&q[j]);
            let scale = norm(&w);
            let col = orthogonalize(&q, &mut w);
            if !scale.is_finite() || col.iter().any(|x| !x.is_finite()) {
                return None;
            }
            for (i, &c) in col.iter().enumerate() {
                h[i][j] = c
            }
            if j + 1 == self.n() || col[j + 1] <= 1e-14 * scale {
                h.truncate(j + 1);
                for r in &mut h {
                    r.truncate(j + 1)
                }
                break;
            }
            q.push(unit(w)?);
        }
        Some(Arnoldi { q, h })
    }
}
