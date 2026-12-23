//! Compressed sparse row matrices and iterative linear solves.
use rustmath_core::linalg::Matrix;
use sprs::{CsMat, TriMat};

#[derive(Debug, Clone)]
pub struct Csr(CsMat<f64>);

#[derive(Debug)]
pub struct Iteration {
    pub x: Vec<f64>,
    pub iterations: usize,
    pub residual_norm: f64,
}

impl Csr {
    /// Assemble local contributions. Duplicate coordinates are summed.
    pub fn assemble(
        rows: usize,
        cols: usize,
        entries: impl IntoIterator<Item = (usize, usize, f64)>,
    ) -> Result<Self, String> {
        if rows == 0 || cols == 0 {
            return Err("Empty shape".into());
        }
        let mut triplets = TriMat::new((rows, cols));
        for (i, j, v) in entries {
            if i >= rows || j >= cols || !v.is_finite() {
                return Err("Invalid sparse entry".into());
            }
            if v != 0. {
                triplets.add_triplet(i, j, v)
            }
        }
        Self::checked(triplets.to_csr())
    }

    fn checked(matrix: CsMat<f64>) -> Result<Self, String> {
        if matrix.data().iter().any(|v| !v.is_finite()) {
            return Err("Sparse arithmetic overflow".into());
        }
        Ok(Self(matrix))
    }
    pub fn from_dense(m: &Matrix) -> Result<Self, String> {
        if m.data.len() != m.rows || m.data.iter().any(|r| r.len() != m.cols) {
            return Err("Invalid matrix shape".into());
        }
        Self::assemble(
            m.rows,
            m.cols,
            m.data
                .iter()
                .enumerate()
                .flat_map(|(i, r)| r.iter().enumerate().map(move |(j, &v)| (i, j, v))),
        )
    }
    pub fn storage(&self) -> &CsMat<f64> {
        &self.0
    }
    pub fn transpose(&self) -> Self {
        Self(self.0.transpose_view().to_csr())
    }
    pub fn multiply(&self, b: &Self) -> Result<Self, String> {
        if self.0.cols() != b.0.rows() {
            return Err("Incompatible shapes".into());
        }
        Self::checked(&self.0 * &b.0)
    }
    pub fn apply(&self, x: &[f64]) -> Result<Vec<f64>, String> {
        if x.len() != self.0.cols() || x.iter().any(|v| !v.is_finite()) {
            return Err("Invalid vector".into());
        }
        let y: Vec<f64> = self
            .0
            .outer_iterator()
            .map(|r| r.iter().map(|(j, v)| v * x[j]).sum())
            .collect();
        if y.iter().any(|v| !v.is_finite()) {
            return Err("Matrix-vector product overflow".into());
        }
        Ok(y)
    }
    /// Conjugate gradients from zero. Requires a symmetric positive definite matrix.
    /// Accept only when the recomputed residual meets the absolute tolerance.
    pub fn solve_cg(&self, b: &[f64], tol: f64, limit: usize) -> Result<Iteration, String> {
        let n = b.len();
        if self.0.shape() != (n, n)
            || !tol.is_finite()
            || tol <= 0.
            || b.iter().any(|v| !v.is_finite())
        {
            return Err("Invalid CG dimensions, tolerance or RHS".into());
        }
        for (v, (i, j)) in self.0.iter() {
            if *v != self.0.get(j, i).copied().unwrap_or_default() {
                return Err("CG requires symmetry".into());
            }
        }
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let mut x = vec![0.; n];
        let mut r = b.to_vec();
        let mut p = r.clone();
        let mut rr = dot(&r, &r);
        for k in 0..=limit {
            if rr.sqrt() <= tol || k == limit {
                let ax = self.apply(&x)?;
                let norm = ax.iter().zip(b).fold(0_f64, |s, (a, b)| s.hypot(a - b));
                if norm <= tol {
                    return Ok(Iteration {
                        x,
                        iterations: k,
                        residual_norm: norm,
                    });
                }
                if k == limit {
                    break;
                }
                r = ax.iter().zip(b).map(|(a, b)| b - a).collect();
                rr = dot(&r, &r);
                p.clone_from(&r);
            }
            let ap = self.apply(&p)?;
            let pivot = dot(&p, &ap);
            if pivot <= 0. || !pivot.is_finite() || !rr.is_finite() {
                return Err("CG breakdown".into());
            }
            let alpha = rr / pivot;
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            let next = dot(&r, &r);
            for i in 0..n {
                p[i] = r[i] + (next / rr) * p[i];
            }
            rr = next;
        }
        Err("CG iteration limit reached".into())
    }
}
