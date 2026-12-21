#![allow(clippy::needless_range_loop)]

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::ast::MathList;
use crate::cas::{eval, mathlist_to_expr};
use crate::complex::Complex;

/// Dense real matrix for linear algebra operations.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<Vec<f64>>,
}

/// Complete linear algebra report for an inspected matrix.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MatrixAnalysis {
    pub rows: usize,
    pub cols: usize,
    pub rank: usize,
    pub trace: Option<f64>,
    pub determinant: Option<f64>,
    pub rref: Matrix,
    pub transpose: Matrix,
    pub inverse: Option<Matrix>,
    pub eigenvalues: Vec<Complex>,
    pub eigenvectors: Vec<(f64, Vec<f64>)>,
}

impl Matrix {
    pub fn new(data: Vec<Vec<f64>>) -> Result<Self, String> {
        let rows = data.len();
        if rows == 0 {
            return Err("Boş matris oluşturulamaz".into());
        }
        let cols = data[0].len();
        if cols == 0 || data.iter().any(|r| r.len() != cols) {
            return Err("Matris satır uzunlukları tutarsız".into());
        }
        Ok(Self { rows, cols, data })
    }

    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![vec![0.0; cols]; rows],
        }
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            m.data[i][i] = 1.0;
        }
        m
    }

    /// Evaluate AST matrix cells into a numeric `Matrix`.
    pub fn from_mathlist_rows(
        rows: &[Vec<MathList>],
        vars: &HashMap<String, f64>,
    ) -> Result<Self, String> {
        let mut data = Vec::with_capacity(rows.len());
        for row in rows {
            let mut r = Vec::with_capacity(row.len());
            for cell in row {
                let expr = mathlist_to_expr(cell)?;
                let val = eval(&expr, vars)?;
                r.push(val);
            }
            data.push(r);
        }
        Self::new(data)
    }

    pub fn is_square(&self) -> bool {
        self.rows == self.cols
    }

    pub fn add(&self, other: &Self) -> Result<Self, String> {
        if self.rows != other.rows || self.cols != other.cols {
            return Err(format!(
                "Matris boyutları uyuşmuyor: {}×{} + {}×{}",
                self.rows, self.cols, other.rows, other.cols
            ));
        }
        let mut out = Self::zeros(self.rows, self.cols);
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.data[r][c] = self.data[r][c] + other.data[r][c];
            }
        }
        Ok(out)
    }

    pub fn sub(&self, other: &Self) -> Result<Self, String> {
        if self.rows != other.rows || self.cols != other.cols {
            return Err(format!(
                "Matris boyutları uyuşmuyor: {}×{} - {}×{}",
                self.rows, self.cols, other.rows, other.cols
            ));
        }
        let mut out = Self::zeros(self.rows, self.cols);
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.data[r][c] = self.data[r][c] - other.data[r][c];
            }
        }
        Ok(out)
    }

    pub fn scale(&self, k: f64) -> Self {
        let mut out = self.clone();
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.data[r][c] *= k;
            }
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Result<Self, String> {
        if self.cols != other.rows {
            return Err(format!(
                "Matris çarpımı için boyutlar uyumsuz: {}×{} · {}×{}",
                self.rows, self.cols, other.rows, other.cols
            ));
        }
        let mut out = Self::zeros(self.rows, other.cols);
        for i in 0..self.rows {
            for k in 0..self.cols {
                let aik = self.data[i][k];
                for j in 0..other.cols {
                    out.data[i][j] += aik * other.data[k][j];
                }
            }
        }
        Ok(out)
    }

    pub fn pow(&self, exp: u32) -> Result<Self, String> {
        if !self.is_square() {
            return Err("Matris kuvveti yalnızca kare matrisler için tanımlı".into());
        }
        let mut res = Self::identity(self.rows);
        let mut base = self.clone();
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base)?;
            }
            base = base.mul(&base)?;
            e >>= 1;
        }
        Ok(res)
    }

    pub fn transpose(&self) -> Self {
        let mut out = Self::zeros(self.cols, self.rows);
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.data[c][r] = self.data[r][c];
            }
        }
        out
    }

    pub fn trace(&self) -> Option<f64> {
        if !self.is_square() {
            return None;
        }
        Some((0..self.rows).map(|i| self.data[i][i]).sum())
    }

    pub fn determinant(&self) -> Option<f64> {
        if !self.is_square() {
            return None;
        }
        let n = self.rows;
        let mut m = self.data.clone();
        let mut det = 1.0_f64;
        for i in 0..n {
            let mut pivot = i;
            for r in (i + 1)..n {
                if m[r][i].abs() > m[pivot][i].abs() {
                    pivot = r;
                }
            }
            if m[pivot][i].abs() < 1e-12 {
                return Some(0.0);
            }
            if pivot != i {
                m.swap(i, pivot);
                det = -det;
            }
            let piv = m[i][i];
            det *= piv;
            for r in (i + 1)..n {
                let factor = m[r][i] / piv;
                for c in i..n {
                    m[r][c] -= factor * m[i][c];
                }
            }
        }
        Some(if det.abs() < 1e-12 { 0.0 } else { det })
    }

    /// Gauss-Jordan Reduced Row Echelon Form (RREF) and matrix rank.
    pub fn rref(&self) -> (Self, usize) {
        let mut m = self.data.clone();
        let mut lead = 0usize;
        let mut rank = 0usize;

        for r in 0..self.rows {
            if lead >= self.cols {
                break;
            }
            let mut i = r;
            while i < self.rows && m[i][lead].abs() < 1e-10 {
                i += 1;
            }
            while i == self.rows {
                lead += 1;
                if lead == self.cols {
                    clean_matrix(&mut m);
                    return (
                        Self {
                            rows: self.rows,
                            cols: self.cols,
                            data: m,
                        },
                        rank,
                    );
                }
                i = r;
                while i < self.rows && m[i][lead].abs() < 1e-10 {
                    i += 1;
                }
            }

            m.swap(i, r);
            let div = m[r][lead];
            for c in 0..self.cols {
                m[r][c] /= div;
            }
            for row in 0..self.rows {
                if row != r {
                    let factor = m[row][lead];
                    for c in 0..self.cols {
                        m[row][c] -= factor * m[r][c];
                    }
                }
            }
            lead += 1;
            rank += 1;
        }

        clean_matrix(&mut m);
        (
            Self {
                rows: self.rows,
                cols: self.cols,
                data: m,
            },
            rank,
        )
    }

    /// Matrix inverse via Gauss-Jordan elimination on `[A | I]`.
    pub fn inverse(&self) -> Result<Self, String> {
        if !self.is_square() {
            return Err("Ters matris yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let mut aug = vec![vec![0.0; 2 * n]; n];
        for r in 0..n {
            for c in 0..n {
                aug[r][c] = self.data[r][c];
            }
            aug[r][n + r] = 1.0;
        }

        for i in 0..n {
            let mut pivot = i;
            for r in (i + 1)..n {
                if aug[r][i].abs() > aug[pivot][i].abs() {
                    pivot = r;
                }
            }
            if aug[pivot][i].abs() < 1e-12 {
                return Err("Matris tekil (det = 0), tersi yok".into());
            }
            aug.swap(i, pivot);
            let div = aug[i][i];
            for c in 0..(2 * n) {
                aug[i][c] /= div;
            }
            for r in 0..n {
                if r != i {
                    let factor = aug[r][i];
                    for c in 0..(2 * n) {
                        aug[r][c] -= factor * aug[i][c];
                    }
                }
            }
        }

        let mut inv = vec![vec![0.0; n]; n];
        for r in 0..n {
            for c in 0..n {
                let v = aug[r][n + c];
                inv[r][c] = if v.abs() < 1e-12 { 0.0 } else { v };
            }
        }
        Ok(Self {
            rows: n,
            cols: n,
            data: inv,
        })
    }

    /// Solve linear system `A x = b` via Gaussian elimination with partial pivoting.
    pub fn solve_linear_system(&self, b: &[f64]) -> Result<Vec<f64>, String> {
        if !self.is_square() || b.len() != self.rows {
            return Err(format!(
                "Ax = b için boyutlar uyumsuz: A ({}×{}), b ({})",
                self.rows,
                self.cols,
                b.len()
            ));
        }
        let n = self.rows;
        let mut aug = vec![vec![0.0; n + 1]; n];
        for r in 0..n {
            for c in 0..n {
                aug[r][c] = self.data[r][c];
            }
            aug[r][n] = b[r];
        }

        for i in 0..n {
            let mut pivot = i;
            for r in (i + 1)..n {
                if aug[r][i].abs() > aug[pivot][i].abs() {
                    pivot = r;
                }
            }
            if aug[pivot][i].abs() < 1e-12 {
                return Err("Lineer sistem tekil — benzersiz çözüm yok".into());
            }
            aug.swap(i, pivot);
            let div = aug[i][i];
            for c in i..=n {
                aug[i][c] /= div;
            }
            for r in 0..n {
                if r != i {
                    let factor = aug[r][i];
                    for c in i..=n {
                        aug[r][c] -= factor * aug[i][c];
                    }
                }
            }
        }

        Ok((0..n)
            .map(|r| if aug[r][n].abs() < 1e-12 { 0.0 } else { aug[r][n] })
            .collect())
    }

    /// Compute eigenvalues (exact closed-form for 1×1 & 2×2 including complex pairs;
    /// iterative Householder/Gram-Schmidt QR algorithm with 2×2 block extraction for n×n).
    pub fn eigenvalues(&self) -> Result<Vec<Complex>, String> {
        if !self.is_square() {
            return Err("Özdeğerler yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        if n == 1 {
            return Ok(vec![Complex::from_real(self.data[0][0])]);
        }
        if n == 2 {
            return Ok(eigenvalues_2x2(
                self.data[0][0],
                self.data[0][1],
                self.data[1][0],
                self.data[1][1],
            ));
        }

        // Householder Hessenberg reduction + Wilkinson-shifted QR iteration
        let mut a = hessenberg_reduce(self);
        for _ in 0..(40 * n).max(160) {
            // Wilkinson shift from trailing 2x2 block
            let a11 = a.data[n - 2][n - 2];
            let a12 = a.data[n - 2][n - 1];
            let a21 = a.data[n - 1][n - 2];
            let a22 = a.data[n - 1][n - 1];
            let tr = a11 + a22;
            let det = a11 * a22 - a12 * a21;
            let disc = tr * tr - 4.0 * det;
            let shift = if disc >= 0.0 {
                let s = disc.sqrt();
                let l1 = 0.5 * (tr + s);
                let l2 = 0.5 * (tr - s);
                if (l1 - a22).abs() < (l2 - a22).abs() {
                    l1
                } else {
                    l2
                }
            } else {
                a22
            };
            let mut shifted = a.clone();
            for i in 0..n {
                shifted.data[i][i] -= shift;
            }
            let (q, r) = qr_decompose(&shifted);
            let Ok(mut next) = r.mul(&q) else {
                break;
            };
            for i in 0..n {
                next.data[i][i] += shift;
            }
            a = next;
            // Check if subdiagonal converged (allowing 2x2 blocks for complex pairs)
            let mut converged = true;
            let mut idx = 1;
            while idx < n {
                if a.data[idx][idx - 1].abs() > 1e-10 {
                    // Allow a 2x2 block if its adjacent subdiagonal is small
                    if idx + 1 < n && a.data[idx + 1][idx].abs() > 1e-8 {
                        converged = false;
                        break;
                    }
                    idx += 2;
                } else {
                    idx += 1;
                }
            }
            if converged {
                break;
            }
        }

        let mut eigs = Vec::with_capacity(n);
        let mut i = 0;
        while i < n {
            if i + 1 < n && a.data[i + 1][i].abs() > 1e-6 {
                let pair = eigenvalues_2x2(
                    a.data[i][i],
                    a.data[i][i + 1],
                    a.data[i + 1][i],
                    a.data[i + 1][i + 1],
                );
                eigs.extend(pair);
                i += 2;
            } else {
                eigs.push(Complex::from_real(a.data[i][i]).cleaned());
                i += 1;
            }
        }
        Ok(eigs)
    }

    /// Compute normalized real eigenvectors corresponding to real eigenvalues via nullspace of `(A - λI)`.
    pub fn real_eigenvectors(&self) -> Vec<(f64, Vec<f64>)> {
        let Ok(eigs) = self.eigenvalues() else {
            return Vec::new();
        };
        let n = self.rows;
        let mut seen: Vec<f64> = Vec::new();
        let mut out = Vec::new();

        for lam in eigs {
            if !lam.is_real() {
                continue;
            }
            let l = lam.re;
            if seen.iter().any(|&s| (s - l).abs() < 1e-5) {
                continue;
            }
            seen.push(l);

            let mut shifted = self.clone();
            for i in 0..n {
                shifted.data[i][i] -= l;
            }
            let (rref_m, _) = shifted.rref();
            // Find free column
            let mut pivot_cols = Vec::new();
            for r in 0..n {
                if let Some(c) = (0..n).find(|&c| rref_m.data[r][c].abs() > 1e-6) {
                    pivot_cols.push((r, c));
                }
            }
            for free_c in 0..n {
                if pivot_cols.iter().any(|&(_, pc)| pc == free_c) {
                    continue;
                }
                let mut v = vec![0.0; n];
                v[free_c] = 1.0;
                for &(r, pc) in &pivot_cols {
                    v[pc] = -rref_m.data[r][free_c];
                }
                let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                if norm > 1e-10 {
                    for x in &mut v {
                        *x /= norm;
                        if x.abs() < 1e-10 {
                            *x = 0.0;
                        }
                    }
                    out.push((l, v));
                }
            }
        }
        out
    }

    /// Perform full linear algebra analysis of this matrix.
    pub fn analyze(&self) -> MatrixAnalysis {
        let (rref, rank) = self.rref();
        let transpose = self.transpose();
        let trace = self.trace();
        let determinant = self.determinant();
        let inverse = if self.is_square() {
            self.inverse().ok()
        } else {
            None
        };
        let eigenvalues = if self.is_square() {
            self.eigenvalues().unwrap_or_default()
        } else {
            Vec::new()
        };
        let eigenvectors = if self.is_square() {
            self.real_eigenvectors()
        } else {
            Vec::new()
        };

        MatrixAnalysis {
            rows: self.rows,
            cols: self.cols,
            rank,
            trace,
            determinant,
            rref,
            transpose,
            inverse,
            eigenvalues,
            eigenvectors,
        }
    }

    pub fn to_latex(&self) -> String {
        let rows: Vec<String> = self
            .data
            .iter()
            .map(|r| r.iter().map(|&v| fmt_num(v)).collect::<Vec<_>>().join(" & "))
            .collect();
        format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "))
    }

    /// LU decomposition with partial pivoting: returns `(L, U, perm)` such that `P * A = L * U`.
    pub fn lu(&self) -> Result<(Matrix, Matrix, Vec<usize>), String> {
        if !self.is_square() {
            return Err("LU ayrışımı yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let mut l = Matrix::identity(n);
        let mut u = self.clone();
        let mut perm: Vec<usize> = (0..n).collect();

        for k in 0..n {
            let mut pivot = k;
            for r in (k + 1)..n {
                if u.data[r][k].abs() > u.data[pivot][k].abs() {
                    pivot = r;
                }
            }
            if u.data[pivot][k].abs() < 1e-12 {
                return Err("Matris tekil — LU ayrışımı yapılamıyor".into());
            }
            if pivot != k {
                u.data.swap(k, pivot);
                perm.swap(k, pivot);
                for c in 0..k {
                    let tmp = l.data[k][c];
                    l.data[k][c] = l.data[pivot][c];
                    l.data[pivot][c] = tmp;
                }
            }
            for r in (k + 1)..n {
                let factor = u.data[r][k] / u.data[k][k];
                l.data[r][k] = factor;
                u.data[r][k] = 0.0;
                for c in (k + 1)..n {
                    u.data[r][c] -= factor * u.data[k][c];
                }
            }
        }
        Ok((l, u, perm))
    }

    /// Cholesky decomposition `A = L * L^T` for symmetric positive-definite matrices.
    pub fn cholesky(&self) -> Result<Matrix, String> {
        if !self.is_square() {
            return Err("Cholesky ayrışımı yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        for r in 0..n {
            for c in (r + 1)..n {
                if (self.data[r][c] - self.data[c][r]).abs() > 1e-9 {
                    return Err("Cholesky ayrışımı için matris simetrik olmalı".into());
                }
            }
        }
        let mut l = Matrix::zeros(n, n);
        for i in 0..n {
            for j in 0..=i {
                let mut sum = self.data[i][j];
                for k in 0..j {
                    sum -= l.data[i][k] * l.data[j][k];
                }
                if i == j {
                    if sum <= 1e-12 {
                        return Err("Matris pozitif tanımlı değil".into());
                    }
                    l.data[i][j] = sum.sqrt();
                } else {
                    l.data[i][j] = sum / l.data[j][j];
                }
            }
        }
        Ok(l)
    }

    /// Singular Value Decomposition `A = U * Σ * V^T` via one-sided Jacobi rotations.
    /// Returns `(U, singular_values, V_t)` with singular values sorted descending.
    pub fn svd(&self) -> Result<(Matrix, Vec<f64>, Matrix), String> {
        let m = self.rows;
        let n = self.cols;
        let transpose_flag = m < n;
        let work = if transpose_flag { self.transpose() } else { self.clone() };
        let wm = work.rows;
        let wn = work.cols; // wm >= wn

        // Columns of B = work, V = I_wn
        let mut b = work;
        let mut v = Matrix::identity(wn);

        for _ in 0..(30 * wn.max(1)) {
            let mut max_off = 0.0_f64;
            for p in 0..wn {
                for q in (p + 1)..wn {
                    let mut app = 0.0;
                    let mut aqq = 0.0;
                    let mut apq = 0.0;
                    for r in 0..wm {
                        let bp = b.data[r][p];
                        let bq = b.data[r][q];
                        app += bp * bp;
                        aqq += bq * bq;
                        apq += bp * bq;
                    }
                    let denom = (app * aqq).sqrt();
                    if denom > 1e-15 {
                        max_off = max_off.max(apq.abs() / denom);
                    }
                    if apq.abs() <= 1e-14 * denom.max(1e-15) {
                        continue;
                    }
                    let tau = (aqq - app) / (2.0 * apq);
                    let t = if tau >= 0.0 {
                        1.0 / (tau + (1.0 + tau * tau).sqrt())
                    } else {
                        -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                    };
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = t * c;

                    for r in 0..wm {
                        let bp = b.data[r][p];
                        let bq = b.data[r][q];
                        b.data[r][p] = c * bp - s * bq;
                        b.data[r][q] = s * bp + c * bq;
                    }
                    for r in 0..wn {
                        let vp = v.data[r][p];
                        let vq = v.data[r][q];
                        v.data[r][p] = c * vp - s * vq;
                        v.data[r][q] = s * vp + c * vq;
                    }
                }
            }
            if max_off < 1e-12 {
                break;
            }
        }

        let mut sigmas: Vec<(usize, f64)> = (0..wn)
            .map(|j| {
                let norm = (0..wm).map(|i| b.data[i][j].powi(2)).sum::<f64>().sqrt();
                (j, norm)
            })
            .collect();
        sigmas.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

        let mut u_mat = Matrix::zeros(wm, wn);
        let mut v_sorted = Matrix::zeros(wn, wn);
        let mut s_vals = Vec::with_capacity(wn);

        for (new_j, &(old_j, sigma)) in sigmas.iter().enumerate() {
            s_vals.push(sigma);
            if sigma > 1e-13 {
                for i in 0..wm {
                    u_mat.data[i][new_j] = b.data[i][old_j] / sigma;
                }
            }
            for i in 0..wn {
                v_sorted.data[i][new_j] = v.data[i][old_j];
            }
        }

        if transpose_flag {
            // A^T = U_w Σ V_w^T  =>  A = V_w Σ U_w^T
            Ok((v_sorted, s_vals, u_mat.transpose()))
        } else {
            Ok((u_mat, s_vals, v_sorted.transpose()))
        }
    }

    /// 2-norm condition number `κ(A) = σ_max / σ_min`.
    pub fn condition_number(&self) -> Result<f64, String> {
        let (_, s, _) = self.svd()?;
        let s_max = s.first().copied().unwrap_or(0.0);
        let s_min = s.last().copied().unwrap_or(0.0);
        if s_min < 1e-14 {
            Ok(f64::INFINITY)
        } else {
            Ok(s_max / s_min)
        }
    }

    /// Moore-Penrose pseudoinverse `A^+ = V * Σ^+ * U^T`.
    pub fn pseudoinverse(&self) -> Result<Matrix, String> {
        let (u, s, vt) = self.svd()?;
        let tol = 1e-12 * (self.rows.max(self.cols) as f64) * s.first().copied().unwrap_or(1.0);
        let k = s.len();
        // V * diag(s^+) * U^T
        let v = vt.transpose();
        let ut = u.transpose();
        let mut scaled_ut = Matrix::zeros(k, ut.cols);
        for i in 0..k {
            let inv_s = if s[i] > tol { 1.0 / s[i] } else { 0.0 };
            for j in 0..ut.cols {
                scaled_ut.data[i][j] = inv_s * ut.data[i][j];
            }
        }
        v.mul(&scaled_ut)
    }

    /// Solve linear least squares `min ||Ax - b||_2` using the Moore-Penrose pseudoinverse.
    pub fn solve_least_squares(&self, b: &[f64]) -> Result<Vec<f64>, String> {
        if b.len() != self.rows {
            return Err(format!(
                "En küçük kareler için boyut uyumsuz: A ({}×{}), b ({})",
                self.rows,
                self.cols,
                b.len()
            ));
        }
        let pinv = self.pseudoinverse()?;
        let mut x = vec![0.0; self.cols];
        for i in 0..self.cols {
            let mut sum = 0.0;
            for j in 0..self.rows {
                sum += pinv.data[i][j] * b[j];
            }
            x[i] = if sum.abs() < 1e-12 { 0.0 } else { sum };
        }
        Ok(x)
    }

    /// Householder QR decomposition `A = Q * R` (`Q` orthogonal `m x m`, `R` upper triangular `m x n`).
    pub fn qr(&self) -> Result<(Matrix, Matrix), String> {
        let m = self.rows;
        let n = self.cols;
        if m == 0 || n == 0 {
            return Err("Boş matris için QR ayrıştırması yapılamaz".into());
        }
        let mut q = Matrix::identity(m);
        let mut r = self.clone();
        let steps = m.min(n);
        for k in 0..steps {
            let mut norm_x_sq = 0.0;
            for i in k..m {
                norm_x_sq += r.data[i][k] * r.data[i][k];
            }
            let norm_x = norm_x_sq.sqrt();
            if norm_x < 1e-15 {
                continue;
            }
            let sign = if r.data[k][k] >= 0.0 { 1.0 } else { -1.0 };
            let mut v = vec![0.0; m - k];
            v[0] = r.data[k][k] + sign * norm_x;
            for i in 1..(m - k) {
                v[i] = r.data[k + i][k];
            }
            let v_norm_sq: f64 = v.iter().map(|x| x * x).sum();
            if v_norm_sq < 1e-30 {
                continue;
            }
            for j in k..n {
                let mut dot = 0.0;
                for i in 0..(m - k) {
                    dot += v[i] * r.data[k + i][j];
                }
                let scale = 2.0 * dot / v_norm_sq;
                for i in 0..(m - k) {
                    r.data[k + i][j] -= scale * v[i];
                }
            }
            for i in 0..m {
                let mut dot = 0.0;
                for j in 0..(m - k) {
                    dot += q.data[i][k + j] * v[j];
                }
                let scale = 2.0 * dot / v_norm_sq;
                for j in 0..(m - k) {
                    q.data[i][k + j] -= scale * v[j];
                }
            }
        }
        for i in 0..m {
            for j in 0..i.min(n) {
                if r.data[i][j].abs() < 1e-12 {
                    r.data[i][j] = 0.0;
                }
            }
        }
        Ok((q, r))
    }
}

/// Householder reduction of a square matrix to upper Hessenberg form.
fn hessenberg_reduce(mat: &Matrix) -> Matrix {
    let n = mat.rows;
    let mut a = mat.clone();
    if n <= 2 {
        return a;
    }
    for k in 0..(n - 2) {
        let mut norm_sq = 0.0;
        for i in (k + 1)..n {
            norm_sq += a.data[i][k] * a.data[i][k];
        }
        let norm = norm_sq.sqrt();
        if norm < 1e-14 {
            continue;
        }
        let alpha = if a.data[k + 1][k] >= 0.0 { -norm } else { norm };
        let mut v = vec![0.0; n - k - 1];
        v[0] = a.data[k + 1][k] - alpha;
        for i in 1..v.len() {
            v[i] = a.data[k + 1 + i][k];
        }
        let v_norm_sq: f64 = v.iter().map(|x| x * x).sum();
        if v_norm_sq < 1e-28 {
            continue;
        }
        // Left multiply: A[k+1.., k..] -= 2 v (v^T A) / v^T v
        for j in k..n {
            let mut dot = 0.0;
            for i in 0..v.len() {
                dot += v[i] * a.data[k + 1 + i][j];
            }
            let scale = 2.0 * dot / v_norm_sq;
            for i in 0..v.len() {
                a.data[k + 1 + i][j] -= scale * v[i];
            }
        }
        // Right multiply: A[.., k+1..] -= 2 (A v) v^T / v^T v
        for i in 0..n {
            let mut dot = 0.0;
            for j in 0..v.len() {
                dot += a.data[i][k + 1 + j] * v[j];
            }
            let scale = 2.0 * dot / v_norm_sq;
            for j in 0..v.len() {
                a.data[i][k + 1 + j] -= scale * v[j];
            }
        }
    }
    a
}

// ============================================================================
// Exact Rational Matrix
// ============================================================================

/// Dense matrix over `Rational` (`ℚ^{m×n}`) for exact linear algebra without rounding error.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RationalMatrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<Vec<crate::rational::Rational>>,
}

impl RationalMatrix {
    pub fn new(data: Vec<Vec<crate::rational::Rational>>) -> Result<Self, String> {
        let rows = data.len();
        if rows == 0 {
            return Err("Boş matris oluşturulamaz".into());
        }
        let cols = data[0].len();
        if cols == 0 || data.iter().any(|r| r.len() != cols) {
            return Err("Matris satır uzunlukları tutarsız".into());
        }
        Ok(Self { rows, cols, data })
    }

    pub fn from_ints(data: Vec<Vec<i128>>) -> Result<Self, String> {
        let converted = data
            .into_iter()
            .map(|r| r.into_iter().map(crate::rational::Rational::from_int).collect())
            .collect();
        Self::new(converted)
    }

    pub fn rref(&self) -> Result<(Self, usize), String> {
        use crate::rational::Rational;
        let mut m = self.data.clone();
        let mut lead = 0usize;
        let mut rank = 0usize;
        for r in 0..self.rows {
            if lead >= self.cols {
                break;
            }
            let mut i = r;
            while i < self.rows && m[i][lead].is_zero() {
                i += 1;
            }
            while i == self.rows {
                lead += 1;
                if lead == self.cols {
                    return Ok((Self { rows: self.rows, cols: self.cols, data: m }, rank));
                }
                i = r;
                while i < self.rows && m[i][lead].is_zero() {
                    i += 1;
                }
            }
            m.swap(i, r);
            let div = m[r][lead];
            for c in 0..self.cols {
                m[r][c] = (m[r][c] / div).ok_or("Rasyonel taşma")?;
            }
            for row in 0..self.rows {
                if row != r && !m[row][lead].is_zero() {
                    let factor = m[row][lead];
                    for c in 0..self.cols {
                        let prod = (factor * m[r][c]).ok_or("Rasyonel taşma")?;
                        m[row][c] = (m[row][c] - prod).ok_or("Rasyonel taşma")?;
                    }
                }
            }
            lead += 1;
            rank += 1;
        }
        let _ = Rational::from_int(0);
        Ok((Self { rows: self.rows, cols: self.cols, data: m }, rank))
    }

    pub fn determinant(&self) -> Result<crate::rational::Rational, String> {
        use crate::rational::Rational;
        if self.rows != self.cols {
            return Err("Determinant yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let mut m = self.data.clone();
        let mut det = Rational::from_int(1);
        for i in 0..n {
            let Some(pivot) = (i..n).find(|&r| !m[r][i].is_zero()) else {
                return Ok(Rational::from_int(0));
            };
            if pivot != i {
                m.swap(i, pivot);
                det = -det;
            }
            let piv = m[i][i];
            det = (det * piv).ok_or("Rasyonel taşma")?;
            for r in (i + 1)..n {
                if !m[r][i].is_zero() {
                    let factor = (m[r][i] / piv).ok_or("Rasyonel taşma")?;
                    for c in i..n {
                        let sub = (factor * m[i][c]).ok_or("Rasyonel taşma")?;
                        m[r][c] = (m[r][c] - sub).ok_or("Rasyonel taşma")?;
                    }
                }
            }
        }
        Ok(det)
    }

    pub fn to_latex(&self) -> String {
        let rows: Vec<String> = self
            .data
            .iter()
            .map(|r| r.iter().map(|c| c.to_latex()).collect::<Vec<_>>().join(" & "))
            .collect();
        format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "))
    }

    pub fn mul(&self, other: &Self) -> Result<Self, String> {
        use crate::rational::Rational;
        if self.cols != other.rows {
            return Err("Rasyonel matris çarpımında boyutlar uyumsuz".into());
        }
        let mut data = vec![vec![Rational::from_int(0); other.cols]; self.rows];
        for i in 0..self.rows {
            for k in 0..self.cols {
                let a = self.data[i][k];
                if a.is_zero() {
                    continue;
                }
                for j in 0..other.cols {
                    let prod = (a * other.data[k][j]).ok_or("Rasyonel taşma")?;
                    data[i][j] = (data[i][j] + prod).ok_or("Rasyonel taşma")?;
                }
            }
        }
        Ok(Self {
            rows: self.rows,
            cols: other.cols,
            data,
        })
    }

    /// Exact rational matrix inverse via Gauss-Jordan elimination on `[A | I]`.
    pub fn inverse(&self) -> Result<Self, String> {
        use crate::rational::Rational;
        if self.rows != self.cols {
            return Err("Ters matris yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let one = Rational::from_int(1);
        let mut aug = vec![vec![Rational::from_int(0); 2 * n]; n];
        for i in 0..n {
            for j in 0..n {
                aug[i][j] = self.data[i][j];
            }
            aug[i][n + i] = Rational::from_int(1);
        }
        let (rref_aug, rank) = Self {
            rows: n,
            cols: 2 * n,
            data: aug,
        }
        .rref()?;
        // [A | I] always has rank n; A is invertible only when its own block reduces to I.
        let left_is_identity = rref_aug.data.iter().enumerate().all(|(i, row)| {
            row[..n].iter().enumerate().all(|(j, v)| if i == j { *v == one } else { v.is_zero() })
        });
        if rank < n || !left_is_identity {
            return Err("Tekil (singular) matrisin tersi yok".into());
        }
        let inv_data = rref_aug
            .data
            .into_iter()
            .map(|row| row[n..2 * n].to_vec())
            .collect();
        Ok(Self {
            rows: n,
            cols: n,
            data: inv_data,
        })
    }

    /// Solve exact rational linear system `A x = b` when `A` has a unique solution.
    pub fn solve_linear_system(
        &self,
        b: &[crate::rational::Rational],
    ) -> Result<Vec<crate::rational::Rational>, String> {
        use crate::rational::Rational;
        if self.rows != b.len() {
            return Err("Denklem satır sayısı ile sağ taraf boyutu eşleşmiyor".into());
        }
        let mut aug = vec![vec![Rational::from_int(0); self.cols + 1]; self.rows];
        for i in 0..self.rows {
            for j in 0..self.cols {
                aug[i][j] = self.data[i][j];
            }
            aug[i][self.cols] = b[i];
        }
        let (rref_aug, _) = Self {
            rows: self.rows,
            cols: self.cols + 1,
            data: aug,
        }
        .rref()?;
        // Check inconsistency `[0 ... 0 | c != 0]`
        for row in &rref_aug.data {
            if row[..self.cols].iter().all(|c| c.is_zero()) && !row[self.cols].is_zero() {
                return Err("Lineer sistemin çözümü yok (tutarsız)".into());
            }
        }
        let mut x = vec![Rational::from_int(0); self.cols];
        for r in 0..self.rows {
            if let Some(piv) = (0..self.cols).find(|&c| !rref_aug.data[r][c].is_zero()) {
                x[piv] = rref_aug.data[r][self.cols];
            }
        }
        Ok(x)
    }

    /// Exact basis for the nullspace (kernel) `{ x : A x = 0 }`.
    pub fn nullspace(&self) -> Result<Vec<Vec<crate::rational::Rational>>, String> {
        use crate::rational::Rational;
        let (rref_m, _) = self.rref()?;
        let mut pivot_cols = Vec::new();
        let mut pivot_row_for_col = vec![None; self.cols];
        let mut r = 0;
        for c in 0..self.cols {
            if r < self.rows && !rref_m.data[r][c].is_zero() {
                pivot_cols.push(c);
                pivot_row_for_col[c] = Some(r);
                r += 1;
            }
        }
        let mut basis = Vec::new();
        for free_col in 0..self.cols {
            if pivot_row_for_col[free_col].is_some() {
                continue;
            }
            let mut v = vec![Rational::from_int(0); self.cols];
            v[free_col] = Rational::from_int(1);
            for &pc in &pivot_cols {
                if let Some(pr) = pivot_row_for_col[pc] {
                    v[pc] = -rref_m.data[pr][free_col];
                }
            }
            basis.push(v);
        }
        Ok(basis)
    }

    /// Exact characteristic polynomial `det(λ I - A)` in `ℚ[λ]` via Faddeev–LeVerrier.
    pub fn characteristic_polynomial(&self) -> Result<crate::poly::UniPoly, String> {
        use crate::poly::UniPoly;
        use crate::rational::Rational;
        if self.rows != self.cols {
            return Err("Karakteristik polinom yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        if n == 0 {
            return Ok(UniPoly::constant(Rational::from_int(1)));
        }
        let mut coeffs = vec![Rational::from_int(0); n + 1];
        coeffs[n] = Rational::from_int(1);
        let mut m_k = Self {
            rows: n,
            cols: n,
            data: vec![vec![Rational::from_int(0); n]; n],
        };
        for k in 1..=n {
            // M_k = A * M_{k-1} + c_{n-k+1} * I
            let mut next_m = if k == 1 {
                Self {
                    rows: n,
                    cols: n,
                    data: vec![vec![Rational::from_int(0); n]; n],
                }
            } else {
                self.mul(&m_k)?
            };
            let prev_c = coeffs[n - k + 1];
            for i in 0..n {
                next_m.data[i][i] = (next_m.data[i][i] + prev_c).ok_or("Rasyonel taşma")?;
            }
            // c_{n-k} = -tr(A * M_k) / k
            let prod = self.mul(&next_m)?;
            let mut tr = Rational::from_int(0);
            for i in 0..n {
                tr = (tr + prod.data[i][i]).ok_or("Rasyonel taşma")?;
            }
            let c = (-tr / Rational::from_int(k as i128)).ok_or("Rasyonel taşma")?;
            coeffs[n - k] = c;
            m_k = next_m;
        }
        Ok(UniPoly::from_coeffs(coeffs))
    }

    /// Exact rational eigenvalues of a square `RationalMatrix` via its characteristic polynomial.
    pub fn rational_eigenvalues(&self) -> Result<Vec<crate::rational::Rational>, String> {
        Ok(self.characteristic_polynomial()?.rational_roots())
    }
}

fn eigenvalues_2x2(a: f64, b: f64, c: f64, d: f64) -> Vec<Complex> {
    let tr = a + d;
    let det = a * d - b * c;
    let disc = tr * tr - 4.0 * det;
    if disc >= 0.0 {
        let s = disc.sqrt();
        vec![
            Complex::from_real(0.5 * (tr + s)).cleaned(),
            Complex::from_real(0.5 * (tr - s)).cleaned(),
        ]
    } else {
        let s = (-disc).sqrt();
        vec![
            Complex::new(0.5 * tr, 0.5 * s).cleaned(),
            Complex::new(0.5 * tr, -0.5 * s).cleaned(),
        ]
    }
}

/// Modified Gram-Schmidt QR decomposition for square matrix `A = Q * R`.
fn qr_decompose(a: &Matrix) -> (Matrix, Matrix) {
    let n = a.rows;
    let mut q = Matrix::zeros(n, n);
    let mut r = Matrix::zeros(n, n);
    let mut v: Vec<Vec<f64>> = (0..n)
        .map(|col| (0..n).map(|row| a.data[row][col]).collect())
        .collect();

    for i in 0..n {
        let norm = v[i].iter().map(|x| x * x).sum::<f64>().sqrt();
        r.data[i][i] = norm;
        if norm > 1e-14 {
            for row in 0..n {
                q.data[row][i] = v[i][row] / norm;
            }
        }
        for j in (i + 1)..n {
            let dot: f64 = (0..n).map(|row| q.data[row][i] * v[j][row]).sum();
            r.data[i][j] = dot;
            for row in 0..n {
                v[j][row] -= dot * q.data[row][i];
            }
        }
    }
    (q, r)
}

fn clean_matrix(m: &mut [Vec<f64>]) {
    for row in m.iter_mut() {
        for v in row.iter_mut() {
            if v.abs() < 1e-10 {
                *v = 0.0;
            }
        }
    }
}

fn fmt_num(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.4}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Arbitrary-precision exact rational matrix over [`BigRational`](crate::bigint::BigRational).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BigRationalMatrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<Vec<crate::bigint::BigRational>>,
}

impl BigRationalMatrix {
    pub fn new(data: Vec<Vec<crate::bigint::BigRational>>) -> Result<Self, String> {
        let rows = data.len();
        if rows == 0 {
            return Err("Matris boş olamaz".into());
        }
        let cols = data[0].len();
        if cols == 0 || data.iter().any(|r| r.len() != cols) {
            return Err("Tüm matris satırları eşit ve boş olmayan uzunlukta olmalı".into());
        }
        Ok(Self { rows, cols, data })
    }

    pub fn from_ints(data: Vec<Vec<i128>>) -> Result<Self, String> {
        use crate::bigint::{BigInt, BigRational};
        let converted = data
            .into_iter()
            .map(|r| {
                r.into_iter()
                    .map(|v| BigRational::from_int(BigInt::from_i128(v)))
                    .collect()
            })
            .collect();
        Self::new(converted)
    }

    pub fn rref(&self) -> Result<(Self, usize), String> {
        use crate::bigint::{BigInt, BigRational};
        let mut m = self.data.clone();
        let mut lead = 0;
        let mut rank = 0;
        for r in 0..self.rows {
            if lead >= self.cols {
                break;
            }
            let mut i = r;
            while m[i][lead].is_zero() {
                i += 1;
                if i == self.rows {
                    i = r;
                    lead += 1;
                    if lead == self.cols {
                        return Ok((
                            Self {
                                rows: self.rows,
                                cols: self.cols,
                                data: m,
                            },
                            rank,
                        ));
                    }
                }
            }
            m.swap(i, r);
            let div = m[r][lead].clone();
            for c in 0..self.cols {
                m[r][c] = (m[r][c].clone() / div.clone()).ok_or("Sıfıra bölme")?;
            }
            for row in 0..self.rows {
                if row != r && !m[row][lead].is_zero() {
                    let factor = m[row][lead].clone();
                    for c in 0..self.cols {
                        let prod = factor.clone() * m[r][c].clone();
                        m[row][c] = m[row][c].clone() - prod;
                    }
                }
            }
            lead += 1;
            rank += 1;
        }
        let _ = BigRational::from_int(BigInt::zero());
        Ok((
            Self {
                rows: self.rows,
                cols: self.cols,
                data: m,
            },
            rank,
        ))
    }

    pub fn determinant(&self) -> Result<crate::bigint::BigRational, String> {
        use crate::bigint::{BigInt, BigRational};
        if self.rows != self.cols {
            return Err("Determinant yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let mut m = self.data.clone();
        let mut det = BigRational::from_int(BigInt::one());
        for i in 0..n {
            let Some(pivot) = (i..n).find(|&r| !m[r][i].is_zero()) else {
                return Ok(BigRational::from_int(BigInt::zero()));
            };
            if pivot != i {
                m.swap(i, pivot);
                det = -det;
            }
            let piv = m[i][i].clone();
            det = det * piv.clone();
            for r in (i + 1)..n {
                if !m[r][i].is_zero() {
                    let factor = (m[r][i].clone() / piv.clone()).ok_or("Sıfıra bölme")?;
                    for c in i..n {
                        let sub = factor.clone() * m[i][c].clone();
                        m[r][c] = m[r][c].clone() - sub;
                    }
                }
            }
        }
        Ok(det)
    }

    pub fn inverse(&self) -> Result<Self, String> {
        use crate::bigint::{BigInt, BigRational};
        if self.rows != self.cols {
            return Err("Ters matris yalnızca kare matrisler için tanımlı".into());
        }
        let n = self.rows;
        let zero = BigRational::from_int(BigInt::zero());
        let one = BigRational::from_int(BigInt::one());
        let mut aug = vec![vec![zero; 2 * n]; n];
        for i in 0..n {
            for j in 0..n {
                aug[i][j] = self.data[i][j].clone();
            }
            aug[i][n + i] = one.clone();
        }
        let (rref_aug, rank) = Self {
            rows: n,
            cols: 2 * n,
            data: aug,
        }
        .rref()?;
        // [A | I] always has rank n; A is invertible only when its own block reduces to I.
        let left_is_identity = rref_aug.data.iter().enumerate().all(|(i, row)| {
            row[..n].iter().enumerate().all(|(j, v)| if i == j { *v == one } else { v.is_zero() })
        });
        if rank < n || !left_is_identity {
            return Err("Tekil (singular) matrisin tersi yok".into());
        }
        let inv_data = rref_aug
            .data
            .into_iter()
            .map(|row| row[n..2 * n].to_vec())
            .collect();
        Ok(Self {
            rows: n,
            cols: n,
            data: inv_data,
        })
    }
}

/// Row-style Hermite Normal Form (HNF) over `ℤ` for an integer matrix.
pub fn hermite_normal_form(mat: &[Vec<i128>]) -> Result<Vec<Vec<i128>>, String> {
    if mat.is_empty() || mat[0].is_empty() || mat.iter().any(|r| r.len() != mat[0].len()) {
        return Err("Geçersiz tam sayı matrisi".into());
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut a = mat.to_vec();
    let mut row = 0usize;

    for col in 0..n {
        if row >= m {
            break;
        }
        // Euclidean reduction on column `col` among rows >= `row`
        while let Some((piv_r, _)) = (row..m)
            .filter(|&r| a[r][col] != 0)
            .map(|r| (r, a[r][col].abs()))
            .min_by_key(|&(_, v)| v)
        {
            a.swap(row, piv_r);
            if a[row][col] < 0 {
                for c in 0..n {
                    a[row][c] = -a[row][c];
                }
            }
            let piv = a[row][col];
            let mut changed = false;
            for r in (row + 1)..m {
                if a[r][col] != 0 {
                    let q = a[r][col].div_euclid(piv);
                    if q != 0 {
                        for c in 0..n {
                            a[r][c] -= q * a[row][c];
                        }
                    }
                    if a[r][col] != 0 {
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        if a[row][col] != 0 {
            let piv = a[row][col];
            for r in 0..row {
                let q = a[r][col].div_euclid(piv);
                if q != 0 {
                    for c in 0..n {
                        a[r][c] -= q * a[row][c];
                    }
                }
            }
            row += 1;
        }
    }
    Ok(a)
}

pub type IntMatrix = Vec<Vec<i128>>;

/// Smith Normal Form `(U, S, V)` over `ℤ` such that `U * A * V = S` with `S` diagonal
/// and `s_i | s_{i+1}` (all diagonal entries non-negative).
pub fn smith_normal_form(
    mat: &[Vec<i128>],
) -> Result<(IntMatrix, IntMatrix, IntMatrix), String> {
    if mat.is_empty() || mat[0].is_empty() || mat.iter().any(|r| r.len() != mat[0].len()) {
        return Err("Geçersiz tam sayı matrisi".into());
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut s = mat.to_vec();
    let mut u = vec![vec![0i128; m]; m];
    for i in 0..m {
        u[i][i] = 1;
    }
    let mut v = vec![vec![0i128; n]; n];
    for i in 0..n {
        v[i][i] = 1;
    }

    let k_max = m.min(n);
    for k in 0..k_max {
        loop {
            // Find smallest nonzero entry in s[k..m][k..n]
            let mut best: Option<(usize, usize, i128)> = None;
            for i in k..m {
                for j in k..n {
                    if s[i][j] != 0 {
                        let abs_v = s[i][j].abs();
                        if best.is_none_or(|(_, _, bv)| abs_v < bv) {
                            best = Some((i, j, abs_v));
                        }
                    }
                }
            }
            let Some((pi, pj, _)) = best else {
                break;
            };
            if pi != k {
                s.swap(k, pi);
                u.swap(k, pi);
            }
            if pj != k {
                for r in 0..m {
                    s[r].swap(k, pj);
                }
                for r in 0..n {
                    v[r].swap(k, pj);
                }
            }
            if s[k][k] < 0 {
                for c in 0..n {
                    s[k][c] = -s[k][c];
                }
                for c in 0..m {
                    u[k][c] = -u[k][c];
                }
            }

            let piv = s[k][k];
            let mut changed = false;
            // Eliminate column k below k
            for i in (k + 1)..m {
                if s[i][k] != 0 {
                    let q = s[i][k].div_euclid(piv);
                    if q != 0 {
                        for c in 0..n {
                            s[i][c] -= q * s[k][c];
                        }
                        for c in 0..m {
                            u[i][c] -= q * u[k][c];
                        }
                    }
                    if s[i][k] != 0 {
                        changed = true;
                    }
                }
            }
            // Eliminate row k right of k
            for j in (k + 1)..n {
                if s[k][j] != 0 {
                    let q = s[k][j].div_euclid(piv);
                    if q != 0 {
                        for r in 0..m {
                            s[r][j] -= q * s[r][k];
                        }
                        for r in 0..n {
                            v[r][j] -= q * v[r][k];
                        }
                    }
                    if s[k][j] != 0 {
                        changed = true;
                    }
                }
            }
            if changed {
                continue;
            }
            // Check divisibility of submatrix s[k+1..m][k+1..n] by piv
            let mut bad_col: Option<usize> = None;
            'outer: for i in (k + 1)..m {
                for j in (k + 1)..n {
                    if s[i][j] % piv != 0 {
                        bad_col = Some(j);
                        break 'outer;
                    }
                }
            }
            if let Some(j) = bad_col {
                // Add column j to column k
                for r in 0..m {
                    s[r][k] += s[r][j];
                }
                for r in 0..n {
                    v[r][k] += v[r][j];
                }
                continue;
            }
            break;
        }
    }
    Ok((u, s, v))
}
