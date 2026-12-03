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

        // Shifted QR iteration on real Schur form
        let mut a = self.clone();
        for _ in 0..160 {
            let shift = a.data[n - 1][n - 1];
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
            // Check if subdiagonal converged
            let max_sub = (1..n)
                .map(|i| a.data[i][i - 1].abs())
                .fold(0.0_f64, f64::max);
            if max_sub < 1e-10 {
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
