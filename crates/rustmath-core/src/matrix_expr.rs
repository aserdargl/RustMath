//! Matrices as first-class values in LaTeX expressions:
//! `2\begin{pmatrix}1&2\\3&4\end{pmatrix}^{-1} + I_2`, `A^T`, `\det`, `\operatorname{tr}`,
//! `\operatorname{rank}`, `\operatorname{rref}`, `\operatorname{adj}`, `\operatorname{null}`,
//! `\operatorname{eig}`, `\exp`, `\operatorname{lu}`, `\operatorname{qr}`, `\operatorname{svd}`,
//! `\operatorname{chol}`, `\operatorname{charpoly}`, `\operatorname{solve}(A, b)`, dot and cross
//! products, norms, `\operatorname{jordan}`, named matrices (`A := …; A^T A`), `\otimes` (Kronecker) and `\oplus` (direct sum).
//!
//! Entries are [`Expr`]s: rational matrices are computed exactly, symbolic ones (entries with
//! letters) symbolically up to 4×4, everything else in floating point.

#![allow(clippy::needless_range_loop)]

mod jordan;

use std::collections::HashMap;

use crate::ast::{DelimiterKind, MathList, MatrixKind, Node};
use crate::bigint::{BigInt, BigRational, eval_exact_big_rational};
use crate::cas::{Expr, eval, expr_to_latex, mathlist_to_expr, simplify};
use crate::linalg::{BigRationalMatrix, Matrix};

/// Result of a matrix expression.
#[derive(Debug, Clone)]
pub enum MatValue {
    Scalar(Expr),
    Matrix(Vec<Vec<Expr>>),
    /// Named results (`L`, `U`, `P`; eigenvalues; null-space basis ...).
    Named(Vec<(String, MatValue)>),
}

const MAX_SYMBOLIC: usize = 4;
const MAX_POWER_DIGITS: usize = 10_000;

fn num(v: f64) -> Expr {
    Expr::Num(v)
}

fn big_to_expr(r: &BigRational) -> Expr {
    let fits = |b: &BigInt| b.to_i128().is_some_and(|v| v.unsigned_abs() < (1u128 << 53));
    if fits(&r.num) && fits(&r.den) {
        let n = r.num.to_i128().unwrap_or(0) as f64;
        let d = r.den.to_i128().unwrap_or(1) as f64;
        if d == 1.0 { num(n) } else { Expr::Div(Box::new(num(n)), Box::new(num(d))) }
    } else {
        // Every digit is kept; `f64` would round without saying so.
        crate::calculus::exact_expr(r.clone())
    }
}

fn exact(e: &Expr) -> Option<BigRational> {
    eval_exact_big_rational(e, &HashMap::new())
}

fn numeric(e: &Expr) -> Option<f64> {
    eval(e, &HashMap::new()).ok().filter(|v| v.is_finite())
}

fn big_latex(r: &BigRational) -> String {
    if r.den == BigInt::one() {
        r.num.to_string()
    } else if r.num.is_negative() {
        format!("-\\frac{{{}}}{{{}}}", (-r.num.clone()), r.den)
    } else {
        format!("\\frac{{{}}}{{{}}}", r.num, r.den)
    }
}

/// Exact value with a modest denominator; floating results (`0.333…` as `3333…/10^16`) are
/// not treated as exact.
fn small_exact(e: &Expr) -> Option<BigRational> {
    exact(e).filter(|r| r.den.to_i128().is_some_and(|d| d <= 1_000_000_000))
}

/// A quotient of integer literals, as `big_to_expr` writes it.
fn literal_ratio(e: &Expr) -> bool {
    match e {
        Expr::Neg(a) => literal_ratio(a),
        Expr::Div(a, b) => [a, b].iter().all(|v| exact(v).is_some_and(|r| r.is_integer())),
        Expr::ExactInt(_) => true,
        _ => false,
    }
}

/// Powers of decimal entries (`0.3^40`) read better as decimals than over `10^40`.
fn long_decimal(r: &BigRational) -> bool {
    if r.is_integer() || r.den.to_i128().is_some_and(|d| d <= 1_000_000_000) {
        return false;
    }
    let mut den = r.den.clone();
    for p in [2, 5] {
        let p = BigRational::from_int(BigInt::from_i64(p));
        while let Some(q) = (BigRational::from_int(den.clone()) / p.clone()).filter(BigRational::is_integer) {
            den = q.num;
        }
    }
    den == BigInt::one()
}

fn entry_latex(e: &Expr) -> String {
    if literal_ratio(e) && let Some(r) = exact(e).filter(|r| !long_decimal(r)) {
        return big_latex(&r);
    }
    if let Some(r) = small_exact(e) {
        return big_latex(&r);
    }
    let s = simplify(e);
    if let Some(v) = numeric(&s) {
        return crate::complex::format_real_precise(v);
    }
    expr_to_latex(&s)
}

impl MatValue {
    pub fn to_latex(&self) -> String {
        match self {
            MatValue::Scalar(e) => entry_latex(e),
            MatValue::Matrix(m) => {
                let rows: Vec<String> =
                    m.iter().map(|r| r.iter().map(entry_latex).collect::<Vec<_>>().join(" & ")).collect();
                format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "))
            }
            MatValue::Named(items) => items
                .iter()
                .map(|(name, v)| if name.is_empty() { v.to_latex() } else { format!("{name} = {}", v.to_latex()) })
                .collect::<Vec<_>>()
                .join(",\\quad "),
        }
    }
}

// ---------------------------------------------------------------------------------------
// Matrix helpers on Expr entries

type M = Vec<Vec<Expr>>;

fn dims(m: &M) -> (usize, usize) {
    (m.len(), m.first().map_or(0, Vec::len))
}

fn add_e(a: &Expr, b: &Expr) -> Expr {
    simplify(&Expr::Add(Box::new(a.clone()), Box::new(b.clone())))
}

fn mul_e(a: &Expr, b: &Expr) -> Expr {
    simplify(&Expr::Mul(Box::new(a.clone()), Box::new(b.clone())))
}

fn sub_e(a: &Expr, b: &Expr) -> Expr {
    simplify(&Expr::Sub(Box::new(a.clone()), Box::new(b.clone())))
}

fn neg_e(a: &Expr) -> Expr {
    simplify(&Expr::Neg(Box::new(a.clone())))
}

fn div_e(a: &Expr, b: &Expr) -> Expr {
    if let (Some(x), Some(y)) = (exact(a), exact(b))
        && let Some(q) = x / y
    {
        return big_to_expr(&q);
    }
    simplify(&Expr::Div(Box::new(a.clone()), Box::new(b.clone())))
}

fn identity(n: usize) -> M {
    (0..n).map(|i| (0..n).map(|j| num(if i == j { 1.0 } else { 0.0 })).collect()).collect()
}

fn transpose(m: &M) -> M {
    let (r, c) = dims(m);
    (0..c).map(|j| (0..r).map(|i| m[i][j].clone()).collect()).collect()
}

fn madd(a: &M, b: &M, sign: f64) -> Result<M, String> {
    if dims(a) != dims(b) {
        let ((r1, c1), (r2, c2)) = (dims(a), dims(b));
        return Err(format!("Boyut uyuşmazlığı: {r1}×{c1} ve {r2}×{c2} matrisleri toplanamaz"));
    }
    Ok(a.iter()
        .zip(b)
        .map(|(ra, rb)| ra.iter().zip(rb).map(|(x, y)| if sign > 0.0 { add_e(x, y) } else { sub_e(x, y) }).collect())
        .collect())
}

fn mmul(a: &M, b: &M) -> Result<M, String> {
    let ((r1, c1), (r2, c2)) = (dims(a), dims(b));
    if c1 != r2 {
        return Err(format!("Boyut uyuşmazlığı: {r1}×{c1} ile {r2}×{c2} çarpılamaz (iç boyutlar eşit olmalı)"));
    }
    if let (Some(x), Some(y)) = (to_big(a), to_big(b)) {
        let mut out = vec![vec![num(0.0); c2]; r1];
        for i in 0..r1 {
            for j in 0..c2 {
                let mut acc = BigRational::from_int(BigInt::zero());
                for k in 0..c1 {
                    acc = acc + x.data[i][k].clone() * y.data[k][j].clone();
                }
                out[i][j] = big_to_expr(&acc);
            }
        }
        return Ok(out);
    }
    Ok((0..r1)
        .map(|i| {
            (0..c2)
                .map(|j| {
                    let mut acc: Option<Expr> = None;
                    for k in 0..c1 {
                        if numeric(&a[i][k]) == Some(0.0) || numeric(&b[k][j]) == Some(0.0) {
                            continue;
                        }
                        let term = Expr::Mul(Box::new(a[i][k].clone()), Box::new(b[k][j].clone()));
                        acc = Some(match acc {
                            None => term,
                            Some(prev) => Expr::Add(Box::new(prev), Box::new(term)),
                        });
                    }
                    acc.map_or(num(0.0), |e| simplify(&e))
                })
                .collect()
        })
        .collect())
}

fn scale(m: &M, k: &Expr) -> M {
    m.iter().map(|r| r.iter().map(|x| mul_e(k, x)).collect()).collect()
}

fn to_big(m: &M) -> Option<BigRationalMatrix> {
    let data: Option<Vec<Vec<BigRational>>> = m.iter().map(|r| r.iter().map(exact).collect()).collect();
    BigRationalMatrix::new(data?).ok()
}

fn from_big(m: &BigRationalMatrix) -> M {
    m.data.iter().map(|r| r.iter().map(big_to_expr).collect()).collect()
}

fn to_f64(m: &M) -> Option<Matrix> {
    let data: Option<Vec<Vec<f64>>> = m.iter().map(|r| r.iter().map(numeric).collect()).collect();
    Matrix::new(data?).ok()
}

fn from_f64(m: &Matrix) -> M {
    m.data.iter().map(|r| r.iter().map(|v| num(clean(*v))).collect()).collect()
}

fn clean(v: f64) -> f64 {
    if v.abs() < 1e-13 { 0.0 } else { v }
}

fn require_square(m: &M, what: &str) -> Result<usize, String> {
    let (r, c) = dims(m);
    if r != c {
        return Err(format!("{what} yalnızca kare matrisler için tanımlı ({r}×{c} verildi)"));
    }
    Ok(r)
}

fn is_symbolic(m: &M) -> bool {
    m.iter().flatten().any(|e| numeric(e).is_none())
}

fn minor(m: &M, row: usize, col: usize) -> M {
    m.iter()
        .enumerate()
        .filter(|(i, _)| *i != row)
        .map(|(_, r)| r.iter().enumerate().filter(|(j, _)| *j != col).map(|(_, e)| e.clone()).collect())
        .collect()
}

fn det_symbolic(m: &M) -> Expr {
    match m.len() {
        0 => num(1.0),
        1 => m[0][0].clone(),
        2 => sub_e(&mul_e(&m[0][0], &m[1][1]), &mul_e(&m[0][1], &m[1][0])),
        n => {
            let mut acc = num(0.0);
            for j in 0..n {
                let term = mul_e(&m[0][j], &det_symbolic(&minor(m, 0, j)));
                acc = if j % 2 == 0 { add_e(&acc, &term) } else { sub_e(&acc, &term) };
            }
            acc
        }
    }
}

fn det(m: &M) -> Result<Expr, String> {
    let n = require_square(m, "Determinant")?;
    if let Some(b) = to_big(m) {
        return Ok(big_to_expr(&b.determinant()?));
    }
    if n <= MAX_SYMBOLIC || is_symbolic(m) {
        if n > MAX_SYMBOLIC + 2 {
            return Err("Sembolik determinant en fazla 6×6 matrisler için desteklenir".into());
        }
        return Ok(det_symbolic(m));
    }
    let f = to_f64(m).ok_or("Matris girdileri hesaplanamadı")?;
    Ok(num(f.determinant().ok_or("Determinant hesaplanamadı")?))
}

fn adjugate(m: &M) -> Result<M, String> {
    let n = require_square(m, "Ek matris")?;
    if n == 1 {
        return Ok(vec![vec![num(1.0)]]);
    }
    let mut out = vec![vec![num(0.0); n]; n];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            // adj[i][j] = (-1)^{i+j} M_{ji}
            let c = det(&minor(m, j, i))?;
            *cell = if (i + j) % 2 == 0 { c } else { neg_e(&c) };
        }
    }
    Ok(out)
}

fn inverse(m: &M) -> Result<M, String> {
    let n = require_square(m, "Ters matris")?;
    if let Some(b) = to_big(m) {
        return b.inverse().map(|i| from_big(&i)).map_err(|_| "Matris tekil (determinant 0); tersi yok".to_string());
    }
    if is_symbolic(m) {
        if n > MAX_SYMBOLIC {
            return Err("Sembolik ters matris en fazla 4×4 için desteklenir".into());
        }
        let d = det(m)?;
        if numeric(&d) == Some(0.0) {
            return Err("Matris tekil (determinant 0); tersi yok".into());
        }
        return Ok(adjugate(m)?.iter().map(|r| r.iter().map(|x| div_e(x, &d)).collect()).collect());
    }
    let f = to_f64(m).ok_or("Matris girdileri hesaplanamadı")?;
    f.inverse().map(|i| from_f64(&i)).map_err(|_| "Matris tekil; tersi yok".to_string())
}

fn power(m: &M, k: i64) -> Result<M, String> {
    let n = require_square(m, "Matris kuvveti")?;
    let base = if k < 0 { inverse(m)? } else { m.clone() };
    let mut e = k.unsigned_abs();
    if e > 1_000_000 {
        return Err("Matris kuvveti çok büyük".into());
    }
    if e == 0 {
        return Ok(identity(n));
    }
    let checked = |m: M| -> Result<M, String> {
        let long = |b: &BigInt| b.to_string().len() > MAX_POWER_DIGITS;
        if to_big(&m).is_some_and(|b| b.data.iter().flatten().any(|v| long(&v.num) || long(&v.den))) {
            return Err(format!("Matris kuvvetinin kesin sonucu {MAX_POWER_DIGITS} basamağı aşıyor"));
        }
        Ok(m)
    };
    let mut acc: Option<M> = None;
    let mut sq = base;
    while e > 0 {
        if e & 1 == 1 {
            acc = Some(match acc {
                None => sq.clone(),
                Some(a) => checked(mmul(&a, &sq)?)?,
            });
        }
        e >>= 1;
        if e > 0 {
            sq = checked(mmul(&sq, &sq)?)?;
        }
    }
    Ok(acc.unwrap_or_else(|| identity(n)))
}

fn trace(m: &M) -> Result<Expr, String> {
    let n = require_square(m, "İz")?;
    let mut acc = num(0.0);
    for (i, row) in m.iter().enumerate().take(n) {
        acc = add_e(&acc, &row[i]);
    }
    Ok(acc)
}

fn rref(m: &M) -> Result<(M, usize), String> {
    if let Some(b) = to_big(m) {
        let (r, rank) = b.rref()?;
        return Ok((from_big(&r), rank));
    }
    let f = to_f64(m).ok_or("RREF/rank sayısal girdiler gerektirir")?;
    let (r, rank) = f.rref();
    Ok((from_f64(&r), rank))
}

fn nullspace(m: &M) -> Result<Vec<M>, String> {
    let (r, rank) = rref(m)?;
    let (_, cols) = dims(m);
    let mut pivots = Vec::new();
    let mut row = 0;
    for c in 0..cols {
        if row < rank && numeric(&r[row][c]).is_some_and(|v| v != 0.0) {
            pivots.push((row, c));
            row += 1;
        }
    }
    let pivot_cols: Vec<usize> = pivots.iter().map(|p| p.1).collect();
    let mut basis = Vec::new();
    for free in (0..cols).filter(|c| !pivot_cols.contains(c)) {
        let mut v = vec![num(0.0); cols];
        v[free] = num(1.0);
        for (pr, pc) in &pivots {
            v[*pc] = neg_e(&r[*pr][free]);
        }
        basis.push(v.into_iter().map(|e| vec![e]).collect());
    }
    Ok(basis)
}

fn charpoly(m: &M) -> Result<Expr, String> {
    let n = require_square(m, "Karakteristik polinom")?;
    if n > MAX_SYMBOLIC + 2 {
        return Err("Karakteristik polinom en fazla 6×6 için desteklenir".into());
    }
    let lambda = Expr::Var("λ".into());
    let shifted: M = m
        .iter()
        .enumerate()
        .map(|(i, r)| r.iter().enumerate().map(|(j, e)| if i == j { sub_e(&lambda, e) } else { neg_e(e) }).collect())
        .collect();
    let p = det_symbolic(&shifted);
    Ok(crate::cas::simplify_algebraic(&p))
}

fn eigen(m: &M) -> Result<MatValue, String> {
    require_square(m, "Özdeğer")?;
    let f = to_f64(m).ok_or("Özdeğerler sayısal girdiler gerektirir")?;
    let mut vals = f.eigenvalues()?;
    vals.sort_by(|a, b| a.re.total_cmp(&b.re).then(a.im.total_cmp(&b.im)));
    let exact_vals = to_big(m).and_then(|b| {
        let rm = crate::linalg::RationalMatrix::new(
            b.data.iter().map(|r| r.iter().map(|x| x.to_rational()).collect::<Option<Vec<_>>>()).collect::<Option<Vec<_>>>()?,
        )
        .ok()?;
        let ev = rm.rational_eigenvalues().ok()?;
        (ev.len() == f.rows).then_some(ev)
    });
    // 2×2 rational with irrational or complex roots: (tr ± √Δ)/2 exactly.
    if exact_vals.is_none()
        && f.rows == 2
        && let Some(b) = to_big(m)
    {
        let tr = b.data[0][0].clone() + b.data[1][1].clone();
        let dt = b.data[0][0].clone() * b.data[1][1].clone() - b.data[0][1].clone() * b.data[1][0].clone();
        let disc = tr.clone() * tr.clone() - BigRational::from_int(BigInt::from_i128(4)) * dt;
        // λ = (tr ± √Δ)/2 written in closed form; √Δ is reduced to k√m for integer Δ.
        let negative = disc.num.is_negative();
        let abs_disc = if negative { -disc } else { disc };
        let mut km: Option<(i128, i128)> = None;
        let radical = match abs_disc.to_rational().filter(|r| r.den == 1).map(|r| r.num) {
            Some(d) if d > 0 => {
                let (k, m) = crate::number_theory::square_part(d);
                km = Some((k, m));
                if m == 1 { k.to_string() } else if k == 1 { format!("\\sqrt{{{m}}}") } else { format!("{k}\\sqrt{{{m}}}") }
            }
            _ => format!("\\sqrt{{{}}}", big_latex(&abs_disc)),
        };
        // Δ = -k²: λ = tr/2 ± (k/2) i with rational parts.
        if negative && let Ok(k) = radical.parse::<i128>() {
            let two = BigRational::from_int(BigInt::from_i128(2));
            let re = (tr.clone() / two.clone()).unwrap_or_else(|| tr.clone());
            let im = (BigRational::from_int(BigInt::from_i128(k)) / two).unwrap_or_else(|| tr.clone());
            let im_text = if im == BigRational::from_int(BigInt::one()) { "i".to_string() } else { format!("{} i", big_latex(&im)) };
            let fmt = |sign: &str| {
                if re.is_zero() {
                    Expr::Var(if sign == "-" { format!("-{im_text}") } else { im_text.clone() })
                } else {
                    Expr::Var(format!("{} {sign} {im_text}", big_latex(&re)))
                }
            };
            return Ok(MatValue::Named(vec![("\\lambda".to_string(), MatValue::Matrix(vec![vec![fmt("-"), fmt("+")]]))]));
        }
        // Even k: (t ± k√m)/2 = t/2 ± (k/2)√m.
        if let Some((k, m)) = km
            && k % 2 == 0
        {
            let two = BigRational::from_int(BigInt::from_i128(2));
            let half_t = (tr.clone() / two).unwrap_or_else(|| tr.clone());
            let coef = if k / 2 == 1 { String::new() } else { (k / 2).to_string() };
            let unit = if negative { "\\,i" } else { "" };
            let rad = format!("{coef}\\sqrt{{{m}}}{unit}");
            let fmt = |sign: &str| {
                Expr::Var(if half_t.is_zero() {
                    if sign == "-" { format!("-{rad}") } else { rad.clone() }
                } else {
                    format!("{} {sign} {rad}", big_latex(&half_t))
                })
            };
            return Ok(MatValue::Named(vec![("\\lambda".to_string(), MatValue::Matrix(vec![vec![fmt("-"), fmt("+")]]))]));
        }
        let radical = if negative { format!("{radical}\\,i") } else { radical };
        let t = big_latex(&tr);
        let lam = |sign: &str| -> Expr {
            let body = if t == "0" {
                if sign == "-" { format!("-\\frac{{{radical}}}{{2}}") } else { format!("\\frac{{{radical}}}{{2}}") }
            } else {
                format!("\\frac{{{t} {sign} {radical}}}{{2}}")
            };
            Expr::Var(body)
        };
        let (lo, hi) = (lam("-"), lam("+"));
        return Ok(MatValue::Named(vec![("\\lambda".to_string(), MatValue::Matrix(vec![vec![lo, hi]]))]));
    }
    // 3×3 / 4×4 rational: closed forms from the characteristic polynomial (Cardano / Ferrari).
    let closed = if exact_vals.is_none() && (3..=4).contains(&f.rows) {
        to_big(m).and_then(|b| {
            let rm = crate::linalg::RationalMatrix::new(
                b.data.iter().map(|r| r.iter().map(|x| x.to_rational()).collect::<Option<Vec<_>>>()).collect::<Option<Vec<_>>>()?,
            )
            .ok()?;
            let roots = crate::algebra::polynomial_roots_exact(&rm.characteristic_polynomial().ok()?)?;
            // Must agree with the numeric spectrum.
            let ok = roots.len() == vals.len()
                && roots.iter().all(|(_, (re, im))| vals.iter().any(|z| (z.re - re).abs() + (z.im - im).abs() < 1e-6 * (1.0 + z.abs())));
            ok.then(|| roots.into_iter().map(|(l, _)| Expr::Var(l)).collect::<Vec<_>>())
        })
    } else {
        None
    };
    let list: Vec<Expr> = match (exact_vals, closed) {
        (Some(ev), _) => ev.iter().map(|r| big_to_expr(&BigRational::from_rational(*r))).collect(),
        (None, Some(c)) => c,
        (None, None) => vals
            .iter()
            .map(|z| {
                let (re, im) = (clean(z.re), clean(z.im));
                if im == 0.0 {
                    num(re)
                } else {
                    Expr::Add(Box::new(num(re)), Box::new(Expr::Mul(Box::new(num(im)), Box::new(Expr::Var("i".into())))))
                }
            })
            .collect(),
    };
    let mut items = vec![("\\lambda".to_string(), MatValue::Matrix(vec![list]))];
    for (k, (lambda, v)) in f.real_eigenvectors().into_iter().enumerate() {
        let scale = v.iter().copied().filter(|x| x.abs() > 1e-12).fold(0.0_f64, |a, x| if a == 0.0 { x } else { a });
        let v: Vec<Vec<Expr>> = v.iter().map(|x| vec![num(clean(if scale != 0.0 { x / scale } else { *x }))]).collect();
        items.push((format!("v_{{{}}}\\,(\\lambda={})", k + 1, crate::complex::format_real_precise(clean(lambda))), MatValue::Matrix(v)));
    }
    Ok(MatValue::Named(items))
}

/// Primary matrix functions in real arithmetic, each checked against its defining identity.
fn matrix_function(name: &str, m: &M) -> Result<M, String> {
    require_square(m, "Matris fonksiyonu")?;
    let a = to_f64(m).ok_or("Matris fonksiyonu sayısal girdiler gerektirir")?;
    let n = a.rows;
    let id = Matrix::identity(n);
    let norm1 = |x: &Matrix| x.data.iter().map(|r| r.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max);
    let close = |x: &Matrix, y: &Matrix| -> bool {
        let d = x.sub(y).map(|d| norm1(&d)).unwrap_or(f64::INFINITY);
        d <= 1e-8 * (1.0 + norm1(y))
    };
    let exp = |x: &Matrix| -> Result<Matrix, String> { to_f64(&expm(&from_f64(x))?).ok_or_else(|| "exp".to_string()) };
    // sin and cos together: Taylor on A/2^s, then cos 2X = 2cos²X − I, sin 2X = 2 sin X cos X.
    let sincos = || -> Result<(Matrix, Matrix), String> {
        let nm = norm1(&a);
        let s = if nm > 0.25 { (nm / 0.25).log2().ceil() as i32 } else { 0 };
        let x = a.scale(1.0 / 2f64.powi(s));
        let x2 = x.mul(&x)?;
        let (mut sn, mut cs) = (x.clone(), id.clone());
        let (mut ts, mut tc) = (x.clone(), id.clone());
        for k in 1..=14 {
            let k = k as f64;
            ts = ts.mul(&x2)?.scale(-1.0 / ((2.0 * k) * (2.0 * k + 1.0)));
            tc = tc.mul(&x2)?.scale(-1.0 / ((2.0 * k - 1.0) * (2.0 * k)));
            sn = sn.add(&ts)?;
            cs = cs.add(&tc)?;
        }
        for _ in 0..s {
            let new_s = sn.mul(&cs)?.scale(2.0);
            cs = cs.mul(&cs)?.scale(2.0).sub(&id)?;
            sn = new_s;
        }
        Ok((sn, cs))
    };
    let sqrtm = |x: &Matrix| -> Result<Matrix, String> {
        // Denman–Beavers: Y → √A, Z → √A⁻¹.
        let (mut y, mut z) = (x.clone(), id.clone());
        for _ in 0..100 {
            let yi = y.inverse().map_err(|_| "Karekök: matrisin negatif/sıfır özdeğeri var (gerçel karekök yok)".to_string())?;
            let zi = z.inverse().map_err(|_| "Karekök: yineleme tekilleşti".to_string())?;
            let ny = y.add(&zi)?.scale(0.5);
            let nz = z.add(&yi)?.scale(0.5);
            let done = close(&ny, &y);
            y = ny;
            z = nz;
            if done {
                break;
            }
        }
        if !close(&y.mul(&y)?, x) {
            return Err("Karekök: gerçel birincil karekök bulunamadı (negatif özdeğer olabilir)".into());
        }
        Ok(y)
    };
    let out = match name {
        "sin" => sincos()?.0,
        "cos" => sincos()?.1,
        "tan" => {
            let (s, c) = sincos()?;
            s.mul(&c.inverse().map_err(|_| "tan: cos(A) tekil".to_string())?)?
        }
        "sinh" | "cosh" | "tanh" => {
            let (e, em) = (exp(&a)?, exp(&a.scale(-1.0))?);
            let (sh, ch) = (e.sub(&em)?.scale(0.5), e.add(&em)?.scale(0.5));
            match name {
                "sinh" => sh,
                "cosh" => ch,
                _ => sh.mul(&ch.inverse()?)?,
            }
        }
        "sqrt" | "sqrtm" => sqrtm(&a)?,
        _ => {
            // log: inverse scaling and squaring, then the series of log(I + X).
            let mut x = a.clone();
            let mut k = 0;
            while x.sub(&id).map(|d| norm1(&d)).unwrap_or(f64::INFINITY) > 0.2 {
                x = sqrtm(&x).map_err(|_| "Logaritma: gerçel birincil logaritma yok (negatif/sıfır özdeğer)".to_string())?;
                k += 1;
                if k > 60 {
                    return Err("Logaritma yakınsamadı".into());
                }
            }
            let d = x.sub(&id)?;
            let (mut sum, mut term) = (Matrix::zeros(n, n), id.clone());
            for j in 1..=60 {
                term = term.mul(&d)?;
                sum = sum.add(&term.scale(if j % 2 == 1 { 1.0 } else { -1.0 } / j as f64))?;
            }
            let l = sum.scale(2f64.powi(k));
            if !close(&exp(&l)?, &a) {
                return Err("Logaritma: doğrulama başarısız".into());
            }
            l
        }
    };
    if out.data.iter().flatten().any(|v| !v.is_finite()) {
        return Err("Matris fonksiyonu sonlu değil".into());
    }
    Ok(from_f64(&out))
}

fn expm(m: &M) -> Result<M, String> {
    require_square(m, "Matris üsteli")?;
    let a = to_f64(m).ok_or("Matris üsteli sayısal girdiler gerektirir")?;
    let n = a.rows;
    let norm = a.data.iter().map(|r| r.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max);
    let s = if norm > 0.5 { (norm / 0.5).log2().ceil() as i32 } else { 0 };
    let scaled = a.scale(1.0 / 2f64.powi(s));
    // Taylor series of the scaled matrix (‖A‖ ≤ 1/2: 20 terms reach machine precision).
    let mut result = Matrix::identity(n);
    let mut term = Matrix::identity(n);
    for k in 1..=24 {
        term = term.mul(&scaled)?.scale(1.0 / k as f64);
        result = result.add(&term)?;
    }
    for _ in 0..s {
        result = result.mul(&result)?;
    }
    Ok(from_f64(&result))
}

fn kron(a: &M, b: &M) -> M {
    let ((r1, c1), (r2, c2)) = (dims(a), dims(b));
    (0..r1 * r2)
        .map(|i| (0..c1 * c2).map(|j| mul_e(&a[i / r2][j / c2], &b[i % r2][j % c2])).collect())
        .collect()
}

fn direct_sum(a: &M, b: &M) -> M {
    let ((r1, c1), (r2, c2)) = (dims(a), dims(b));
    (0..r1 + r2)
        .map(|i| {
            (0..c1 + c2)
                .map(|j| match (i < r1, j < c1) {
                    (true, true) => a[i][j].clone(),
                    (false, false) => b[i - r1][j - c1].clone(),
                    _ => num(0.0),
                })
                .collect()
        })
        .collect()
}

fn is_vector(m: &M) -> bool {
    let (r, c) = dims(m);
    r == 1 || c == 1
}

fn flat(m: &M) -> Vec<Expr> {
    m.iter().flatten().cloned().collect()
}

fn dot(a: &M, b: &M) -> Result<Expr, String> {
    let (x, y) = (flat(a), flat(b));
    if x.len() != y.len() {
        return Err(format!("İç çarpım için vektör uzunlukları eşit olmalı ({} ve {})", x.len(), y.len()));
    }
    let mut acc = num(0.0);
    for (p, q) in x.iter().zip(&y) {
        acc = add_e(&acc, &mul_e(p, q));
    }
    Ok(acc)
}

fn cross(a: &M, b: &M) -> Result<M, String> {
    let (x, y) = (flat(a), flat(b));
    if x.len() != 3 || y.len() != 3 {
        return Err("Vektörel çarpım yalnızca 3 boyutlu vektörler için tanımlı".into());
    }
    let c = |i: usize, j: usize| sub_e(&mul_e(&x[i], &y[j]), &mul_e(&x[j], &y[i]));
    let v = vec![c(1, 2), c(2, 0), c(0, 1)];
    Ok(if dims(a).0 == 1 { vec![v] } else { v.into_iter().map(|e| vec![e]).collect() })
}

fn frobenius(m: &M) -> Expr {
    let mut acc = num(0.0);
    for e in m.iter().flatten() {
        acc = add_e(&acc, &mul_e(e, e));
    }
    if let Some(r) = exact(&acc)
        && let Some(v) = r.to_rational()
        && v.den == 1
    {
        let s = (v.num as f64).sqrt();
        if s.fract() == 0.0 {
            return num(s);
        }
    }
    simplify(&Expr::Call("sqrt".into(), Box::new(acc)))
}

fn spectral_norm(m: &M) -> Result<Expr, String> {
    let f = to_f64(m).ok_or("2-normu sayısal girdiler gerektirir")?;
    let (_, s, _) = f.svd()?;
    Ok(num(s.iter().copied().fold(0.0, f64::max)))
}

fn solve(a: &M, b: &M) -> Result<MatValue, String> {
    let (r, c) = dims(a);
    if dims(b).0 != r {
        return Err(format!("Ax=b: A {r}×{c}, b {} satırlı; satır sayıları eşit olmalı", dims(b).0));
    }
    let aug: M = a.iter().zip(b).map(|(ra, rb)| ra.iter().chain(rb.iter()).cloned().collect()).collect();
    let (rr, rank_aug) = rref(&aug)?;
    let (_, rank_a) = rref(a)?;
    if rank_aug > rank_a {
        return Ok(MatValue::Named(vec![("".into(), MatValue::Scalar(Expr::Var("\\text{Çözüm yok (tutarsız sistem)}".into())))]));
    }
    if rank_a == c {
        let x: M = (0..c).map(|i| rr[i][c..].to_vec()).collect();
        return Ok(MatValue::Named(vec![("x".into(), MatValue::Matrix(x))]));
    }
    // Infinitely many: particular solution + null-space basis.
    let mut particular = vec![vec![num(0.0); dims(b).1]; c];
    let mut row = 0;
    for col in 0..c {
        if row < rank_a && numeric(&rr[row][col]).is_some_and(|v| v != 0.0) {
            particular[col] = rr[row][c..].to_vec();
            row += 1;
        }
    }
    let mut items = vec![("x_p".to_string(), MatValue::Matrix(particular))];
    for (k, v) in nullspace(a)?.into_iter().enumerate() {
        items.push((format!("n_{{{}}}", k + 1), MatValue::Matrix(v)));
    }
    items.push(("".into(), MatValue::Scalar(Expr::Var(format!("\\text{{Sonsuz çözüm: }} x = x_p + \\sum t_k n_k\\ ({} serbest değişken)", c - rank_a)))));
    Ok(MatValue::Named(items))
}

fn decomposition(name: &str, m: &M) -> Result<MatValue, String> {
    let f = to_f64(m).ok_or("Ayrışımlar sayısal girdiler gerektirir")?;
    let named = |pairs: Vec<(&str, Matrix)>| {
        MatValue::Named(pairs.into_iter().map(|(n, m)| (n.to_string(), MatValue::Matrix(from_f64(&m)))).collect())
    };
    Ok(match name {
        "lu" => {
            let (l, u, perm) = f.lu()?;
            let mut p = Matrix::zeros(f.rows, f.rows);
            for (i, &pi) in perm.iter().enumerate() {
                p.data[i][pi] = 1.0;
            }
            named(vec![("P", p), ("L", l), ("U", u)])
        }
        "qr" => {
            let (q, r) = f.qr()?;
            named(vec![("Q", q), ("R", r)])
        }
        "chol" | "cholesky" => named(vec![("L", f.cholesky()?)]),
        _ => {
            let (u, s, v) = f.svd()?;
            let sigma = Matrix::new(vec![s.clone()])?;
            named(vec![("U", u), ("\\Sigma", sigma), ("V", v)])
        }
    })
}

// ---------------------------------------------------------------------------------------
// Parsing

const MATRIX_FUNCS: &[&str] = &[
    "det", "tr", "trace", "rank", "rref", "adj", "null", "inv", "eig", "exp", "lu", "qr", "svd", "chol",
    "cholesky", "charpoly", "solve", "transpose", "norm", "kron", "diag", "dot", "cross", "sin", "cos", "tan",
    "sinh", "cosh", "tanh", "sqrt", "sqrtm", "log", "ln", "logm", "jordan",
];

/// Whether the list holds a (non-`cases`) matrix anywhere.
pub fn contains_matrix(list: &MathList) -> bool {
    list.nodes.iter().any(node_has_matrix)
}

/// Like [`contains_matrix`], also looking into fractions.
pub fn contains_matrix_anywhere(list: &MathList) -> bool {
    contains_matrix(list)
        || list.nodes.iter().any(|n| matches!(n, Node::Fraction { num, den, .. } if contains_matrix(num) || contains_matrix(den)))
}

fn node_has_matrix(n: &Node) -> bool {
    match n {
        Node::Matrix { kind, .. } => !matches!(
            kind,
            MatrixKind::Cases | MatrixKind::Aligned | MatrixKind::Align | MatrixKind::AlignStar
        ),
        Node::Script { base, .. } => contains_matrix(base),
        Node::Delimiter { body, .. } => contains_matrix(body),
        Node::Radical { radicand, index: None } => contains_matrix(radicand),
        _ => false,
    }
}

fn symbol(n: &Node) -> Option<&str> {
    match n {
        Node::Symbol { display, .. } => Some(display.as_str()),
        _ => None,
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Op {
    Add,
    Sub,
    Mul,
    Cross,
    Kron,
    DirectSum,
}

fn op_of(n: &Node) -> Option<Op> {
    match symbol(n)? {
        "+" => Some(Op::Add),
        "-" | "−" => Some(Op::Sub),
        "·" | "⋅" | "*" | "∗" => Some(Op::Mul),
        "×" => Some(Op::Cross),
        "⊗" => Some(Op::Kron),
        "⊕" => Some(Op::DirectSum),
        _ => None,
    }
}

fn function_name(n: &Node) -> Option<&str> {
    match n {
        Node::Function { name } => Some(name.as_str()),
        _ => None,
    }
}

struct P<'a> {
    nodes: &'a [Node],
    i: usize,
    vars: &'a HashMap<String, f64>,
}

impl<'a> P<'a> {
    fn expr(&mut self) -> Result<MatValue, String> {
        let mut acc = self.term()?;
        while let Some(op @ (Op::Add | Op::Sub)) = self.nodes.get(self.i).and_then(op_of) {
            self.i += 1;
            let rhs = self.term()?;
            acc = combine(acc, rhs, op)?;
        }
        Ok(acc)
    }

    fn term(&mut self) -> Result<MatValue, String> {
        let mut acc = self.unary()?;
        loop {
            match self.nodes.get(self.i) {
                None => break,
                Some(n) => match op_of(n) {
                    Some(op @ (Op::Mul | Op::Cross | Op::Kron | Op::DirectSum)) => {
                        self.i += 1;
                        let rhs = self.unary()?;
                        acc = combine(acc, rhs, op)?;
                    }
                    Some(_) => break,
                    None if symbol(n) == Some(",") => break,
                    None => {
                        let rhs = self.unary()?;
                        acc = combine(acc, rhs, Op::Mul)?;
                    }
                },
            }
        }
        Ok(acc)
    }

    fn unary(&mut self) -> Result<MatValue, String> {
        if let Some(Op::Sub) = self.nodes.get(self.i).and_then(op_of) {
            self.i += 1;
            let v = self.unary()?;
            return combine(MatValue::Scalar(num(-1.0)), v, Op::Mul);
        }
        if let Some(Op::Add) = self.nodes.get(self.i).and_then(op_of) {
            self.i += 1;
        }
        self.operand()
    }

    fn operand(&mut self) -> Result<MatValue, String> {
        let node = self.nodes.get(self.i).ok_or("Matris ifadesinde işlenen eksik")?.clone();
        // Matrix functions applied to the next operand.
        if let Some(name) = function_name(&node)
            && MATRIX_FUNCS.contains(&name)
            && self.nodes.get(self.i + 1).is_some_and(node_has_matrix)
        {
            let name = name.to_string();
            self.i += 1;
            let args = self.arguments()?;
            return apply(&name, args);
        }
        if node_has_matrix(&node) {
            self.i += 1;
            return self.node_value(&node);
        }
        // Identity `I_n`.
        if let Node::Script { base, sub: Some(sub), sup: None } = &node
            && base.nodes.len() == 1
            && symbol(&base.nodes[0]) == Some("I")
        {
            let n = eval(&mathlist_to_expr(sub)?, self.vars)?;
            if n.fract() == 0.0 && (1.0..=64.0).contains(&n) {
                self.i += 1;
                return Ok(MatValue::Matrix(identity(n as usize)));
            }
        }
        // A run of scalar nodes up to the next operator / matrix.
        let start = self.i;
        while let Some(n) = self.nodes.get(self.i) {
            if op_of(n).is_some() || symbol(n) == Some(",") || node_has_matrix(n) {
                break;
            }
            if let Some(name) = function_name(n)
                && MATRIX_FUNCS.contains(&name)
                && self.nodes.get(self.i + 1).is_some_and(node_has_matrix)
            {
                break;
            }
            self.i += 1;
        }
        if self.i == start {
            return Err("Matris ifadesi ayrıştırılamadı".into());
        }
        let list = MathList::from_nodes(self.nodes[start..self.i].to_vec());
        let e = mathlist_to_expr(&list)?;
        Ok(MatValue::Scalar(bind(&e, self.vars)))
    }

    /// Function arguments: a parenthesised comma list or a single operand.
    fn arguments(&mut self) -> Result<Vec<MatValue>, String> {
        if let Some(Node::Delimiter { kind: DelimiterKind::Paren, body }) = self.nodes.get(self.i) {
            let body = body.clone();
            self.i += 1;
            let mut out = Vec::new();
            let mut p = P { nodes: &body.nodes, i: 0, vars: self.vars };
            loop {
                out.push(p.expr()?);
                match p.nodes.get(p.i) {
                    Some(n) if symbol(n) == Some(",") => p.i += 1,
                    None => break,
                    Some(_) => return Err("Fonksiyon argümanı ayrıştırılamadı".into()),
                }
            }
            return Ok(out);
        }
        Ok(vec![self.operand()?])
    }

    fn node_value(&self, node: &Node) -> Result<MatValue, String> {
        match node {
            Node::Radical { radicand, index: None } => match evaluate_list(radicand, self.vars)? {
                MatValue::Matrix(m) => Ok(MatValue::Matrix(matrix_function("sqrt", &m)?)),
                other => Ok(other),
            },
            Node::Matrix { kind, rows } => {
                let m = self.matrix(rows)?;
                if *kind == MatrixKind::Pipe {
                    return Ok(MatValue::Scalar(det(&m)?));
                }
                if *kind == MatrixKind::DoublePipe {
                    return Ok(MatValue::Scalar(frobenius(&m)));
                }
                Ok(MatValue::Matrix(m))
            }
            Node::Delimiter { kind, body } => {
                let v = evaluate_list(body, self.vars)?;
                match (kind, v) {
                    (DelimiterKind::Abs, MatValue::Matrix(m)) => {
                        if is_vector(&m) { Ok(MatValue::Scalar(frobenius(&m))) } else { Ok(MatValue::Scalar(det(&m)?)) }
                    }
                    (DelimiterKind::Norm, MatValue::Matrix(m)) => Ok(MatValue::Scalar(frobenius(&m))),
                    (_, v) => Ok(v),
                }
            }
            Node::Script { base, sup, sub } => {
                let mut v = evaluate_list(base, self.vars)?;
                if let (Some(sub), MatValue::Scalar(e)) = (sub, &v) {
                    // `\|A\|_2`, `\|A\|_F` come through as a norm value with a subscript.
                    let s = crate::export::to_unicode_plain(sub);
                    if s.trim() == "2"
                        && let Node::Delimiter { kind: DelimiterKind::Norm, body } = &base.nodes[0]
                        && let MatValue::Matrix(m) = evaluate_list(body, self.vars)?
                    {
                        v = MatValue::Scalar(spectral_norm(&m)?);
                    } else {
                        v = MatValue::Scalar(e.clone());
                    }
                }
                let Some(sup) = sup else { return Ok(v) };
                let text = crate::export::to_unicode_plain(sup).replace(' ', "");
                let MatValue::Matrix(m) = v else {
                    let e = match v {
                        MatValue::Scalar(e) => e,
                        _ => return Err("Bu sonuca üs uygulanamaz".into()),
                    };
                    let k = mathlist_to_expr(sup)?;
                    return Ok(MatValue::Scalar(simplify(&Expr::Pow(Box::new(e), Box::new(bind(&k, self.vars))))));
                };
                match text.as_str() {
                    "T" | "⊤" | "t" | "′" | "'" => Ok(MatValue::Matrix(transpose(&m))),
                    "H" | "*" | "†" | "∗" => Ok(MatValue::Matrix(transpose(&m))),
                    _ => {
                        let k = eval(&mathlist_to_expr(sup)?, self.vars)?;
                        if k.fract() != 0.0 {
                            return Err("Matris kuvveti tam sayı olmalı".into());
                        }
                        Ok(MatValue::Matrix(power(&m, k as i64)?))
                    }
                }
            }
            _ => Err("Matris ifadesi ayrıştırılamadı".into()),
        }
    }

    fn matrix(&self, rows: &[Vec<MathList>]) -> Result<M, String> {
        let m: M = rows
            .iter()
            .map(|r| r.iter().map(|cell| Ok(bind(&mathlist_to_expr(cell)?, self.vars))).collect::<Result<Vec<_>, String>>())
            .collect::<Result<_, _>>()?;
        let c = m.first().map_or(0, Vec::len);
        if c == 0 || m.iter().any(|r| r.len() != c) {
            return Err("Matrisin tüm satırları aynı sayıda girdi içermeli".into());
        }
        Ok(m)
    }
}

fn bind(e: &Expr, vars: &HashMap<String, f64>) -> Expr {
    let mut out = e.clone();
    for (k, v) in vars {
        out = crate::calculus::substitute(&out, k, &num(*v));
    }
    out
}

fn combine(a: MatValue, b: MatValue, op: Op) -> Result<MatValue, String> {
    use MatValue::{Matrix as Mx, Scalar as Sc};
    Ok(match (a, b, op) {
        (Sc(x), Sc(y), Op::Add) => Sc(add_e(&x, &y)),
        (Sc(x), Sc(y), Op::Sub) => Sc(sub_e(&x, &y)),
        (Sc(x), Sc(y), _) => Sc(mul_e(&x, &y)),
        (Mx(x), Mx(y), Op::Add) => Mx(madd(&x, &y, 1.0)?),
        (Mx(x), Mx(y), Op::Sub) => Mx(madd(&x, &y, -1.0)?),
        (Mx(x), Mx(y), Op::Kron) => Mx(kron(&x, &y)),
        (Mx(x), Mx(y), Op::DirectSum) => Mx(direct_sum(&x, &y)),
        (Mx(x), Mx(y), Op::Cross) if is_vector(&x) && is_vector(&y) && flat(&x).len() == 3 && flat(&y).len() == 3 => {
            Mx(cross(&x, &y)?)
        }
        (Mx(x), Mx(y), Op::Mul) if is_vector(&x) && is_vector(&y) && dims(&x) == dims(&y) && dims(&x).1 == 1 => {
            Sc(dot(&x, &y)?)
        }
        (Mx(x), Mx(y), _) => Mx(mmul(&x, &y)?),
        (Sc(k), Mx(m), Op::Mul | Op::Cross) | (Mx(m), Sc(k), Op::Mul | Op::Cross) => Mx(scale(&m, &k)),
        (Sc(_), Mx(_), _) | (Mx(_), Sc(_), _) => {
            return Err("Matris ile skaler toplanamaz (I_n ile çarpmayı deneyin: A + k I_n)".into());
        }
        _ => return Err("Bu sonuçlar birleştirilemez".into()),
    })
}

fn one_matrix(args: &[MatValue], name: &str) -> Result<M, String> {
    match args {
        [MatValue::Matrix(m)] => Ok(m.clone()),
        _ => Err(format!("{name} bir matris argümanı bekler")),
    }
}

fn two_matrices(args: &[MatValue], name: &str) -> Result<(M, M), String> {
    match args {
        [MatValue::Matrix(a), MatValue::Matrix(b)] => Ok((a.clone(), b.clone())),
        _ => Err(format!("{name} iki matris argümanı bekler: {name}(A, B)")),
    }
}

fn apply(name: &str, args: Vec<MatValue>) -> Result<MatValue, String> {
    use MatValue::{Matrix as Mx, Scalar as Sc};
    Ok(match name {
        "det" => Sc(det(&one_matrix(&args, name)?)?),
        "tr" | "trace" => Sc(trace(&one_matrix(&args, name)?)?),
        "rank" => Sc(num(rref(&one_matrix(&args, name)?)?.1 as f64)),
        "rref" => Mx(rref(&one_matrix(&args, name)?)?.0),
        "adj" => Mx(adjugate(&one_matrix(&args, name)?)?),
        "inv" => Mx(inverse(&one_matrix(&args, name)?)?),
        "transpose" => Mx(transpose(&one_matrix(&args, name)?)),
        "null" => {
            let basis = nullspace(&one_matrix(&args, name)?)?;
            if basis.is_empty() {
                MatValue::Named(vec![("\\operatorname{null}".into(), Sc(Expr::Var("\\{0\\}".into())))])
            } else {
                MatValue::Named(basis.into_iter().enumerate().map(|(k, v)| (format!("n_{{{}}}", k + 1), Mx(v))).collect())
            }
        }
        "jordan" => jordan::jordan(&one_matrix(&args, name)?)?,
        "eig" => eigen(&one_matrix(&args, name)?)?,
        "exp" => Mx(expm(&one_matrix(&args, name)?)?),
        "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "sqrt" | "sqrtm" | "log" | "ln" | "logm" => {
            Mx(matrix_function(name, &one_matrix(&args, name)?)?)
        }
        "charpoly" => Sc(charpoly(&one_matrix(&args, name)?)?),
        "norm" => Sc(frobenius(&one_matrix(&args, name)?)),
        "lu" | "qr" | "svd" | "chol" | "cholesky" => decomposition(name, &one_matrix(&args, name)?)?,
        "diag" => {
            let m = one_matrix(&args, name)?;
            if is_vector(&m) {
                let v = flat(&m);
                let n = v.len();
                Mx((0..n).map(|i| (0..n).map(|j| if i == j { v[i].clone() } else { num(0.0) }).collect()).collect())
            } else {
                let n = dims(&m).0.min(dims(&m).1);
                Mx(vec![(0..n).map(|i| m[i][i].clone()).collect()])
            }
        }
        "solve" => {
            let (a, b) = two_matrices(&args, name)?;
            solve(&a, &b)?
        }
        "kron" => {
            let (a, b) = two_matrices(&args, name)?;
            Mx(kron(&a, &b))
        }
        "dot" => {
            let (a, b) = two_matrices(&args, name)?;
            Sc(dot(&a, &b)?)
        }
        "cross" => {
            let (a, b) = two_matrices(&args, name)?;
            Mx(cross(&a, &b)?)
        }
        _ => return Err(format!("Bilinmeyen matris fonksiyonu: {name}")),
    })
}

fn evaluate_list(list: &MathList, vars: &HashMap<String, f64>) -> Result<MatValue, String> {
    let nodes: Vec<Node> = list.nodes.iter().filter(|n| !matches!(n, Node::Styled { style: crate::ast::StyleKind::Space(_), .. })).cloned().collect();
    let mut p = P { nodes: &nodes, i: 0, vars };
    let v = p.expr()?;
    if p.i != nodes.len() {
        return Err("Matris ifadesinin sonu ayrıştırılamadı".into());
    }
    Ok(v)
}

/// Evaluate a LaTeX expression that contains matrices.
pub fn evaluate_matrix_expr(list: &MathList, vars: &HashMap<String, f64>) -> Result<MatValue, String> {
    evaluate_list(list, vars)
}

/// Replaces symbols named in `defs` by their (parenthesised) definitions.
pub fn substitute_symbols(list: &MathList, defs: &HashMap<String, MathList>) -> MathList {
    let go = |l: &MathList| substitute_symbols(l, defs);
    MathList::from_nodes(
        list.nodes
            .iter()
            .map(|n| match n {
                Node::Symbol { display, .. } if defs.contains_key(display) => {
                    Node::Delimiter { kind: DelimiterKind::Paren, body: defs[display].clone() }
                }
                Node::Script { base, sup, sub } => {
                    // `A^T` is a transpose even when a matrix named `T` exists.
                    let transpose = sup.as_ref().is_some_and(|s| crate::export::to_unicode_plain(s).trim() == "T");
                    Node::Script {
                        base: go(base),
                        sup: sup.as_ref().map(|s| if transpose { s.clone() } else { go(s) }),
                        sub: sub.clone(),
                    }
                }
                Node::Delimiter { kind, body } => Node::Delimiter { kind: *kind, body: go(body) },
                Node::Radical { radicand, index } => Node::Radical { radicand: go(radicand), index: index.clone() },
                Node::Fraction { num, den, kind } => Node::Fraction { num: go(num), den: go(den), kind: *kind },
                Node::Matrix { kind, rows } => {
                    Node::Matrix { kind: *kind, rows: rows.iter().map(|r| r.iter().map(go).collect()).collect() }
                }
                other => other.clone(),
            })
            .collect(),
    )
}

fn node_count(list: &MathList) -> usize {
    list.nodes
        .iter()
        .map(|n| match n {
            Node::Script { base, .. } => 1 + node_count(base),
            Node::Delimiter { body, .. } => 1 + node_count(body),
            Node::Matrix { rows, .. } => 1 + rows.iter().flatten().map(node_count).sum::<usize>(),
            _ => 1,
        })
        .sum()
}

/// Statements separated by `;` or line breaks: `A := …; B := …; A B`. Returns the value of the
/// last one. A name must be defined before it is used.
pub fn evaluate_matrix_program(source: &str, vars: &HashMap<String, f64>) -> Result<MatValue, String> {
    let mut statements = vec![String::new()];
    let mut previous = ' ';
    for c in source.chars() {
        // `\;` is a LaTeX space
        if c == '\n' || c == ';' && previous != '\\' {
            statements.push(String::new());
        } else if let Some(s) = statements.last_mut() {
            s.push(c);
        }
        previous = c;
    }
    let mut defs: HashMap<String, MathList> = HashMap::new();
    let mut last = None;
    for text in statements.iter().map(|s| s.trim()).filter(|s| !s.is_empty()) {
        let parts = [":=", "≔", "\\coloneqq", "\\coloneq"].iter().find_map(|t| text.split_once(t));
        let (name, body) = parts.map_or((None, text), |(n, b)| (Some(n.trim()), b));
        if let Some(n) = name
            && !crate::evaluation_scope::is_valid_ident(n)
        {
            return Err(format!("Geçersiz ad: {n}"));
        }
        let names: Vec<String> = defs.keys().cloned().collect();
        let list = crate::cas::coalesce_known_aliases(&crate::parse_auto(body), &names);
        let list = substitute_symbols(&list, &defs);
        if node_count(&list) > 50_000 {
            return Err("Tanımlar zinciri çok uzun".into());
        }
        last = Some(evaluate_list(&list, vars)?);
        if let Some(n) = name {
            if let Some(MatValue::Named(_)) = last {
                return Err(format!("{n} tek bir matris veya sayı olmalı"));
            }
            defs.insert(n.to_string(), list);
        }
    }
    last.ok_or_else(|| "Boş ifade".into())
}

/// LaTeX in, LaTeX out; accepts definitions like [`evaluate_matrix_program`].
pub fn evaluate_matrix_latex(source: &str) -> Result<String, String> {
    Ok(evaluate_matrix_program(source, &HashMap::new())?.to_latex())
}
