//! Fundamental matrices. Columns are kept separate through verification, including for IVPs.
use super::super::{add_clean as add, mul_clean as mul, neg_clean as neg};
use super::*;
use crate::linear::{cofactor, determinant};

struct Basis {
    phi: Rows,
    particular: Vec<Expr>,
    method: &'static str,
}

fn sum(values: impl Iterator<Item = Expr>) -> Expr {
    simplify(&values.fold(Num(0.), add))
}
fn dot(a: &[Expr], b: &[Expr]) -> Expr {
    sum(a.iter().zip(b).map(|(x, y)| mul(x.clone(), y.clone())))
}
fn apply(a: &Rows, b: &[Expr]) -> Vec<Expr> {
    a.iter().map(|r| dot(r, b)).collect()
}
fn transpose(a: &Rows) -> Rows {
    (0..a[0].len())
        .map(|i| a.iter().map(|r| r[i].clone()).collect())
        .collect()
}
fn times(a: &Rows, b: &Rows) -> Rows {
    let bt = transpose(b);
    a.iter().map(|r| apply(&bt, r)).collect()
}
fn numbers(a: &Matrix) -> Rows {
    a.data.iter().map(|r| r.iter().copied().map(num).collect()).collect()
}
fn evaluate(a: &Rows, t: &str, x: f64) -> Option<Matrix> {
    Matrix::new(
        a.iter()
            .map(|r| r.iter().map(|e| at(e, t, x)).collect())
            .collect::<Option<_>>()?,
    )
    .ok()
}
fn identity(n: usize) -> Rows {
    numbers(&Matrix::identity(n))
}
fn size(e: &Expr) -> usize {
    let mut n = 1;
    e.map_children(&mut |a| {
        n += size(a);
        Num(0.)
    });
    n
}
fn has_integral(e: &Expr) -> bool {
    let mut found = matches!(e, Expr::Integral { .. });
    e.map_children(&mut |a| {
        found |= has_integral(a);
        Num(0.)
    });
    found
}

pub(super) fn reciprocal(e: &Expr, t: &str) -> Option<f64> {
    match e {
        Expr::Div(a, b) if **b == var(t) => constant(a),
        Expr::Pow(a, b) if **a == var(t) && constant(b) == Some(-1.) => Some(1.),
        Expr::Neg(a) => Some(-reciprocal(a, t)?),
        Expr::Mul(a, b) => constant(a)
            .and_then(|v| Some(v * reciprocal(b, t)?))
            .or_else(|| Some(constant(b)? * reciprocal(a, t)?)),
        _ => None,
    }
}

// A definite quadrature is preferable to a primitive with a spurious pole or branch cut.
fn integral(e: &Expr, t: &str, x: f64) -> Expr {
    if zero(e) {
        return Num(0.);
    }
    let primitive = if x > 0.
        && let Some(k) = reciprocal(e, t)
    {
        Some(mul(num(k), Expr::Call("ln".into(), Box::new(var(t)))))
    } else if !has_var(e, t) {
        Some(mul(e.clone(), var(t)))
    } else if size(e) < 65 && !has_integral(e) {
        symbolic_integrate(e, t)
            .ok()
            .filter(|p| !has_integral(p) && !contains_arctan_of_tan_ode(p))
    } else {
        None
    };
    if let Some(p) = primitive
        && at(&p, t, x).is_some()
    {
        return simplify(&sub(p.clone(), substitute(&p, t, &Num(x))));
    }
    let dummy = if t == "ξ" { "η" } else { "ξ" };
    Expr::Integral {
        var: dummy.into(),
        lower: Box::new(Num(x)),
        upper: Box::new(var(t)),
        body: Box::new(substitute(e, t, &var(dummy))),
    }
}

// Expand sums of scalar functions, extracting their constant matrix coefficients.
fn split(e: &Expr, t: &str) -> Option<Vec<(f64, Expr)>> {
    if let Some(v) = constant(e) {
        return Some(vec![(v, Num(1.))]);
    }
    if let Some(v) = reciprocal(e, t) {
        return Some(vec![(v, div(Num(1.), var(t)))]);
    }
    Some(match e {
        Expr::Neg(a) => split(a, t)?.into_iter().map(|(k, f)| (-k, f)).collect(),
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let mut u = split(a, t)?;
            let s = if matches!(e, Expr::Add(..)) { 1. } else { -1. };
            u.extend(split(b, t)?.into_iter().map(|(k, f)| (s * k, f)));
            u
        }
        Expr::Mul(a, b) | Expr::Div(a, b) => {
            let u = split(a, t)?;
            let v = if matches!(e, Expr::Mul(..)) {
                split(b, t)?
            } else if let Some(d) = constant(b) {
                vec![(1. / d, Num(1.))]
            } else {
                vec![(1., div(Num(1.), *b.clone()))]
            };
            if u.len() * v.len() > 64 {
                return None;
            }
            let mut w = vec![];
            for (k, f) in u {
                for (l, g) in &v {
                    w.push((k * l, mul(f.clone(), g.clone())))
                }
            }
            w
        }
        _ => vec![(1., e.clone())],
    })
}
fn factors(a: &Rows, t: &str) -> Option<Vec<(Expr, Matrix)>> {
    let n = a.len();
    let mut parts: Vec<(Expr, Matrix)> = vec![];
    for (i, r) in a.iter().enumerate() {
        for (j, e) in r.iter().enumerate() {
            for (k, f) in split(e, t)? {
                if k == 0. {
                    continue;
                }
                let index = parts.iter().position(|p| p.0 == f).unwrap_or_else(|| {
                    parts.push((f, Matrix::zeros(n, n)));
                    parts.len() - 1
                });
                parts[index].1.data[i][j] += k;
            }
        }
    }
    Some(parts)
}

fn commutes(a: &Matrix, b: &Matrix) -> bool {
    let (Ok(ab), Ok(ba)) = (a.mul(b), b.mul(a)) else {
        return false;
    };
    ab.data
        .iter()
        .flatten()
        .zip(ba.data.iter().flatten())
        .all(|(x, y)| x == y)
}

/// Normalize the constant Jordan basis at zero, so factors multiply as exponentials.
fn matrix_exp(m: &Matrix, z: &Expr) -> Option<Rows> {
    let n = m.rows;
    if (0..n).all(|i| (0..n).all(|j| i == j || m.data[i][j] == 0.)) {
        let mut a = identity(n);
        for (i, r) in a.iter_mut().enumerate() {
            r[i] = e_pow(mul(num(m.data[i][i]), z.clone()));
        }
        return Some(a);
    }
    let sol = dsolve_linear_system(m, "s", None).ok()?;
    let basis = sol
        .solutions
        .iter()
        .map(|e| {
            sol.constants
                .iter()
                .map(|c| differentiate(e, c).ok().map(|a| simplify(&a)))
                .collect()
        })
        .collect::<Option<Rows>>()?;
    let inv = evaluate(&basis, "s", 0.)?.inverse().ok()?;
    Some(times(
        &basis
            .iter()
            .map(|r| r.iter().map(|e| simplify(&substitute(e, "s", z))).collect())
            .collect(),
        &numbers(&inv),
    ))
}

fn euler_powers(e: &Expr) -> Expr {
    if let Some(arg) = as_e_exp(e)
        && let Some((k, u)) = extract_const_mul_ln(&arg)
    {
        return power_from_exp_ln(k, u);
    }
    e.map_children(&mut euler_powers)
}

impl LinearSystem {
    // Pairwise commutation is sufficient but not necessary. In Q[t] also
    // test [A,B]=0 directly, B'=A. When B-shift*I is nilpotent the exponential
    // is a finite polynomial times exp(shift), even for moving eigenspaces.
    fn polynomial_exponential(&self, x: f64) -> Option<Basis> {
        type Polys = Vec<Vec<UniPoly>>;
        fn multiply(a: &Polys, b: &Polys) -> Option<Polys> {
            a.iter()
                .map(|row| {
                    (0..b.len())
                        .map(|j| {
                            row.iter()
                                .zip(b)
                                .try_fold(UniPoly::zero(), |s, (l, r)| s.add(&l.mul(&r[j])?))
                        })
                        .collect()
                })
                .collect()
        }
        let n = self.a.len();
        let a: Polys = self
            .a
            .iter()
            .map(|r| r.iter().map(|e| UniPoly::from_expr(e, &self.t)).collect())
            .collect::<Option<_>>()?;
        let primitive = |p: &UniPoly| {
            let mut c = vec![Rational::from_int(0)];
            for (i, v) in p.coeffs.iter().enumerate() {
                c.push((*v / Rational::from_int((i + 1) as i128))?);
            }
            Some(UniPoly::from_coeffs(c))
        };
        let mut b: Polys = a
            .iter()
            .map(|r| r.iter().map(primitive).collect())
            .collect::<Option<_>>()?;
        if multiply(&a, &b)? != multiply(&b, &a)? {
            return None;
        }
        let shift = (0..n)
            .try_fold(UniPoly::zero(), |s, i| s.add(&b[i][i]))?
            .scale(Rational::new(1, n as i128)?)?;
        for (i, r) in b.iter_mut().enumerate() {
            r[i] = r[i].sub(&shift)?;
        }
        let mut power = b.clone();
        let mut forward = identity(n);
        let mut inverse = identity(n);
        let mut factorial = 1;
        for k in 1..=n {
            if power.iter().flatten().all(UniPoly::is_zero) {
                break;
            }
            if k == n {
                return None;
            }
            factorial *= k as i128;
            for (i, r) in power.iter().enumerate() {
                for (j, p) in r.iter().enumerate() {
                    let term = p.scale(Rational::new(1, factorial)?)?.to_expr(&self.t);
                    forward[i][j] = add(forward[i][j].clone(), term.clone());
                    inverse[i][j] = add(inverse[i][j].clone(), if k % 2 == 1 { neg(term) } else { term });
                }
            }
            power = multiply(&power, &b)?;
        }
        let z = shift.to_expr(&self.t);
        for (m, w) in [(&mut forward, z.clone()), (&mut inverse, neg(z))] {
            for e in m.iter_mut().flatten() {
                *e = mul(e.clone(), e_pow(w.clone()));
            }
        }
        self.variation(forward, inverse, x, "İntegraliyle değişmeli polinom matris üsteli")
    }
    fn commuting(&self, x: f64, parts: &[(Expr, Matrix)]) -> Option<Basis> {
        let n = self.a.len();
        let mut phi = identity(n);
        let mut inverse = identity(n);
        let forced = self.b.iter().any(|b| !zero(b));
        for (i, (f, m)) in parts.iter().enumerate() {
            if parts[..i].iter().any(|(_, p)| !commutes(m, p)) {
                return None;
            }
            let z = integral(f, &self.t, x);
            phi = times(&phi, &matrix_exp(m, &z)?);
            if forced {
                inverse = times(&matrix_exp(m, &neg(z))?, &inverse);
            }
            if phi.iter().flatten().map(size).sum::<usize>() > 16000 {
                return None;
            }
        }
        let method = if self.positive {
            "Euler sistemi (logaritmik zaman)"
        } else {
            "Değişmeli matris üsteli (sabit özvektörler veya Jordan blokları)"
        };
        if self.positive {
            for e in phi.iter_mut().chain(&mut inverse).flatten() {
                *e = euler_powers(e);
            }
        }
        self.variation(phi, inverse, x, method)
    }
    fn variation(&self, phi: Rows, inverse: Rows, x: f64, method: &'static str) -> Option<Basis> {
        let particular = if self.b.iter().all(zero) {
            vec![Num(0.); self.b.len()]
        } else {
            let v = apply(&inverse, &self.b);
            let y = v.iter().map(|e| integral(e, &self.t, x)).collect::<Vec<_>>();
            apply(&phi, &y)
        };
        Some(Basis {
            phi,
            particular,
            method,
        })
    }

    fn triangular(&self, x: f64, a: &Rows, b: &[Expr]) -> Option<Basis> {
        let n = a.len();
        let mut done = vec![false; n];
        let mut rows = vec![vec![Num(0.); n + 1]; n];
        for _ in 0..n {
            let i = (0..n).find(|&i| !done[i] && (0..n).all(|j| i == j || done[j] || zero(&a[i][j])))?;
            let z = integral(&a[i][i], &self.t, x);
            let forward = e_pow(z.clone());
            let back = e_pow(neg(z));
            for col in 0..=n {
                let rhs = sum((0..n)
                    .filter(|&j| done[j])
                    .map(|j| mul(a[i][j].clone(), rows[j][col].clone())));
                let rhs = if col == n { add(rhs, b[i].clone()) } else { rhs };
                let p = integral(&simplify(&mul(back.clone(), rhs)), &self.t, x);
                rows[i][col] = simplify(&mul(forward.clone(), if col == i { add(Num(1.), p) } else { p }));
                if size(&rows[i][col]) > 4000 {
                    return None;
                }
            }
            done[i] = true;
        }
        let particular = rows.iter_mut().map(|r| r.pop().unwrap()).collect();
        Some(Basis {
            phi: rows,
            particular,
            method: "Üçgensel sistem (ardışık integrasyon çarpanları)",
        })
    }

    // A constant common invariant flag reduces a noncommuting family to triangular form.
    fn similar(&self, x: f64, parts: &[(Expr, Matrix)]) -> Option<Basis> {
        let matrices = parts.iter().map(|p| p.1.clone()).collect::<Vec<_>>();
        let p = flag(&matrices, &mut 256)?;
        let q = numbers(&p.inverse().ok()?);
        let p = numbers(&p);
        let mut a = times(&times(&q, &self.a), &p);
        for (i, row) in a.iter_mut().enumerate() {
            row[..i].fill(Num(0.));
        }
        let basis = self.triangular(x, &a, &apply(&q, &self.b))?;
        Some(Basis {
            phi: times(&p, &basis.phi),
            particular: apply(&p, &basis.particular),
            method: "Sabit benzerlik dönüşümü ile üçgenselleştirme",
        })
    }

    // For y=e_i X the rows R_{j+1} = R'_j + R_j A express y^(j+1)
    // in the original components. A cyclic row gives a scalar equation.
    fn eliminate(&self, x: f64, i: usize) -> Option<Basis> {
        let n = self.a.len();
        if !(2..=4).contains(&n) {
            return None;
        }
        let t = &self.t;
        let mut rows = vec![];
        let mut r = identity(n)[i].clone();
        let a = transpose(&self.a);
        for _ in 0..n {
            let next = apply(&a, &r)
                .into_iter()
                .zip(&r)
                .map(|(v, u)| Some(simplify(&add(v, differentiate(u, t).ok()?))))
                .collect::<Option<_>>()?;
            rows.push(r);
            r = next;
        }
        let det = determinant(&rows);
        if at(&det, t, x)?.abs() < 1e-10 {
            return None;
        }
        let inv = adjugate(&rows, det);
        let coeffs = apply(&transpose(&inv), &r);
        if coeffs.iter().map(size).sum::<usize>() > 250 {
            return None;
        }
        let y = if t == "q" { "w" } else { "q" };
        let d = |k| var(&canonical_deriv_var(y, k));
        let equation = Expr::Equation(
            Box::new(d(n)),
            Box::new(sum(coeffs.into_iter().enumerate().map(|(k, c)| mul(c, d(k))))),
        );
        let sol = dsolve(&equation, y, t, &[]).ok()?;
        if sol.constants.len() != n {
            return None;
        }
        let mut columns = vec![];
        for c in &sol.constants {
            let mut derivatives = vec![simplify(&differentiate(sol.rhs()?, c).ok()?)];
            for j in 1..n {
                derivatives.push(simplify(&differentiate(&derivatives[j - 1], t).ok()?));
            }
            columns.push(apply(&inv, &derivatives));
        }
        let phi = transpose(&columns);
        let inverse = if self.b.iter().all(zero) {
            vec![]
        } else {
            adjugate(&phi, determinant(&phi))
        };
        self.variation(phi, inverse, x, "Skaler denkleme indirgeme ve geri yerine koyma")
    }

    fn verify(&self, x: f64, basis: Basis) -> Option<OdeSystemSolution> {
        let n = self.a.len();
        let t = &self.t;
        let at_start = evaluate(&basis.phi, t, x)?;
        at_start.inverse().ok()?;
        let mut columns = transpose(&basis.phi);
        columns.push(basis.particular.clone());
        let (constants, weights) = if let Some((_, v)) = &self.initial {
            let rhs = v
                .iter()
                .zip(&basis.particular)
                .map(|(y, b)| Some(y - at(b, t, x)?))
                .collect::<Option<Vec<_>>>()?;
            let c = at_start.solve_linear_system(&rhs).ok()?;
            (vec![], snap_vector_against_system(&at_start, &rhs, &c))
        } else {
            let c = (0..n).map(const_name).collect::<Vec<_>>();
            (c.clone(), c.into_iter().map(Var).collect())
        };
        let solutions = apply(&basis.phi, &weights)
            .into_iter()
            .zip(basis.particular)
            .map(|(v, p)| simplify(&add(v, p)))
            .collect::<Vec<_>>();
        if let Some((_, v)) = &self.initial {
            for (e, y) in solutions.iter().zip(v) {
                if (at(e, t, x)? - y).abs() > 1e-7 * (1. + y.abs()) {
                    return None;
                }
            }
            columns.push(solutions.clone());
        }
        let derivs = columns
            .iter()
            .map(|r| {
                r.iter()
                    .map(|v| differentiate(v, t).ok().map(|d| simplify(&d)))
                    .collect()
            })
            .collect::<Option<Rows>>()?;
        let mut h = 1.0;
        while !self.regular(x - 0.4 * h, x + 0.74 * h) {
            h *= 0.5;
            if h < 1e-7 {
                return None;
            }
        }
        for delta in [-0.367, 0.139, 0.413, 0.729] {
            let z = x + delta * h;
            let data = evaluate(&columns, t, z)?;
            let derivative = evaluate(&derivs, t, z)?;
            let a = evaluate(&self.a, t, z)?;
            let predicted = data.mul(&a.transpose()).ok()?;
            for (j, row) in predicted.data.iter().enumerate() {
                for (i, v) in row.iter().enumerate() {
                    let expected = v + if j >= n { at(&self.b[i], t, z)? } else { 0. };
                    let got = derivative.data[j][i];
                    if !expected.is_finite() || (expected - got).abs() > 3e-7 * (1. + expected.abs() + got.abs()) {
                        return None;
                    }
                }
            }
        }
        let mut method = basis.method.to_string();
        if self.b.iter().any(|b| !zero(b)) {
            method.push_str(", parametrelerin değişimi");
        }
        Some(OdeSystemSolution {
            solutions,
            constants,
            method,
        })
    }

    pub(super) fn closed(&self, x: f64) -> Option<OdeSystemSolution> {
        let parts = factors(&self.a, &self.t);
        let check = |b| self.verify(x, b);
        parts
            .as_ref()
            .and_then(|p| self.commuting(x, p))
            .and_then(check)
            .or_else(|| self.polynomial_exponential(x).and_then(check))
            .or_else(|| self.triangular(x, &self.a, &self.b).and_then(check))
            .or_else(|| parts.as_ref().and_then(|p| self.similar(x, p)).and_then(check))
            .or_else(|| (0..self.a.len()).find_map(|i| self.eliminate(x, i).and_then(check)))
    }
}

fn adjugate(a: &Rows, det: Expr) -> Rows {
    (0..a.len())
        .map(|j| (0..a.len()).map(|i| div(cofactor(a, i, j), det.clone())).collect())
        .collect()
}

fn flag(matrices: &[Matrix], remaining: &mut usize) -> Option<Matrix> {
    let n = matrices.first()?.rows;
    if n == 1 {
        return Some(Matrix::identity(1));
    }
    let candidates = matrices
        .iter()
        .flat_map(|m| m.real_eigenvectors().into_iter().map(|(_, v)| v));
    for v in candidates {
        *remaining = remaining.checked_sub(1)?;
        let k = (0..n).max_by(|&i, &j| v[i].abs().total_cmp(&v[j].abs()))?;
        if v[k].abs() < 1e-12 {
            continue;
        }
        let mut p = Matrix::identity(n);
        for (row, y) in p.data.iter_mut().zip(&v) {
            row.swap(0, k);
            row[0] = y / v[k];
        }
        let q = p.inverse().ok()?;
        let mut lower = vec![];
        for a in matrices {
            let m = q.mul(a).ok()?.mul(&p).ok()?;
            if m.data[1..].iter().any(|r| r[0].abs() > 1e-11) {
                break;
            }
            lower.push(Matrix::new(m.data[1..].iter().map(|r| r[1..].to_vec()).collect()).ok()?);
        }
        if lower.len() == matrices.len()
            && let Some(sub) = flag(&lower, remaining)
        {
            let mut block = Matrix::identity(n);
            for (r, src) in block.data[1..].iter_mut().zip(sub.data) {
                r[1..].copy_from_slice(&src);
            }
            return p.mul(&block).ok();
        }
    }
    None
}
