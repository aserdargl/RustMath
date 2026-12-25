//! Index reduction and constraint-preserving BDF steps for Hessenberg DAEs.
//! The algebraic variables enter each differentiated row after zero, one
//! or more derivatives (up to six in high-index mode). A row that still lacks them is not treated as regular.
use super::*;
use rm::calculus::{jacobian, partial_derivative};
type Point = HashMap<String, f64>;
type Rows = Vec<Vec<f64>>;

fn invalid(msg: &str) -> Fault {
    fail(Reason::Domain, msg)
}
fn depends(e: &Expr, z: &[&str]) -> bool {
    names(e).iter().any(|v| z.contains(&v.as_str()))
}

// A kinematic row p-v=0 in an implicit problem expresses a position
// derivative p directly in terms of states. Keep the row in the original
// solve; substitute only when forming the hidden derivative constraints.
fn velocity(expr: &Expr, g: &[Expr], z: &[&str]) -> Expr {
    if let Expr::Var(v) = expr {
        for row in g {
            if let Expr::Sub(l, r) = row {
                for (lhs, rhs) in [(l, r), (r, l)] {
                    if matches!(lhs.as_ref(),Expr::Var(s) if s==v) && !depends(rhs, z) {
                        return rhs.as_ref().clone();
                    }
                }
            }
            // Also accept constant-coefficient polynomial forms such as
            // 2p-2v=0. Never divide by a state-dependent coefficient.
            if let Some(mut poly) = rm::poly::MultiPoly::from_expr(row)
                && let Some(coeff) = poly.terms.remove(&BTreeMap::from([(v.clone(), 1)]))
                && !coeff.is_zero()
                && poly
                    .terms
                    .keys()
                    .all(|m| m.keys().all(|name| !z.contains(&name.as_str())))
            {
                return Expr::Div(
                    Box::new(Expr::Neg(Box::new(poly.to_expr()))),
                    Box::new(rm::poly::rational_to_expr(coeff)),
                );
            }
        }
    }
    expr.clone()
}

fn total(h: &Expr, y: &[&str], flow: &[Expr]) -> Run<Expr> {
    let mut out = partial_derivative(h, "t").map_err(missing)?;
    let used = names(h);
    for (v, f) in y.iter().zip(flow) {
        if !used.contains(*v) {
            continue;
        }
        let coeff = partial_derivative(h, v).map_err(missing)?;
        let term = Expr::Mul(Box::new(coeff), Box::new(f.clone()));
        out = Expr::Add(Box::new(out), Box::new(term));
    }
    let d = rm::cas::simplify(&out);
    plan::check_power_budget(&d)?;
    if tex(&d).len() > 8192 {
        return Err(fail(Reason::ResourceLimit, "Kısıt türevi çok büyük"));
    }
    Ok(d)
}

struct Constraints {
    index: usize,
    lower: Vec<Expr>,
    highest: Vec<Expr>,
    gradients: Vec<Vec<Expr>>,
    algebraic: Vec<Vec<Expr>>,
}
impl Constraints {
    fn reduce(
        f: &[Expr],
        g: &[Expr],
        y: &[&str],
        z: &[&str],
        implicit: bool,
        max_depth: usize,
        a: &mut Answer,
    ) -> Run<Self> {
        let flow = f
            .iter()
            .map(|e| {
                if implicit {
                    velocity(e, g, z)
                } else {
                    e.clone()
                }
            })
            .collect::<Vec<_>>();
        let (mut lower, mut highest) = (vec![], vec![]);
        let mut index = 1;
        for (i, row) in g.iter().enumerate() {
            let mut h = row.clone();
            let mut depth = 0;
            while !depends(&h, z) {
                if depth == max_depth {
                    return Err(invalid(
                        "Türev sınırında cebirsel değişken yok. İndis çok yüksek veya sistem eksik",
                    ));
                }
                let d = total(&h, y, &flow)?;
                lower.push(h);
                h = d;
                depth += 1;
                a.step(format!(
                    "Kısıt {}, toplam türev {depth}: {} = 0",
                    i + 1,
                    tex(&h)
                ));
            }
            index = index.max(depth + 1);
            highest.push(h);
        }
        if lower.len() > y.len() {
            return Err(invalid("Bağımsız durum değişkenlerinden fazla kısıt var"));
        }
        let gradients = jacobian(&lower, y).map_err(missing)?;
        let algebraic = jacobian(&highest, z).map_err(missing)?;
        Ok(Self {
            index,
            lower,
            highest,
            gradients,
            algebraic,
        })
    }

    // Row scaling is frozen for the duration of a nonlinear solve.
    // Full row rank is required even when a residual happens to be zero.
    fn basis(&self, p: &Point) -> Option<(Rows, Vec<f64>)> {
        let mut j = matrix(&self.gradients, p);
        let mut scales = vec![];
        for row in &mut j {
            let scale = row.iter().copied().fold(0_f64, f64::hypot);
            if !scale.is_normal() {
                return None;
            }
            for v in row {
                *v /= scale
            }
            scales.push(scale);
        }
        let gram = j
            .iter()
            .map(|u| {
                j.iter()
                    .map(|v| u.iter().zip(v).map(|(x, y)| x * y).sum())
                    .collect()
            })
            .collect();
        rm::linalg::Matrix::new(gram).ok()?.inverse().ok()?;
        Some((j, scales))
    }

    fn check(&self, p: &Point) -> Option<f64> {
        let (_, scales) = self.basis(p)?;
        let mut max = 0_f64;
        for (r, s) in values(&self.lower, p).into_iter().zip(scales) {
            let err = r.abs() / s;
            if !err.is_finite() || err > 1e-9 {
                return None;
            }
            max = max.max(err);
        }
        let mut j = matrix(&self.algebraic, p);
        let mut rhs = values(&self.highest, p);
        for (row, r) in j.iter_mut().zip(&mut rhs) {
            let scale = row.iter().copied().fold(0_f64, f64::hypot);
            if !scale.is_normal() {
                return None;
            }
            for v in row {
                *v /= scale
            }
            *r /= scale;
            if !r.is_finite() || r.abs() > 1e-9 {
                return None;
            }
            max = max.max(r.abs());
        }
        let correction = rm::linalg::Matrix::new(j)
            .ok()?
            .solve_linear_system(&rhs)
            .ok()?;
        correction
            .iter()
            .all(|c| c.is_finite() && c.abs() <= 1e-8)
            .then_some(max)
    }
}
fn values(exprs: &[Expr], point: &Point) -> Vec<f64> {
    exprs
        .iter()
        .map(|e| rm::eval(e, point).unwrap_or(f64::NAN))
        .collect()
}
fn matrix(rows: &[Vec<Expr>], p: &Point) -> Rows {
    rows.iter().map(|r| values(r, p)).collect()
}

pub(super) struct Problem<'a> {
    pub labels: &'a [&'a str],
    pub f: &'a [Expr],
    pub g: &'a [Expr],
    pub bounds: [f64; 2],
    pub n: usize,
    pub implicit: bool,
    pub project: bool,
    pub depth: usize,
}
impl Problem<'_> {
    fn env(&self, t: f64, x: &[f64]) -> Point {
        self.labels
            .iter()
            .map(|s| s.to_string())
            .zip(std::iter::once(t).chain(x.iter().copied()))
            .collect()
    }
    pub(super) fn solve(&self, mut start: Vec<f64>, a: &mut Answer) -> Run {
        let [lo, hi] = self.bounds;
        step(lo, hi, self.n)?;
        let ny = self.f.len();
        let size = start.len();
        let (y, z) = self.labels[1..].split_at(ny);
        let c = Constraints::reduce(self.f, self.g, y, z, self.implicit, self.depth, a)?;
        let at_start = |state: &[f64]| self.env(lo, state);
        let orig = start.clone();
        let init_error = || {
            invalid(
                "Başlangıç durumu özgün veya gizli kısıtları sağlamıyor. Tutarlı değer girin ya da project kullanın",
            )
        };
        if self.project {
            let state = rm::solvers::solve_trust_region(
                |x| values(&c.lower, &at_start(x)),
                |x| Some(matrix(&c.gradients, &at_start(x))),
                &start[..ny],
                1e-13,
                0.,
                48,
            )
            .map_err(|_| init_error())?;
            if !state.converged {
                return Err(init_error());
            }
            start[..ny].copy_from_slice(&state.x);
            a.step(format!(
                "Başlangıç izdüşümü: {:?} → {:?}",
                &orig[..ny],
                &start[..ny]
            ));
        }
        let p = at_start(&start);
        let (_, scales) = c
            .basis(&p)
            .ok_or_else(|| invalid("Başlangıç kısıt gradyanları bağımsız değil"))?;
        if values(&c.lower, &p)
            .iter()
            .zip(scales)
            .any(|(v, s)| !v.is_finite() || v.abs() / s > 1e-10)
        {
            return Err(init_error());
        }
        let project = |z: &[f64]| at_start(&[&start[..ny], z].concat());
        let consistent = rm::solvers::solve_trust_region(
            |z| values(&c.highest, &project(z)),
            |z| Some(matrix(&c.algebraic, &project(z))),
            &start[ny..],
            1e-13,
            0.,
            64,
        )
        .map_err(|_| unstable())?;
        start[ny..].copy_from_slice(&consistent.x);
        let p = at_start(&start);
        if !consistent.converged
            || c.check(&p).is_none()
            || values(self.f, &p).iter().any(|v| !v.is_finite())
        {
            return Err(invalid(
                "İndirgenmiş cebirsel Jacobian tekil veya başlangıç kısıtları çözülemedi",
            ));
        }
        a.step(format!(
            "DAE indis-{}, tutarlı başlangıç {start:?}",
            c.index
        ));
        a.step(
            "Geri Euler başlangıcı ve BDF2. Her adımda tüm kısıtları normal doğrultularda düzelt.",
        );
        let mut equations = self.f.to_vec();
        equations.extend(c.highest.iter().cloned());
        equations.extend(c.lower.iter().cloned());
        let jac = jacobian(&equations, &self.labels[1..]).ok();
        let max_drift = std::cell::Cell::new(0_f64);
        compare(a, self.labels, self.n, |n| {
            let dt = step(lo, hi, n)?;
            let mut current = start.clone();
            let mut prev = start.clone();
            let mut rows = vec![[vec![lo], start.clone()].concat()];
            for i in 1..=n {
                let t = if i == n { hi } else { lo + dt * i as f64 };
                let alpha = if i == 1 { 1. } else { 1.5 };
                let (normal, scales) = c
                    .basis(&self.env(rows[i - 1][0], &current))
                    .ok_or_else(unstable)?;
                let mut seed = current.clone();
                seed.resize(size + c.lower.len(), 0.);
                // The auxiliary multipliers affect only the discrete state
                // update. Physical algebraic variables solve the highest rows.
                let residual = |x: &[f64]| {
                    let mut r = values(&equations, &self.env(t, x));
                    for k in 0..ny {
                        r[k] = alpha * (x[k] - current[k])
                            - (alpha - 1.) * (current[k] - prev[k])
                            - dt * r[k];
                        for (j, row) in normal.iter().enumerate() {
                            r[k] += row[k] * x[size + j];
                        }
                    }
                    for (j, s) in scales.iter().enumerate() {
                        r[size + j] /= s;
                    }
                    r
                };
                let derivative = |x: &[f64]| {
                    let mut j = matrix(jac.as_ref()?, &self.env(t, x));
                    for (k, row) in j.iter_mut().enumerate() {
                        row.resize(seed.len(), 0.);
                        if k < ny {
                            for value in &mut row[..size] {
                                *value *= -dt;
                            }
                            row[k] += alpha;
                            for (l, b) in normal.iter().enumerate() {
                                row[size + l] = b[k];
                            }
                        } else if k >= size {
                            for value in row {
                                *value /= scales[k - size];
                            }
                        }
                    }
                    j.iter().flatten().all(|x| x.is_finite()).then_some(j)
                };
                let bad_step = || {
                    fail(
                        Reason::NoConvergence,
                        format!("t={t}: kısıt kontrolü, Jacobian veya adım yakınsaması başarısız"),
                    )
                };
                let sol =
                    rm::solvers::solve_trust_region(residual, derivative, &seed, 1e-12, 0., 48)
                        .map_err(|_| bad_step())?;
                if !sol.converged
                    || residual(&sol.x)[..ny]
                        .iter()
                        .any(|r| !r.is_finite() || r.abs() > 1e-9)
                {
                    return Err(bad_step());
                }
                let err = c.check(&self.env(t, &sol.x)).ok_or_else(bad_step)?;
                max_drift.set(err.max(max_drift.get()));
                prev = current;
                current = sol.x[..size].to_vec();
                rows.push([vec![t], current.clone()].concat());
            }
            Ok(rows)
        })?;
        a.step(format!(
            "İki ağda en büyük ölçeklenmiş kısıt kalanı {:.3e}",
            max_drift.get()
        ));
        Ok(())
    }
}
