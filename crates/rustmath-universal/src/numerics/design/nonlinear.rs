use super::*;
type Mat = Vec<Vec<f64>>;
fn mul(a: &Mat, x: &[f64]) -> Vec<f64> {
    a.iter().map(|r| dot(r, x)).collect()
}
/// Ax=b, Aᵀλ=∂J/∂x. Directional derivative with one adjoint solve.
pub fn adjoint(
    a: &[Vec<f64>],
    b: &[f64],
    grad: &[f64],
    da: &[Vec<f64>],
    db: &[f64],
    direct: f64,
) -> Option<(Vec<f64>, Vec<f64>, f64)> {
    let n = b.len();
    if n == 0 || invalid_matrix(a, n) || invalid_matrix(da, n) || grad.len() != n || db.len() != n {
        return None;
    }
    let a = rm::Matrix::new(a.to_vec()).ok()?;
    let x = a.solve_linear_system(b).ok()?;
    let t = a.transpose();
    let lambda = t.solve_linear_system(grad).ok()?;
    for (mat, u, rhs) in [(&a, &x, b), (&t, &lambda, grad)] {
        let residual = mul(&mat.data, u)
            .iter()
            .zip(rhs)
            .map(|(s, v)| s - v)
            .collect::<Vec<_>>();
        if !good(&residual) || norm(&residual) > 1e-8 * (1. + norm(rhs)) {
            return None;
        }
    }
    let v = direct
        + lambda
            .iter()
            .enumerate()
            .map(|(i, w)| w * (db[i] - dot(&da[i], &x)))
            .sum::<f64>();
    v.is_finite().then_some((x, lambda, v))
}
fn invalid_matrix(a: &[Vec<f64>], n: usize) -> bool {
    a.len() != n || a.iter().any(|r| r.len() != n || !good(r))
}
struct Point {
    cost: f64,
    grad: Vec<f64>,
    r: Vec<f64>,
    jac: Mat,
}
impl Point {
    fn eval(fs: &[Tape], x: &[f64]) -> Option<Self> {
        let mut all = fs
            .iter()
            .map(|f| f.gradient(x, true).ok())
            .collect::<Option<Mat>>()?;
        let mut g = all.remove(0);
        let cost = g.remove(0);
        let r = all.iter_mut().map(|v| v.remove(0)).collect();
        Some(Self {
            cost,
            grad: g,
            r,
            jac: all,
        })
    }
    fn violation(&self, eq: usize) -> f64 {
        self.r
            .iter()
            .enumerate()
            .map(|(i, x)| if i < eq { x.abs() } else { x.max(0.) })
            .sum()
    }
    fn lag(&self, lambda: &[f64]) -> Vec<f64> {
        let mut g = self.grad.clone();
        for (row, y) in self.jac.iter().zip(lambda) {
            for (u, w) in g.iter_mut().zip(row) {
                *u += w * y
            }
        }
        g
    }
    // Solve a small convex QP by enumerating active inequality subsets.
    fn qp(&self, h: &Mat, eq: usize) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = h.len();
        let m = self.r.len();
        for mask in 0..1usize << (m - eq) {
            rm::limits::tick();
            let active = (0..m)
                .filter(|&i| i < eq || mask & (1 << (i - eq)) != 0)
                .collect::<Vec<_>>();
            if active.len() > n {
                continue;
            }
            let size = n + active.len();
            let mut a = vec![vec![0.; size]; size];
            let mut rhs = vec![0.; size];
            for i in 0..n {
                a[i][..n].copy_from_slice(&h[i]);
                rhs[i] = -self.grad[i]
            }
            for (k, &i) in active.iter().enumerate() {
                rhs[n + k] = -self.r[i];
                for j in 0..n {
                    a[j][n + k] = self.jac[i][j];
                    a[n + k][j] = self.jac[i][j]
                }
            }
            let Ok(y) = rm::Matrix::new(a).ok()?.solve_linear_system(&rhs) else {
                continue;
            };
            if !good(&y) {
                continue;
            }
            let mut lambda = vec![0.; m];
            for (k, &i) in active.iter().enumerate() {
                lambda[i] = y[n + k]
            }
            let p = &y[..n];
            if (eq..m).all(|i| lambda[i] >= -1e-9 && self.r[i] + dot(&self.jac[i], p) <= 1e-8) {
                return Some((p.to_vec(), lambda));
            }
        }
        None
    }
}
/// Local damped BFGS SQP. Equalities first, then residuals constrained ≤0.
pub fn sqp(
    objective: &str,
    vars: &[String],
    start: &[f64],
    equalities: &[&str],
    inequalities: &[&str],
) -> Option<(Vec<f64>, f64, usize)> {
    let n = vars.len();
    let eq = equalities.len();
    if !(1..=16).contains(&n)
        || vars.iter().collect::<BTreeSet<_>>().len() != n
        || start.len() != n
        || eq > n
        || inequalities.len() > 8
        || !good(start)
    {
        return None;
    }
    let fs = std::iter::once(objective)
        .chain(equalities.iter().copied())
        .chain(inequalities.iter().copied())
        .map(|s| Tape::new(s, vars).ok())
        .collect::<Option<Vec<_>>>()?;
    let mut x = start.to_vec();
    let mut point = Point::eval(&fs, &x)?;
    let mut h = rm::Matrix::identity(n).data;
    let mut penalty = 1f64;
    for k in 0..150 {
        let (p, y) = point.qp(&h, eq)?;
        let lag = point.lag(&y);
        let violation = point.violation(eq);
        if norm(&lag) < 1e-7
            && violation < 1e-8
            && point
                .r
                .iter()
                .zip(&y)
                .skip(eq)
                .all(|(c, l)| (c * l).abs() < 1e-7)
        {
            return Some((x, point.cost, k));
        }
        penalty = penalty.max(1. + norm(&y));
        let merit = point.cost + penalty * violation;
        let slope = dot(&p, &point.grad) - penalty * violation;
        let mut step = 1.;
        let next = loop {
            let trial = x
                .iter()
                .zip(&p)
                .map(|(u, v)| u + step * v)
                .collect::<Vec<_>>();
            if let Some(q) = Point::eval(&fs, &trial)
                && q.cost + penalty * q.violation(eq) <= merit + 1e-4 * step * slope
            {
                x = trial;
                break q;
            }
            step *= 0.5;
            if step < 1e-12 {
                return None;
            }
        };
        let s = p.iter().map(|v| step * v).collect::<Vec<_>>();
        let mut diff = next.lag(&y);
        for (v, u) in diff.iter_mut().zip(lag) {
            *v -= u
        }
        let bs = mul(&h, &s);
        let b = dot(&s, &bs);
        let d = dot(&s, &diff);
        if b > 1e-18 {
            if d < 0.2 * b {
                let theta = 0.8 * b / (b - d);
                for (i, v) in diff.iter_mut().enumerate() {
                    *v = theta * *v + (1. - theta) * bs[i]
                }
            }
            let r = dot(&s, &diff);
            for i in 0..n {
                for j in 0..n {
                    h[i][j] += diff[i] * diff[j] / r - bs[i] * bs[j] / b
                }
            }
        }
        point = next;
    }
    None
}
// Equal length sections. Axial SIMP or rectangular bending stiffness.
// Minimize sum w_i/d_i^p with a material budget and box bounds.
fn material(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[loads, fraction, min, power] = args else {
        return Err(syntax());
    };
    let loads = vector(loads)?;
    let (f, l, p) = (num(fraction)?, num(min)?, num(power)?);
    if !(0. < l && l < f && f < 1. && (1.0..=6.).contains(&p)) || op == "shape" && p != 3. {
        return Err(domain());
    }
    let w = loads.iter().map(|x| x * x).collect::<Vec<_>>();
    let max = w.iter().copied().fold(0., f64::max);
    if !max.is_finite() || max == 0. {
        return Err(domain());
    }
    let target = f * w.len() as f64;
    let mut low = 0f64;
    // Bisect the common density scale. Above this bound even the
    // smallest nonzero load is saturated.
    let weights = w
        .iter()
        .map(|v| (v / max).powf(1. / (p + 1.)))
        .collect::<Vec<_>>();
    let mut high = weights
        .iter()
        .filter(|v| **v > 0.)
        .map(|v| 1. / v)
        .fold(1., f64::max);
    if !high.is_finite() {
        return Err(domain());
    }
    let mut x = vec![l; w.len()];
    for _ in 0..600 {
        if high - low <= 1e-14 * high {
            break;
        }
        let scale = low.midpoint(high);
        for (d, c) in x.iter_mut().zip(&weights) {
            *d = (c * scale).clamp(l, 1.)
        }
        if x.iter().sum::<f64>() > target {
            high = scale
        } else {
            low = scale
        }
    }
    let used = x.iter().sum::<f64>();
    if used > target + 1e-8 {
        return Err(failed());
    }
    let energy = w.iter().zip(&x).map(|(w, d)| w / d.powf(p)).sum();
    let sensitivity = w
        .iter()
        .zip(&x)
        .map(|(w, d)| -p * w / d.powf(p + 1.))
        .collect::<Vec<_>>();
    if !good(&sensitivity) {
        return Err(failed());
    }
    report(a, x, energy, vec![used, target], op)?;
    a.components
        .push(sensitivity.iter().map(ToString::to_string).collect());
    Ok(())
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    match (op, args) {
        ("adjoint", [m, b, g, dm, db, c]) => {
            let (x, l, v) = adjoint(
                &matrix(m)?,
                &vector(b)?,
                &vector(g)?,
                &matrix(dm)?,
                &vector(db)?,
                num(c)?,
            )
            .ok_or_else(failed)?;
            rows(a, vec![x, l, vec![v]], op)?;
            a.value = Some(v);
            a.result = v.to_string();
            Ok(())
        }
        ("sqp", [f, start, eq, ineq]) => {
            let (vars, b) = bounds(start)?;
            if b.iter().any(|v| v.lo != v.hi) {
                return Err(syntax());
            }
            let x = b.iter().map(|v| v.lo).collect::<Vec<_>>();
            fn split(s: &str) -> Vec<&str> {
                if s == "none" {
                    vec![]
                } else {
                    s.split(';').collect()
                }
            }
            let (x, y, k) = sqp(f, &vars, &x, &split(eq), &split(ineq)).ok_or_else(failed)?;
            a.variables = vars;
            report(a, x, y, vec![k as f64], op)?;
            a.step("Local SQP stationary point");
            Ok(())
        }
        ("topology" | "shape", _) => material(op, args, a),
        _ => Err(syntax()),
    }
}
