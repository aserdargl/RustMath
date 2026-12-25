use super::*;
/// Each affine row is [constant, coefficients...]. PSD stores a row-major square.
pub enum Cone {
    Positive(Vec<f64>),
    Lorentz(Vec<Vec<f64>>),
    Psd(Vec<Vec<f64>>),
}
type Mat = Vec<Vec<f64>>;
fn affine(r: &[f64], x: &[f64]) -> Option<f64> {
    if r.len() != x.len() + 1 {
        return None;
    }
    let y = r[0] + dot(&r[1..], x);
    y.is_finite().then_some(y)
}
struct State {
    value: f64,
    g: Vec<f64>,
    h: Mat,
    degree: usize,
}
fn oracle(c: &[f64], q: &[f64], cones: &[Cone], x: &[f64], mu: f64) -> Option<State> {
    let n = x.len();
    let mut h = vec![vec![0.; n]; n];
    let mut g = c.to_vec();
    let mut value = dot(c, x);
    let mut degree = 0;
    for i in 0..n {
        g[i] += q[i] * x[i];
        h[i][i] = q[i];
        value += 0.5 * q[i] * x[i] * x[i]
    }
    for cone in cones {
        rm::limits::tick();
        match cone {
            Cone::Positive(r) => {
                let s = affine(r, x)?;
                if s <= 0. {
                    return None;
                }
                value -= mu * s.ln();
                degree += 1;
                for i in 0..n {
                    g[i] -= mu * r[i + 1] / s;
                    for j in 0..n {
                        h[i][j] += mu * (r[i + 1] / s) * (r[j + 1] / s)
                    }
                }
            }
            Cone::Lorentz(rows) => {
                if rows.len() < 2 {
                    return None;
                }
                let y = rows
                    .iter()
                    .map(|r| affine(r, x))
                    .collect::<Option<Vec<_>>>()?;
                let s = y[0] * y[0] - dot(&y[1..], &y[1..]);
                if y[0] <= 0. || s <= 0. {
                    return None;
                }
                value -= mu * s.ln();
                degree += 2;
                let mut ds = vec![0.; n];
                for (k, r) in rows.iter().enumerate() {
                    let sign = if k == 0 { 2. } else { -2. };
                    for i in 0..n {
                        ds[i] += sign * y[k] * r[i + 1];
                        for j in 0..n {
                            h[i][j] -= mu * sign * r[i + 1] * r[j + 1] / s
                        }
                    }
                }
                for i in 0..n {
                    g[i] -= mu * ds[i] / s;
                    for j in 0..n {
                        h[i][j] += mu * (ds[i] / s) * (ds[j] / s)
                    }
                }
            }
            Cone::Psd(rows) => {
                let m = rows.len().isqrt();
                if m == 0 || m > 16 || m * m != rows.len() {
                    return None;
                }
                let mut a = rm::Matrix::zeros(m, m);
                for i in 0..m {
                    for j in 0..m {
                        if rows[i * m + j] != rows[j * m + i] {
                            return None;
                        }
                        a.data[i][j] = affine(&rows[i * m + j], x)?
                    }
                }
                let l = a.cholesky().ok()?;
                degree += m;
                for (i, row) in l.data.iter().enumerate() {
                    value -= 2. * mu * row[i].ln()
                }
                let inv = a.inverse().ok()?;
                let mut products = vec![];
                for i in 0..n {
                    let f = rm::Matrix::new(
                        rows.chunks(m)
                            .map(|line| line.iter().map(|r| r[i + 1]).collect())
                            .collect(),
                    )
                    .ok()?;
                    let p = inv.mul(&f).ok()?;
                    g[i] -= mu * p.trace()?;
                    products.push(p)
                }
                for i in 0..n {
                    for j in 0..n {
                        let mut trace = 0.;
                        for k in 0..m {
                            for t in 0..m {
                                trace += products[i].data[k][t] * products[j].data[t][k]
                            }
                        }
                        h[i][j] += mu * trace
                    }
                }
            }
        }
    }
    (value.is_finite() && good(&g) && h.iter().all(|v| good(v))).then_some(State {
        value,
        g,
        h,
        degree,
    })
}
/// Strictly feasible start. Minimize c'x + 1/2 Σ qᵢxᵢ² over affine cones.
/// Returns point, cost and final nominal barrier gap (not a certificate).
pub fn interior(
    c: &[f64],
    q: &[f64],
    cones: &[Cone],
    start: &[f64],
) -> Option<(Vec<f64>, f64, f64)> {
    let n = c.len();
    if !(1..=32).contains(&n)
        || q.len() != n
        || start.len() != n
        || q.iter().any(|&d| d < 0.)
        || cones.is_empty()
    {
        return None;
    }
    let mut x = start.to_vec();
    let mut mu = 1.;
    for _ in 0..14 {
        let mut centered = false;
        for _ in 0..80 {
            let state = oracle(c, q, cones, &x, mu)?;
            let mat = rm::Matrix::new(state.h).ok()?;
            let d = mat
                .solve_linear_system(&state.g.iter().map(|x| -x).collect::<Vec<_>>())
                .ok()?;
            let slope = dot(&state.g, &d);
            if !slope.is_finite() || slope > 0. {
                return None;
            }
            if -slope <= 1e-14 * (1. + state.value.abs()) && norm(&state.g) <= 1e-5 * (1. + norm(c))
            {
                let gap = state.degree as f64 * mu;
                if gap <= 1e-7 {
                    let value =
                        dot(c, &x) + x.iter().zip(q).map(|(v, w)| 0.5 * w * v * v).sum::<f64>();
                    return value.is_finite().then_some((x, value, gap));
                }
                centered = true;
                break;
            }
            let mut step = 1.;
            loop {
                let trial = x
                    .iter()
                    .zip(&d)
                    .map(|(x, v)| x + step * v)
                    .collect::<Vec<_>>();
                if oracle(c, q, cones, &trial, mu)
                    .is_some_and(|o| o.value <= state.value + 0.01 * step * slope)
                {
                    x = trial;
                    break;
                }
                step *= 0.5;
                if step < 1e-15 {
                    return None;
                }
            }
        }
        if !centered {
            return None;
        }
        mu *= 0.2;
    }
    None
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[c, q, start, s] = args else {
        return Err(syntax());
    };
    let (c, q, x) = (vector(c)?, vector(q)?, vector(start)?);
    let mut cones = vec![];
    for spec in s.split('/') {
        let rows = matrix(spec)?;
        match op {
            "interior" => cones.extend(rows.into_iter().map(Cone::Positive)),
            "socp" => cones.push(Cone::Lorentz(rows)),
            "sdp" => cones.push(Cone::Psd(rows)),
            _ => return Err(syntax()),
        }
    }
    let (x, y, gap) = interior(&c, &q, &cones, &x).ok_or_else(failed)?;
    report(a, x, y, vec![gap], op)?;
    a.step("Log barrier, nominal gap μν");
    Ok(())
}
