use super::*;
// Tridiagonal storage [lower, diagonal, upper]. Verify the original
// equations after elimination, including the two boundary rows.
fn solve_tri(m: &[[f64; 3]], b: &[f64]) -> Run<Vec<f64>> {
    let n = b.len();
    let mut d = m.iter().map(|r| r[1]).collect::<Vec<_>>();
    let mut u = b.to_vec();
    for i in 1..n {
        let s = m[i][0] / d[i - 1];
        d[i] -= s * m[i - 1][2];
        u[i] -= s * u[i - 1];
    }
    for i in (0..n).rev() {
        if i + 1 < n {
            u[i] -= m[i][2] * u[i + 1]
        }
        u[i] /= d[i];
        if !u[i].is_finite() {
            return Err(failed());
        }
    }
    for (i, r) in m.iter().enumerate() {
        let terms = [
            r[0] * u[i.saturating_sub(1)],
            r[1] * u[i],
            r[2] * u[(i + 1).min(n - 1)],
        ];
        let error = (terms.iter().sum::<f64>() - b[i]).abs();
        if !error.is_finite() || error > 1e-9 * (1. + terms.iter().map(|v| v.abs()).sum::<f64>()) {
            return Err(failed());
        }
    }
    Ok(u)
}
fn profile(out: &mut Answer, x: Vec<f64>, u: Vec<f64>, method: &str) -> Run {
    let rows = x.into_iter().zip(u).map(|(x, u)| vec![x, u]).collect();
    table(out, &["x", "u"], rows, method)?;
    out.result = format!("{} noktalı profil, {}", out.components.len(), method);
    Ok(())
}
// alpha*u + beta*du/dn = g(t); outward derivative at either end.
fn boundary(s: &str) -> Run<(f64, f64, Expr)> {
    let parts = s.split(':').collect::<Vec<_>>();
    match *parts.as_slice() {
        [g] => Ok((1., 0., expr(g, &["t"])?)),
        [a, b, g] => {
            let a = num(a)?;
            let b = num(b)?;
            if a == 0. && b == 0. {
                return Err(domain());
            }
            Ok((a, b, expr(g, &["t"])?))
        }
        _ => Err(syntax()),
    }
}
// u_t = (k u_x)_x + b u_x + c u + f. Backward Euler, face fluxes
// and upwind advection. Spatial domain [0,L].
pub(super) fn parabolic(args: &[&str], out: &mut Answer) -> Run {
    let &[k, b, c, f, initial, left, right, length, end, n, m] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(length, n, 512)?;
    let (m, dt) = grid(end, m, 4096)?;
    if n < 2 || n * m > 150000 {
        return Err(limit());
    }
    let xs = (0..=n).map(|i| i as f64 * h).collect::<Vec<_>>();
    let xt = |s| expr(s, &["x", "t"]);
    let (k, b, c, f) = (xt(k)?, xt(b)?, xt(c)?, xt(f)?);
    let initial = expr(initial, &["x"])?;
    let mut u = xs
        .iter()
        .map(|&x| val(&initial, &[("x", x)]))
        .collect::<Run<Vec<_>>>()?;
    let ends = [(0, boundary(left)?), (n, boundary(right)?)];
    let mut matrix = vec![[0.; 3]; n + 1];
    for j in 0..=m {
        let t = j as f64 * dt;
        let at = |e: &Expr, x: f64| val(e, &[("x", x), ("t", t)]);
        let mut rhs = u.clone();
        for (i, (a, d, g)) in &ends {
            let y = val(g, &[("t", t)])?;
            if j == 0 && *d == 0. && (a * u[*i] - y).abs() > 1e-9 * (1. + y.abs()) {
                return Err(domain());
            }
            matrix[*i] = if *i == 0 {
                [0., a + d / h, -d / h]
            } else {
                [-d / h, a + d / h, 0.]
            };
            rhs[*i] = y;
        }
        if j == 0 {
            continue;
        }
        for i in 1..n {
            let x = xs[i];
            let kl = at(&k, x - h / 2.)?;
            let kr = at(&k, x + h / 2.)?;
            if kl <= 0. || kr <= 0. {
                return Err(domain());
            }
            let drift = at(&b, x)?;
            let l = dt * (kl / h + (-drift).max(0.)) / h;
            let r = dt * (kr / h + drift.max(0.)) / h;
            matrix[i] = [-l, 1. + l + r - dt * at(&c, x)?, -r];
            rhs[i] += dt * at(&f, x)?;
        }
        u = solve_tri(&matrix, &rhs)?;
    }
    out.step(format!("t={end}, {m} zaman adımı, {n} uzay hücresi"));
    profile(
        out,
        xs,
        u,
        "Örtük Euler, korunumlu difüzyon ve yönlü taşınım",
    )
}

// Both BVP methods solve -u'' + q(x)u = f(x) on [0,1], q>=0.
struct Problem {
    q: Expr,
    f: Expr,
    left: f64,
    right: f64,
}
impl Problem {
    fn at(&self, x: f64) -> Run<(f64, f64)> {
        let vars = [("x", x)];
        let q = val(&self.q, &vars)?;
        if q < 0. {
            return Err(domain());
        }
        Ok((q, val(&self.f, &vars)?))
    }
    fn spectral(&self, n: usize, out: &mut Answer) -> Run {
        let xs = (0..=n)
            .map(|i| 0.5 * (1. - (std::f64::consts::PI * i as f64 / n as f64).cos()))
            .collect::<Vec<_>>();
        let weight = |i: usize| {
            let s = if i.is_multiple_of(2) { 1. } else { -1. };
            if i == 0 || i == n { s / 2. } else { s }
        };
        let mut d = vec![vec![0.; n + 1]; n + 1];
        for (i, row) in d.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                if j != i {
                    *v = weight(j) / weight(i) / (xs[i] - xs[j]);
                }
            }
            row[i] = -row.iter().sum::<f64>();
        }
        let mut a = vec![vec![0.; n + 1]; n + 1];
        let mut b = vec![0.; n + 1];
        a[0][0] = 1.;
        a[n][n] = 1.;
        b[0] = self.left;
        b[n] = self.right;
        for i in 1..n {
            let (q, f) = self.at(xs[i])?;
            for j in 0..=n {
                a[i][j] = -(0..=n).map(|k| d[i][k] * d[k][j]).sum::<f64>()
            }
            a[i][i] += q;
            b[i] = f;
        }
        let u = rm::Matrix::new(a)
            .and_then(|a| a.solve_linear_system(&b))
            .map_err(|_| failed())?;
        profile(out, xs, u, "Chebyshev–Lobatto spektral kollokasyon")
    }
    // Linear elements, two-point Gauss integration, cell residuals and
    // jumps in the discrete derivative. Mark a bulk fraction of the error.
    fn adaptive(&self, rounds: usize, out: &mut Answer) -> Run {
        let mut xs = (0..=8).map(|i| i as f64 / 8.).collect::<Vec<_>>();
        let nodes = [0.5 - 0.5 / 3f64.sqrt(), 0.5 + 0.5 / 3f64.sqrt()];
        for round in 0..=rounds {
            let n = xs.len() - 1;
            let mut a = vec![[0.; 3]; n + 1];
            let mut b = vec![0.; n + 1];
            for (i, w) in xs.windows(2).enumerate() {
                let h = w[1] - w[0];
                for s in nodes {
                    let (q, f) = self.at(w[0] + h * s)?;
                    let basis = [1. - s, s];
                    for j in 0..2 {
                        b[i + j] += h * 0.5 * f * basis[j];
                        for k in 0..2 {
                            let stiff = if j == k { 1. } else { -1. };
                            a[i + j][1 + k - j] += 0.5 * (stiff / h + h * q * basis[j] * basis[k]);
                        }
                    }
                }
            }
            a[0] = [0., 1., 0.];
            a[n] = a[0];
            b[0] = self.left;
            b[n] = self.right;
            let u = solve_tri(&a, &b)?;
            let slope = |i: usize| (u[i + 1] - u[i]) / (xs[i + 1] - xs[i]);
            let mut eta = vec![0.; n];
            for (i, w) in xs.windows(2).enumerate() {
                let h = w[1] - w[0];
                for s in nodes {
                    let (q, f) = self.at(w[0] + h * s)?;
                    eta[i] += 0.5 * h.powi(3) * (f - q * ((1. - s) * u[i] + s * u[i + 1])).powi(2);
                }
                if i > 0 {
                    eta[i] += 0.5 * h * (slope(i) - slope(i - 1)).powi(2)
                }
                if i + 1 < n {
                    eta[i] += 0.5 * h * (slope(i) - slope(i + 1)).powi(2)
                }
            }
            let total = finite(eta.iter().sum())?;
            out.step(format!("{n} eleman, artık göstergesi {}", total.sqrt()));
            if round == rounds || total <= 1e-26 {
                return profile(out, xs, u, "Adaptif doğrusal sonlu elemanlar");
            }
            let mut order = (0..n).collect::<Vec<_>>();
            order.sort_by(|&i, &j| eta[j].total_cmp(&eta[i]));
            let mut bulk = 0.;
            for i in order {
                xs.push((xs[i] + xs[i + 1]) * 0.5);
                bulk += eta[i];
                if bulk >= 0.5 * total {
                    break;
                }
            }
            xs.sort_by(f64::total_cmp);
        }
        Err(failed())
    }
}
pub(super) fn bvp(args: &[&str], out: &mut Answer) -> Run {
    let &[q, f, l, r, n] = args else {
        return Err(syntax());
    };
    let p = Problem {
        q: expr(q, &["x"])?,
        f: expr(f, &["x"])?,
        left: num(l)?,
        right: num(r)?,
    };
    if out.task == SpectralBvp {
        let n = count(n, 96)?;
        if n < 2 {
            return Err(syntax());
        }
        p.spectral(n, out)
    } else {
        p.adaptive(count(n, 10)?, out)
    }
}

// Peaceman-Rachford splitting for u_t = a u_xx + b u_yy + f.
// Each sweep solves independent tridiagonal systems. The intermediate
// boundary is derived from both sweeps, not simply g(t+dt/2).
pub(super) fn rectangle(args: &[&str], out: &mut Answer) -> Run {
    let &[a, b, f, initial, g, lx, ly, end, nx, ny, m] = args else {
        return Err(syntax());
    };
    let (nx, hx) = grid(lx, nx, 80)?;
    let (ny, hy) = grid(ly, ny, 80)?;
    let (m, dt) = grid(end, m, 2048)?;
    if nx < 2 || ny < 2 || nx * ny * m > 250000 {
        return Err(limit());
    }
    let rx = finite(num(a)? * dt / (2. * hx * hx))?;
    let ry = finite(num(b)? * dt / (2. * hy * hy))?;
    if rx <= 0. || ry <= 0. {
        return Err(domain());
    }
    let f = expr(f, &["x", "y", "t"])?;
    let g = expr(g, &["x", "y", "t"])?;
    let init = expr(initial, &["x", "y"])?;
    let at = |e: &Expr, i: usize, j: usize, t: f64| {
        val(e, &[("x", i as f64 * hx), ("y", j as f64 * hy), ("t", t)])
    };
    let idx = |i: usize, j: usize| j * (nx + 1) + i;
    let size = (nx + 1) * (ny + 1);
    let mut u = vec![0.; size];
    let mut edge = vec![];
    for j in 0..=ny {
        for i in 0..=nx {
            let z = at(&init, i, j, 0.)?;
            u[idx(i, j)] = z;
            if i == 0 || i == nx || j == 0 || j == ny {
                if (z - at(&g, i, j, 0.)?).abs() > 1e-9 * (1. + z.abs()) {
                    return Err(domain());
                }
                edge.push((i, j));
            }
        }
    }
    let matrix = |n: usize, r: f64| {
        let mut a = vec![[-r, 1. + 2. * r, -r]; n + 1];
        a[0] = [0., 1., 0.];
        a[n] = a[0];
        a
    };
    let ax = matrix(nx, rx);
    let ay = matrix(ny, ry);
    let mut source = vec![0.; size];
    let mut half = vec![0.; size];
    for step in 1..=m {
        let t = step as f64 * dt;
        let mut next = vec![0.; size];
        for &(i, j) in &edge {
            next[idx(i, j)] = at(&g, i, j, t)?
        }
        let dy =
            |v: &[f64], i: usize, j: usize| v[idx(i, j + 1)] - 2. * v[idx(i, j)] + v[idx(i, j - 1)];
        for j in 1..ny {
            let mut rhs = vec![0.; nx + 1];
            for i in [0, nx] {
                let k = idx(i, j);
                rhs[i] = 0.5 * (u[k] + next[k] + ry * (dy(&u, i, j) - dy(&next, i, j)));
            }
            for (i, r) in rhs.iter_mut().enumerate().take(nx).skip(1) {
                let k = idx(i, j);
                source[k] = 0.5 * dt * at(&f, i, j, t - 0.5 * dt)?;
                *r = u[k] + ry * dy(&u, i, j) + source[k];
            }
            half[idx(0, j)..=idx(nx, j)].copy_from_slice(&solve_tri(&ax, &rhs)?);
        }
        for i in 1..nx {
            let mut rhs = vec![0.; ny + 1];
            rhs[0] = next[idx(i, 0)];
            rhs[ny] = next[idx(i, ny)];
            for (j, r) in rhs.iter_mut().enumerate().take(ny).skip(1) {
                let k = idx(i, j);
                *r = half[k] + rx * (half[k + 1] - 2. * half[k] + half[k - 1]) + source[k];
            }
            for (j, z) in solve_tri(&ay, &rhs)?.into_iter().enumerate() {
                next[idx(i, j)] = z
            }
        }
        u = next;
    }
    let rows = u
        .into_iter()
        .enumerate()
        .map(|(k, v)| vec![(k % (nx + 1)) as f64 * hx, (k / (nx + 1)) as f64 * hy, v])
        .collect();
    table(
        out,
        &["x", "y", "u"],
        rows,
        "Peaceman–Rachford ADI, zamana bağlı Dirichlet sınırı",
    )?;
    out.result = format!("t={end}, {} × {} noktalı profil", nx + 1, ny + 1);
    Ok(())
}
