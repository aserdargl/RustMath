use super::*;

fn rhs(fs: &[Expr], t: f64, x: &[f64]) -> Run<Vec<f64>> {
    let env = [("t", t), ("x", x[0]), ("y", *x.get(1).unwrap_or(&0.))];
    fs.iter().map(|e| val(e, &env)).collect()
}
fn newton(x: &[f64], f: impl Fn(&[f64]) -> Run<Vec<f64>>) -> Run<Vec<f64>> {
    let r = rm::solve_nonlinear_system(|v| f(v).unwrap_or_default(), x, 1e-11, 32)
        .map_err(|_| failed())?;
    if !r.converged || f(&r.x)?.iter().any(|v| !v.is_finite() || v.abs() > 1e-9) {
        return Err(failed());
    }
    Ok(r.x)
}
// Two-stage Radau IIA, order 3. Solve for both stage states together.
fn radau(fs: &[Expr], t: f64, u: &[f64], h: f64) -> Run<Vec<f64>> {
    let n = u.len();
    let stages = newton(&u.repeat(2), |v| {
        let (a, b) = v.split_at(n);
        let p = rhs(fs, t + h / 3., a)?;
        let q = rhs(fs, t + h, b)?;
        let mut r = vec![0.; 2 * n];
        for i in 0..n {
            r[i] = a[i] - u[i] - h * (5. * p[i] - q[i]) / 12.;
            r[n + i] = b[i] - u[i] - h * (3. * p[i] + q[i]) / 4.;
        }
        Ok(r)
    })?;
    Ok(stages[n..].to_vec())
}
pub(super) fn stiff(args: &[&str], out: &mut Answer) -> Run {
    let &[src, ic, end, n] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(end, n, 4096)?;
    let mut x = ic.split(';').map(num).collect::<Run<Vec<_>>>()?;
    let cols = match x.len() {
        1 => &["t", "x"][..],
        2 => &["t", "x", "y"][..],
        _ => return Err(syntax()),
    };
    let fs = src
        .split(';')
        .map(|s| expr(s, cols))
        .collect::<Run<Vec<_>>>()?;
    if fs.len() != x.len() {
        return Err(syntax());
    }
    let row = |t: f64, x: &[f64]| {
        std::iter::once(t)
            .chain(x.iter().copied())
            .collect::<Vec<_>>()
    };
    if out.task == Bdf {
        let sol = rm::solve_ode_stiff_bdf(
            |t, u| rhs(&fs, t, u).unwrap_or_default(),
            0.,
            num(end)?,
            &x,
            1e-6,
            1e-9,
            n,
        )
        .map_err(|_| failed())?;
        if sol.ts.last() != Some(&num(end)?) {
            return Err(failed());
        }
        return table(
            out,
            cols,
            sol.ts
                .into_iter()
                .zip(sol.ys)
                .map(|(t, x)| row(t, &x))
                .collect(),
            "Adaptif TR-BDF2",
        );
    }
    let mut rows = vec![row(0., &x)];
    for k in 0..n {
        x = radau(&fs, k as f64 * h, &x, h)?;
        rows.push(row((k + 1) as f64 * h, &x))
    }
    table(out, cols, rows, "İki aşamalı Radau IIA, üçüncü mertebe")
}

// Semi-explicit index-one DAE, x'=f(t,x,y), 0=g(t,x,y).
pub(super) fn dae(args: &[&str], out: &mut Answer) -> Run {
    let &[f, g, x, y, end, n] = args else {
        return Err(syntax());
    };
    let cols = ["t", "x", "y"];
    let (f, g) = (expr(f, &cols)?, expr(g, &cols)?);
    let gy = rm::differentiate(&g, "y").map_err(|_| syntax())?;
    let (n, h) = grid(end, n, 4096)?;
    let mut u = vec![num(x)?, num(y)?];
    let at = |e: &Expr, t: f64, u: &[f64]| val(e, &[("t", t), ("x", u[0]), ("y", u[1])]);
    let mut rows = vec![];
    let mut residual: f64 = 0.;
    for k in 0..=n {
        let t = k as f64 * h;
        let r = at(&g, t, &u)?.abs();
        if r > 1e-9 || at(&gy, t, &u)?.abs() < 1e-10 {
            return Err(domain());
        }
        residual = residual.max(r);
        rows.push(vec![t, u[0], u[1]]);
        if k < n {
            let a = at(&f, t, &u)?;
            let next = (k + 1) as f64 * h;
            u = newton(&u, |v| {
                Ok(vec![
                    v[0] - u[0] - h * (a + at(&f, next, v)?) / 2.,
                    at(&g, next, v)?,
                ])
            })?;
        }
    }
    out.step(format!("En büyük cebirsel artık {residual}"));
    table(out, &cols, rows, "İndeks 1, örtük trapez ve cebirsel kısıt")
}

// Method of steps. h <= tau ensures that all stage queries lie in the
// history or the already accepted mesh. Linear interpolation limits order.
pub(super) fn delay(args: &[&str], out: &mut Answer) -> Run {
    let &[f, history, tau, end, n] = args else {
        return Err(syntax());
    };
    let f = expr(f, &["t", "x", "z"])?;
    let history = expr(history, &["t"])?;
    let tau = num(tau)?;
    let (n, h) = grid(end, n, 8192)?;
    if tau < h {
        return Err(domain());
    }
    let hist = |t| val(&history, &[("t", t)]);
    let mut xs = vec![hist(0.)?];
    for i in 0..n {
        let t = i as f64 * h;
        let x = xs[i];
        let slope = |s: f64, u: f64| -> Run<f64> {
            let q = s - tau;
            let z = if q <= 0. {
                hist(q)?
            } else {
                let k = (q / h).min(i as f64);
                let j = k.floor() as usize;
                let a = k - j as f64;
                (1. - a) * xs[j] + a * xs[(j + 1).min(i)]
            };
            val(&f, &[("t", s), ("x", u), ("z", z)])
        };
        let a = slope(t, x)?;
        let b = slope(t + h / 2., x + h * a / 2.)?;
        let c = slope(t + h / 2., x + h * b / 2.)?;
        let d = slope(t + h, x + h * c)?;
        xs.push(finite(x + h * (a + 2. * (b + c) + d) / 6.)?);
    }
    let rows = xs
        .into_iter()
        .enumerate()
        .map(|(i, x)| vec![i as f64 * h, x])
        .collect();
    table(
        out,
        &["t", "x"],
        rows,
        "Adımlar yöntemi, RK4 ve doğrusal geçmiş ara değerlemesi",
    )
}

// SplitMix64 and Box-Muller for reproducible simulation.
pub(crate) struct Noise(pub(crate) u64);
impl Noise {
    pub(crate) fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        (((z ^ (z >> 31)) >> 12) as f64 + 0.5) / 4503599627370496.
    }
    pub(crate) fn normal(&mut self) -> f64 {
        (-2. * self.uniform().ln()).sqrt() * (std::f64::consts::TAU * self.uniform()).cos()
    }
}
pub(super) fn stochastic(args: &[&str], out: &mut Answer) -> Run {
    let &[method, f, g, x, end, n, paths, seed] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(end, n, 4096)?;
    let paths = count(paths, 16384)?;
    if paths < 2 || paths * n > 500000 {
        return Err(limit());
    }
    let mut rng = Noise(seed.parse().map_err(|_| syntax())?);
    let mut xs = vec![num(x)?; paths];
    let f = expr(f, &["t", "x"])?;
    let g = expr(g, &["t", "x"])?;
    let dx = match method {
        "euler" => None,
        "milstein" => Some(rm::differentiate(&g, "x").map_err(|_| syntax())?),
        _ => return Err(syntax()),
    };
    let mut rows = vec![vec![0., xs[0], 0., xs[0]]];
    for i in 0..n {
        let (mut mean, mut sum) = (0., 0.);
        for (j, x) in xs.iter_mut().enumerate() {
            let vars = [("t", i as f64 * h), ("x", *x)];
            let dw = h.sqrt() * rng.normal();
            let b = val(&g, &vars)?;
            let correction = if let Some(d) = &dx {
                0.5 * b * val(d, &vars)? * (dw * dw - h)
            } else {
                0.
            };
            *x = finite(*x + val(&f, &vars)? * h + b * dw + correction)?;
            let delta = *x - mean;
            mean += delta / (j + 1) as f64;
            sum += delta * (*x - mean);
        }
        rows.push(vec![
            (i + 1) as f64 * h,
            mean,
            sum / (paths - 1) as f64,
            xs[0],
        ]);
    }
    out.step(format!("{paths} yol, tohum {seed}, Itô {method}"));
    table(
        out,
        &["t", "mean", "variance", "sample"],
        rows,
        "Örnek ortalaması, yansız örnek varyansı ve ilk yol",
    )
}
