//! Forced 1-D evolution and 2-D elliptic problems with Dirichlet data.
use super::*;

fn value(e: &Expr, vars: &[(&str, f64)]) -> Run<f64> {
    let point = vars.iter().map(|&(k, v)| (k.to_string(), v)).collect();
    rm::eval(e, &point)
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(unstable)
}
pub(super) fn evolution(args: &[&str], a: &mut Answer, wave: bool) -> Run {
    let (u, v, source, left, right, k, length, time, n, m) = match (wave, args) {
        (true, [u, v, s, l, r, k, x, t, n, m]) => (*u, *v, *s, *l, *r, *k, *x, *t, *n, *m),
        (false, [u, s, l, r, k, x, t, n, m]) => (*u, "0", *s, *l, *r, *k, *x, *t, *n, *m),
        _ => return Err(syntax()),
    };
    let (k, length, time, n, m) = (
        number(k)?,
        number(length)?,
        number(time)?,
        count(n)?,
        count(m)?,
    );
    if k <= 0. || length <= 0. || time <= 0. {
        return Err(syntax());
    }
    let (u, v, s) = (
        formula(u, &["x"])?,
        formula(v, &["x"])?,
        formula(source, &["x", "t"])?,
    );
    let (l, r) = (formula(left, &["t"])?, formula(right, &["t"])?);
    let ends = |t| Ok::<_, Fault>((value(&l, &[("t", t)])?, value(&r, &[("t", t)])?));
    let (l0, r0) = ends(0.)?;
    if (at(&u, 0.)? - l0).abs() > 1e-10 || (at(&u, length)? - r0).abs() > 1e-10 {
        return Err(fail(
            Reason::Domain,
            "Başlangıç ve sınır değerleri tutarsız",
        ));
    }
    if wave {
        a.step(format!(
            "uₜₜ = {k}² uₓₓ + {}, merkezi fark, t={time}",
            tex(&s)
        ));
    } else {
        a.step(format!("uₜ = {k} uₓₓ + {}, geri Euler, t={time}", tex(&s)));
    }
    compare(a, &["x", "u"], n, |size| {
        let nt = m * (size / n);
        let dx = step(0., length, size)?;
        let dt = step(0., time, nt)?;
        let ratio = if wave {
            (k * dt / dx).powi(2)
        } else {
            k * dt / dx.powi(2)
        };
        if !ratio.is_normal() {
            return Err(unstable());
        }
        if wave && ratio > 1. {
            return Err(fail(
                Reason::Domain,
                "Dalga kararlılık koşulu cΔt/Δx ≤ 1 olmalı",
            ));
        }
        let mut y = (0..=size)
            .map(|i| at(&u, dx * i as f64))
            .collect::<Run<Vec<_>>>()?;
        y[0] = l0;
        y[size] = r0;
        let mut prev = y.clone();
        for j in 1..=nt {
            let t = if j == nt { time } else { j as f64 * dt };
            let (alpha, beta) = ends(t)?;
            let mut b = vec![];
            for i in 1..size {
                let x = i as f64 * dx;
                let forcing = value(
                    &s,
                    &[("x", x), ("t", if wave { (j - 1) as f64 * dt } else { t })],
                )?;
                let next = if wave {
                    let increment = ratio * (y[i - 1] - 2. * y[i] + y[i + 1]) + dt * dt * forcing;
                    if j == 1 {
                        y[i] + dt * at(&v, x)? + 0.5 * increment
                    } else {
                        2. * y[i] - prev[i] + increment
                    }
                } else {
                    y[i] + dt * forcing
                };
                if !next.is_finite() {
                    return Err(unstable());
                }
                b.push(next);
            }
            if !wave {
                b[0] += ratio * alpha;
                b[size - 2] += ratio * beta;
                b = sweep(vec![1. + 2. * ratio; size - 1], -ratio, b)?;
            }
            std::mem::swap(&mut prev, &mut y);
            y[0] = alpha;
            y[size] = beta;
            y[1..size].copy_from_slice(&b);
        }
        Ok(y.into_iter()
            .enumerate()
            .map(|(i, v)| vec![if i == size { length } else { i as f64 * dx }, v])
            .collect())
    })
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// Matrix-free five-point stencil on the interior nodes. The Dirichlet
// contributions are already in the right-hand side.
fn cg(n: usize, hx: f64, hy: f64, b: Vec<f64>) -> Run<Vec<f64>> {
    let apply = |x: &[f64]| {
        let mut out = vec![0.; x.len()];
        for (k, y) in out.iter_mut().enumerate() {
            *y = 2. * (hx + hy) * x[k];
            if k % n > 0 {
                *y -= hx * x[k - 1]
            }
            if k % n + 1 < n {
                *y -= hx * x[k + 1]
            }
            if k >= n {
                *y -= hy * x[k - n]
            }
            if k + n < x.len() {
                *y -= hy * x[k + n]
            }
        }
        out
    };
    let mut x = vec![0.; b.len()];
    let mut r = b.clone();
    let mut p = r.clone();
    let mut rr = dot(&r, &r);
    if !rr.is_finite() || (rr == 0. && b.iter().any(|&v| v != 0.)) {
        return Err(unstable());
    }
    if rr == 0. {
        return Ok(x);
    }
    let tol = rr * 1e-22;
    for _ in 0..(12 * n).min(1600) {
        let ap = apply(&p);
        let denom = dot(&p, &ap);
        if denom <= 0. || !denom.is_finite() {
            return Err(unstable());
        }
        let alpha = rr / denom;
        for i in 0..p.len() {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let next = dot(&r, &r);
        if next <= tol {
            let check: Vec<_> = apply(&x).iter().zip(&b).map(|(y, z)| y - z).collect();
            if dot(&check, &check) <= 100. * tol {
                return Ok(x);
            }
            return Err(unstable());
        }
        for i in 0..p.len() {
            p[i] = r[i] + (next / rr) * p[i];
        }
        rr = next;
    }
    Err(unstable())
}

pub(super) fn poisson(args: &[&str], a: &mut Answer) -> Run {
    let [source, boundary, lx, ly, n] = args else {
        return Err(syntax());
    };
    let (lx, ly, n) = (number(lx)?, number(ly)?, count(n)?);
    if lx <= 0. || ly <= 0. || n > 64 {
        return Err(fail(
            Reason::Domain,
            "Kenarlar pozitif, bölme sayısı 2–64 olmalı",
        ));
    }
    let (f, g) = (
        formula(source, &["x", "y"])?,
        formula(boundary, &["x", "y"])?,
    );
    let grid = |size: usize| -> Run<Grid> {
        let (dx, dy) = (step(0., lx, size)?, step(0., ly, size)?);
        let (hx, hy) = (1. / dx.powi(2), 1. / dy.powi(2));
        if !hx.is_normal() || !hy.is_normal() {
            return Err(unstable());
        }
        let mut rows = vec![];
        let mut b = vec![];
        let stride = size + 1;
        for j in 0..=size {
            for i in 0..=size {
                let x = if i == size { lx } else { i as f64 * dx };
                let y = if j == size { ly } else { j as f64 * dy };
                let edge = i == 0 || j == 0 || i == size || j == size;
                let v = value(if edge { &g } else { &f }, &[("x", x), ("y", y)])?;
                if !edge {
                    b.push(v)
                }
                rows.push(vec![x, y, if edge { v } else { 0. }]);
            }
        }
        for j in 1..size {
            for i in 1..size {
                let k = j * stride + i;
                b[(j - 1) * (size - 1) + i - 1] += hx * (rows[k - 1][2] + rows[k + 1][2])
                    + hy * (rows[k - stride][2] + rows[k + stride][2]);
            }
        }
        let inner = cg(size - 1, hx, hy, b)?;
        for j in 1..size {
            for i in 1..size {
                rows[j * stride + i][2] = inner[(j - 1) * (size - 1) + i - 1];
            }
        }
        Ok(rows)
    };
    let coarse = grid(n)?;
    let fine = grid(2 * n)?;
    let mut diff = 0_f64;
    for (k, row) in coarse.iter().enumerate() {
        let (i, j) = (k % (n + 1), k / (n + 1));
        diff = diff.max((row[2] - fine[2 * j * (2 * n + 1) + 2 * i][2]).abs());
    }
    if !diff.is_finite() {
        return Err(unstable());
    }
    a.step(format!(
        "−Δu = {}, sınır u = {}, beş noktalı fark ve eşlenik gradyan",
        tex(&f),
        tex(&g)
    ));
    a.variables = vec!["x".into(), "y".into(), "u".into()];
    a.components = fine
        .iter()
        .map(|r| r.iter().map(f64::to_string).collect())
        .collect();
    a.estimated_error = Some(diff);
    a.form = Some(SolutionForm::Numerical);
    a.success(
        format!("{} × {} düğüm, ağ farkı {diff:.4e}", 2 * n + 1, 2 * n + 1),
        Evidence::Numeric,
    );
    a.partial(
        Reason::IncompleteSearch,
        "Ağ farkı kesin hata sınırı değildir",
    );
    Ok(())
}
