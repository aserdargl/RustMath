use super::*;
use crate::signal::C;
fn evaluate(p: &[f64], z: C) -> C {
    p.iter().fold(C::default(), |v, c| v * z + c)
}
fn poles(p: &[f64]) -> Run<Vec<C>> {
    let n = p.len() - 1;
    require((1..=32).contains(&n) && p[0] != 0.)?;
    let a = M::from_fn(n, n, |i, j| {
        if i == 0 {
            -p[j + 1] / p[0]
        } else if i == j + 1 {
            1.
        } else {
            0.
        }
    });
    eigen(a)
}
fn eigen(a: M) -> Run<Vec<C>> {
    require(a.is_square() && a.nrows() <= 32 && a.iter().all(|v| v.is_finite()))?;
    let z = nalgebra::linalg::Schur::try_new(a, 1e-14, 2000)
        .ok_or_else(failed)?
        .complex_eigenvalues();
    require(z.iter().all(|v| v.is_finite()))?;
    Ok(z.iter().copied().collect())
}
fn response(op: &str, numr: &str, den: &str, grid: &str) -> Run<Table> {
    let (b, d) = (vector(numr)?, vector(den)?);
    require(b.len() <= d.len() && d[0] != 0. && d.len() <= 33)?;
    let mut out = vec![];
    let mut phase = 0.;
    for w in vector(grid)? {
        if op == "locus" {
            require(w >= 0.)?;
            let mut p = d.clone();
            for (a, c) in p.iter_mut().rev().zip(b.iter().rev()) {
                *a += w * c
            }
            for z in poles(&p)? {
                out.push(vec![w, z.re, z.im])
            }
            continue;
        }
        let s = C::new(0., w);
        let g = evaluate(&b, s) / evaluate(&d, s);
        let mut angle = g.arg().to_degrees();
        if !out.is_empty() {
            angle += 360. * ((phase - angle) / 360.).round()
        }
        phase = angle;
        let db = 20. * g.norm().log10();
        out.push(match op {
            "bode" => vec![w, db, angle],
            "nichols" => vec![angle, db, w],
            _ => vec![w, g.re, g.im],
        })
    }
    Ok(out)
}
fn state(args: &[&str]) -> Run<Table> {
    let &[a, b, c, d, x, u] = args else {
        return Err(syntax());
    };
    let (a, b, c, d, u) = (mat(a)?, mat(b)?, mat(c)?, mat(d)?, mat(u)?);
    let n = a.nrows();
    require(
        a.is_square()
            && b.nrows() == n
            && c.ncols() == n
            && d.shape() == (c.nrows(), b.ncols())
            && u.ncols() == b.ncols()
            && c.nrows() <= 32,
    )?;
    let mut x = vecn(x, n)?;
    let mut out = vec![];
    for r in u.row_iter() {
        let v = r.transpose();
        let y = &c * &x + &d * &v;
        out.push(y.iter().chain(x.iter()).copied().collect());
        x = &a * x + &b * v;
    }
    Ok(out)
}
pub(super) fn compute(op: &str, args: &[&str]) -> Run<(&'static str, Table)> {
    Ok(match (op, args) {
        ("tf", [b, d, re, im]) => {
            let (b, d) = (vector(b)?, vector(d)?);
            let s = C::new(num(re)?, num(im)?);
            let g = evaluate(&b, s) / evaluate(&d, s);
            ("Re G(s), Im G(s)", vec![vec![g.re, g.im]])
        }
        ("state", _) => ("y[k], x[k]", state(args)?),
        ("bode" | "nyquist" | "nichols" | "locus", [b, d, w]) => (
            match op {
                "bode" => "rad/s, dB, degrees",
                "nichols" => "degrees, dB, rad/s",
                "locus" => "K, Re pole, Im pole",
                _ => "rad/s, Re, Im",
            },
            response(op, b, d, w)?,
        ),
        ("pid", [gain, tau, delay, lambda]) => {
            let (g, t, d, l) = (num(gain)?, num(tau)?, num(delay)?, num(lambda)?);
            require(g != 0. && t > 0. && d >= 0. && l > 0.)?;
            let ti = t + d / 2.;
            let kp = ti / (g * (l + d / 2.));
            (
                "IMC FOPDT: Kp, Ki, Kd",
                vec![vec![kp, kp / ti, kp * t * d / (2. * ti)]],
            )
        }
        ("lqr", [a, b, q, r]) => (
            "K, u=-Kx",
            table(&riccati(&mat(a)?, &mat(b)?, mat(q)?, mat(r)?)?),
        ),
        ("lqg", [a, b, c, q, r, w, v]) => {
            let (a, b, c) = (mat(a)?, mat(b)?, mat(c)?);
            let k = riccati(&a, &b, mat(q)?, mat(r)?)?;
            let gain = riccati(&a.transpose(), &c.transpose(), mat(w)?, mat(v)?)?.transpose();
            let mut out = table(&k);
            out.extend(table(&gain));
            ("K rows, then predictor gain L rows", out)
        }
        ("mpc", _) => ("planned inputs, first row applied", mpc(args)?),
        ("identify", [u, y, na, nb]) => {
            let (u, y) = (vector(u)?, vector(y)?);
            let (na, nb) = (nat(na, 1, 16)?, nat(nb, 1, 16)?);
            let lag = na.max(nb);
            require(y.len() == u.len() && y.len() >= lag + na + nb)?;
            let x = M::from_fn(y.len() - lag, na + nb, |i, j| {
                if j < na {
                    y[i + lag - 1 - j]
                } else {
                    u[i + lag - 1 - (j - na)]
                }
            });
            let target = V::from_column_slice(&y[lag..]);
            let beta = least(&x, &target)?;
            let rms = (&x * &beta - target).norm() / (x.nrows() as f64).sqrt();
            (
                "ARX: y lags, u lags / RMSE",
                vec![beta.as_slice().to_vec(), vec![rms]],
            )
        }
        ("stability", [mode, a]) => {
            let z = if a.contains(':') || !a.contains(';') {
                eigen(mat(a)?)?
            } else {
                poles(&vector(a)?)?
            };
            let margin = match *mode {
                "ct" => z.iter().map(|p| -p.re).fold(f64::INFINITY, f64::min),
                "dt" => z
                    .iter()
                    .map(|p| 1. - p.norm())
                    .fold(f64::INFINITY, f64::min),
                _ => return Err(syntax()),
            };
            let mut out = vec![vec![margin]];
            out.extend(z.iter().map(|v| vec![v.re, v.im]));
            ("stability margin / poles", out)
        }
        _ => return Err(syntax()),
    })
}

fn weights(q: &M, n: usize, strict: bool) -> Run {
    require(q.shape() == (n, n) && q == &q.transpose())?;
    if strict {
        require(q.clone().cholesky().is_some())
    } else {
        require(eigen(q.clone())?.iter().all(|v| v.re >= -1e-12))
    }
}
// Discrete algebraic Riccati iteration with closed-loop stability check.
fn riccati(a: &M, b: &M, q: M, r: M) -> Run<M> {
    require(a.is_square() && a.nrows() == b.nrows())?;
    weights(&q, a.nrows(), false)?;
    weights(&r, b.ncols(), true)?;
    let mut p = q.clone();
    for _ in 0..3000 {
        rm::limits::tick();
        let bt = b.transpose() * &p;
        let k = (&r + &bt * b)
            .cholesky()
            .ok_or_else(failed)?
            .solve(&(&bt * a));
        let closed = a - b * &k;
        let next = &q + k.transpose() * &r * &k + closed.transpose() * &p * &closed;
        require(next.iter().all(|v| v.is_finite()))?;
        if (&next - &p).amax() <= 1e-11 * (1. + next.amax()) {
            require(eigen(closed)?.iter().all(|z| z.norm() < 1.))?;
            return Ok(k);
        }
        p = (&next + next.transpose()) * 0.5;
    }
    Err(failed())
}

// Condense the finite horizon tracking problem into a box QP.
fn mpc(args: &[&str]) -> Run<Table> {
    let &[a, b, q, r, x, target, h, lo, hi] = args else {
        return Err(syntax());
    };
    let (a, b, q, r) = (mat(a)?, mat(b)?, mat(q)?, mat(r)?);
    let (n, m) = b.shape();
    let h = nat(h, 1, 100)?;
    require(a.shape() == (n, n) && m * h <= 128)?;
    weights(&q, n, false)?;
    weights(&r, m, true)?;
    let (lo, hi) = (num(lo)?, num(hi)?);
    require(lo <= hi)?;
    let mut free = vecn(x, n)?;
    let target = vecn(target, n)?;
    let size = h * m;
    let mut map = M::zeros(n, size);
    let mut g = V::zeros(size);
    let mut hess = M::zeros(size, size);
    for k in 0..h {
        free = &a * free;
        map = &a * map;
        map.columns_mut(k * m, m).copy_from(&b);
        let w = map.transpose() * &q;
        g += &w * (&free - &target);
        hess += w * &map;
        for i in 0..m {
            for j in 0..m {
                hess[(k * m + i, k * m + j)] += r[(i, j)]
            }
        }
    }
    require(hess.iter().chain(g.iter()).all(|x| x.is_finite()))?;
    let mut u = V::from_element(size, 0f64.clamp(lo, hi));
    for _ in 0..4000 {
        rm::limits::tick();
        for i in 0..size {
            let grad = hess.column(i).dot(&u) + g[i];
            u[i] = (u[i] - grad / hess[(i, i)]).clamp(lo, hi)
        }
        let grad = &hess * &u + &g;
        if (0..size).all(|i| (u[i] - (u[i] - grad[i]).clamp(lo, hi)).abs() <= 1e-8) {
            return Ok(u.as_slice().chunks(m).map(|r| r.to_vec()).collect());
        }
    }
    Err(failed())
}
