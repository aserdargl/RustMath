use super::*;
fn periodic(n: usize, i: usize) -> (usize, usize) {
    ((i + n - 1) % n, (i + 1) % n)
}
fn setup(n: &str, time: &str, steps: &str) -> Run<(usize, usize, f64)> {
    let n = count(n, 512)?;
    let steps = count(steps, 20000)?;
    let dt = number(time)? / steps as f64;
    if n < 3 || dt <= 0. || n * steps > 1000000 {
        return Err(limit());
    }
    Ok((n, steps, dt))
}
// P1 modal upwind DG on a periodic interval. Mass diagonal h,h/3.
pub(super) fn dg(args: &[&str], a: &mut Answer) -> Run {
    let &[s, c, n, end, steps] = args else {
        return Err(syntax());
    };
    let (n, steps, dt) = setup(n, end, steps)?;
    let c = number(c)?;
    let h = 1. / n as f64;
    if dt * c.abs() > h / 3. {
        return Err(limit());
    }
    let f = formula(s, &["x"])?;
    let mut u = vec![[0.; 2]; n];
    for (i, row) in u.iter_mut().enumerate() {
        for z in [-1. / 3f64.sqrt(), 1. / 3f64.sqrt()] {
            let y = eval(&f, &["x"], &[(i as f64 + 0.5 + z / 2.) * h])?;
            row[0] += 0.5 * y;
            row[1] += 1.5 * z * y;
        }
    }
    let euler = |v: &[[f64; 2]]| {
        let flux = |i: usize| {
            if c >= 0. {
                c * (v[i][0] + v[i][1])
            } else {
                let j = (i + 1) % n;
                c * (v[j][0] - v[j][1])
            }
        };
        (0..n)
            .map(|i| {
                let left = flux((i + n - 1) % n);
                let right = flux(i);
                [
                    v[i][0] + dt / h * (left - right),
                    v[i][1] + 3. * dt / h * (2. * c * v[i][0] - left - right),
                ]
            })
            .collect::<Vec<_>>()
    };
    for _ in 0..steps {
        rm::limits::tick();
        let mut temp = euler(&euler(&u));
        for (r, b) in temp.iter_mut().zip(&u) {
            for k in 0..2 {
                r[k] = 0.75 * b[k] + 0.25 * r[k]
            }
        }
        for (r, b) in u.iter_mut().zip(euler(&temp)) {
            for k in 0..2 {
                r[k] = (r[k] + 2. * b[k]) / 3.
            }
        }
    }
    output(
        a,
        &["x", "mean", "slope"],
        u.iter()
            .enumerate()
            .map(|(i, r)| vec![(i as f64 + 0.5) * h, r[0], r[1]])
            .collect(),
        "Upwind DG P1 / SSPRK3",
    )
}
pub(super) fn system(args: &[&str], a: &mut Answer) -> Run {
    let &[f, g, u, v, d, e, n, end, steps] = args else {
        return Err(syntax());
    };
    let (n, steps, dt) = setup(n, end, steps)?;
    let diff = [number(d)?, number(e)?];
    let h = 1. / n as f64;
    if diff.iter().any(|x| *x < 0. || dt * x > 0.5 * h * h) {
        return Err(limit());
    }
    let labels = ["x", "t", "u", "v"];
    let reactions = [formula(f, &labels)?, formula(g, &labels)?];
    let init = [formula(u, &["x"])?, formula(v, &["x"])?];
    let mut state = vec![[0.; 2]; n];
    for (i, r) in state.iter_mut().enumerate() {
        for k in 0..2 {
            r[k] = eval(&init[k], &["x"], &[i as f64 * h])?
        }
    }
    let step = |s: &[[f64; 2]], t: f64| -> Run<Vec<[f64; 2]>> {
        let mut next = s.to_vec();
        for (i, row) in next.iter_mut().enumerate() {
            let (l, r) = periodic(n, i);
            for k in 0..2 {
                let source = eval(&reactions[k], &labels, &[i as f64 * h, t, s[i][0], s[i][1]])?;
                row[k] += dt * (diff[k] * (s[l][k] - 2. * s[i][k] + s[r][k]) / (h * h) + source);
            }
        }
        Ok(next)
    };
    for j in 0..steps {
        rm::limits::tick();
        let t = j as f64 * dt;
        let second = step(&step(&state, t)?, t + dt)?;
        for (r, y) in state.iter_mut().zip(second) {
            for k in 0..2 {
                r[k] = r[k].midpoint(y[k])
            }
        }
    }
    output(
        a,
        &["x", "u", "v"],
        state
            .iter()
            .enumerate()
            .map(|(i, s)| vec![i as f64 * h, s[0], s[1]])
            .collect(),
        "Periodic nonlinear reaction diffusion / Heun",
    )
}
// Stress = E(u_x - αT). With clamped ends the constant stress is
// -Eα mean(T). Cellwise strain gives the displacement increment.
pub(super) fn thermo(args: &[&str], a: &mut Answer) -> Run {
    let &[source, k, young, alpha, n] = args else {
        return Err(syntax());
    };
    let (k, e, alpha, n) = (number(k)?, number(young)?, number(alpha)?, count(n, 4096)?);
    if k <= 0. || e <= 0. || n < 2 {
        return Err(syntax());
    }
    let f = formula(source, &["x"])?;
    let h = 1. / n as f64;
    let mut t = vec![0.; n + 1];
    let mut diag = vec![2.; n + 1];
    for i in 1..n {
        let r = if i == 1 { 0. } else { 1. / diag[i - 1] };
        diag[i] -= r;
        t[i] = h * h * eval(&f, &["x"], &[i as f64 * h])? / k + r * t[i - 1]
    }
    for i in (1..n).rev() {
        t[i] = (t[i] + t[i + 1]) / diag[i]
    }
    let mean = h * t.iter().sum::<f64>();
    let stress = -e * alpha * mean;
    let mut u = 0.;
    let mut data = vec![];
    for i in 0..=n {
        if i > 0 {
            u += alpha * h * (t[i - 1].midpoint(t[i]) - mean)
        }
        data.push(vec![i as f64 * h, t[i], u, stress])
    }
    output(
        a,
        &["x", "T", "u", "stress"],
        data,
        "Steady heat to clamped thermoelasticity",
    )
}
