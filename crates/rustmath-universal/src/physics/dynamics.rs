//! Supplementary flow, delay, stochastic and history-dependent solvers.
use super::*;
use rm::poly::UniPoly as P;

fn list(s: &str) -> Run<Vec<f64>> {
    s.split(';').map(num).collect()
}

// Match coefficients, including resonant triangular forcing. No sampling.
fn flow(args: &[&str], out: &mut Answer) -> Run {
    let &[f, g, x, y] = args else {
        return Err(syntax());
    };
    let (mut p, mut q) = (polynomial(f, "y")?, polynomial(g, "y")?);
    let pick = |p: &mut MultiPoly, name: &str, power| {
        p.terms
            .remove(&BTreeMap::from([(name.to_owned(), power)]))
            .unwrap_or(R::from_int(0))
    };
    let (a, b) = (pick(&mut p, "x", 1), pick(&mut q, "y", 1));
    let unsupported = || {
        fail(
            Reason::UnsupportedForm,
            "No closed triangular or radial form",
        )
    };
    if p.terms.is_empty() {
        let (x0, y0) = (rational(x)?, rational(y)?);
        let mut terms = vec![format!("({y0})")];
        for (m, c) in q.terms {
            let k = m.get("x").copied().unwrap_or(0);
            if m.contains_key("y") || k > 16 {
                return Err(unsupported());
            }
            let delta = ((a * R::from_int(k.into())).ok_or_else(limit)? - b).ok_or_else(limit)?;
            let weight = (c * x0.pow_i32(k as i32).ok_or_else(limit)?).ok_or_else(limit)?;
            if weight.is_zero() {
                continue;
            }
            if delta.is_zero() {
                terms.push(format!("({weight})*t"))
            } else {
                terms.push(format!(
                    "({})*(exp(({delta})*t)-1)",
                    (weight / delta).ok_or_else(limit)?
                ))
            }
        }
        let xs = format!("({x0})*exp(({a})*t)");
        let ys = format!("exp(({b})*t)*({})", terms.join("+"));
        out.step("Triangular polynomial flow with resonant modes");
        out.components = vec![vec![xs.clone()], vec![ys.clone()]];
        out.form = Some(SolutionForm::Closed);
        out.success(format!("x={xs}, y={ys}"), Evidence::Exact);
        return Ok(());
    }
    let w = pick(&mut q, "x", 1);
    let neg = pick(&mut p, "y", 1);
    let beta = pick(&mut p, "x", 3);
    if a != b || neg != -w || pick(&mut q, "y", 3) != beta {
        return Err(unsupported());
    }
    let cross = |p: &mut MultiPoly, i, j| {
        p.terms
            .remove(&BTreeMap::from([("x".into(), i), ("y".into(), j)]))
            .unwrap_or(R::from_int(0))
    };
    if cross(&mut p, 1, 2) != beta
        || cross(&mut q, 2, 1) != beta
        || !p.terms.is_empty()
        || !q.terms.is_empty()
    {
        return Err(unsupported());
    }
    radial(
        &[&a.to_string(), &beta.to_string(), &w.to_string(), x, y],
        out,
    )
}
// In complex coordinates the radius and angle separate.  The radial
// multiplier is the positive branch through the given initial point.
fn radial(args: &[&str], out: &mut Answer) -> Run {
    let &[alpha, beta, omega, x, y] = args else {
        return Err(syntax());
    };
    let (a, b, w, x, y) = (
        rational(alpha)?,
        rational(beta)?,
        rational(omega)?,
        rational(x)?,
        rational(y)?,
    );
    let r = ((x * x).ok_or_else(limit)? + (y * y).ok_or_else(limit)?).ok_or_else(limit)?;
    let c = (b * r).ok_or_else(limit)?;
    let den = if a.is_zero() {
        format!("1-2*({c})*t")
    } else {
        format!("1-({})*(exp(2*({a})*t)-1)", (c / a).ok_or_else(limit)?)
    };
    let scale = format!("exp(({a})*t)/sqrt({den})");
    let (cos, sin) = (format!("cos(({w})*t)"), format!("sin(({w})*t)"));
    out.components = vec![
        vec![format!("({scale})*(({x})*{cos}-({y})*{sin})")],
        vec![format!("({scale})*(({x})*{sin}+({y})*{cos})")],
    ];
    out.condition(format!("{den} > 0"));
    out.step("r' = αr + βr³, θ' = ω");
    out.form = Some(SolutionForm::Closed);
    out.success(
        format!("x={}, y={}", out.components[0][0], out.components[1][0]),
        Evidence::Exact,
    );
    Ok(())
}
// For y'=F(y/x) use the scaling generator x∂x+y∂y. For y'=F(y-mx)
// the translation generator ∂x+m∂y yields the same autonomous reduction.
fn lie(args: &[&str], a: &mut Answer) -> Run {
    let (s, shift, chart, rhs) = match args {
        ["scale", s] => {
            a.condition("x ≠ 0".into());
            (*s, P::var(), "u = y/x".to_owned(), "ln|x|")
        }
        ["translate", s, m] => {
            let m = rational(m)?;
            (*s, P::constant(m), format!("u = y - ({m})x"), "x")
        }
        _ => return Err(syntax()),
    };
    literals(s)?;
    let f = P::from_expr(&expr(s, &["u"])?, "u").ok_or_else(syntax)?;
    let d = f.sub(&shift).ok_or_else(limit)?;
    if d.degree() > 8 {
        return Err(limit());
    }
    a.step(chart.clone());
    if d.is_zero() {
        a.success(format!("{chart}, u = C"), Evidence::Exact);
        return Ok(());
    }
    let integrand = Expr::Div(Box::new(Expr::Num(1.)), Box::new(d.to_expr("u")));
    let primitive = rm::symbolic_integrate(&integrand, "u").map_err(missing)?;
    let certainty =
        rm::verify::antiderivative(&integrand, &primitive, "u").map_err(|_| failed())?;
    let evidence = match certainty {
        rm::verify::Certainty::Proven => Evidence::Symbolic,
        rm::verify::Certainty::Checked => Evidence::Sampled,
        _ => return Err(failed()),
    };
    let p = tex(&d.to_expr("u"));
    let mut forms = vec![format!("{} = {rhs} + C ({p} ≠ 0)", tex(&primitive))];
    if d.degree() > 0 {
        forms.push(format!("u constant, {p} = 0"))
    }
    a.form = Some(SolutionForm::Implicit);
    a.components = forms.iter().map(|r| vec![r.clone()]).collect();
    a.success(format!("{chart}: {}", forms.join(" ∨ ")), evidence);
    Ok(())
}
fn delay(args: &[&str], out: &mut Answer) -> Run {
    let &[rhs, history, lags, end, steps] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(end, steps, 8192)?;
    let delays = lags
        .split(';')
        .map(|s| expr(s, &["t", "x"]))
        .collect::<Run<Vec<_>>>()?;
    if delays.len() > 4 {
        return Err(limit());
    }
    let labels = &["t", "x", "u", "v", "w", "z"][..2 + delays.len()];
    let f = expr(rhs, labels)?;
    let history = expr(history, &["t"])?;
    let hist = |t| val(&history, &[("t", t)]);
    let mut xs = vec![hist(0.)?];
    for i in 0..n {
        rm::limits::tick();
        let t = i as f64 * h;
        let x = xs[i];
        let slope = |s: f64, y: f64| -> Run<f64> {
            let mut env = vec![("t", s), ("x", y)];
            for (name, tau) in labels[2..].iter().zip(&delays) {
                let lag = val(tau, &env)?;
                if lag < h {
                    return Err(domain());
                }
                let q = s - lag;
                let old = if q <= 0. {
                    hist(q)?
                } else {
                    let k = (q / h).min(i as f64);
                    let j = k.floor() as usize;
                    xs[j] + (k - j as f64) * (xs[(j + 1).min(i)] - xs[j])
                };
                env.push((name, old));
            }
            val(&f, &env)
        };
        let a = slope(t, x)?;
        let b = slope(t + h / 2., x + h * a / 2.)?;
        let c = slope(t + h / 2., x + h * b / 2.)?;
        let d = slope(t + h, x + h * c)?;
        xs.push(finite(x + h * (a + 2. * b + 2. * c + d) / 6.)?);
    }
    table(
        out,
        &["t", "x"],
        xs.iter()
            .enumerate()
            .map(|(i, &x)| vec![i as f64 * h, x])
            .collect(),
        "RK4, interpolated variable delays",
    )
}
fn stochastic(args: &[&str], out: &mut Answer) -> Run {
    let &[drift, diffusion, start, end, steps, paths, seed] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(end, steps, 4096)?;
    let paths = count(paths, 16384)?;
    let initial = list(start)?;
    let d = initial.len();
    if !(2..=4).contains(&d) || paths < 2 || paths * n > 250000 {
        return Err(limit());
    }
    let labels = &["t", "x", "y", "z", "u"][..=d];
    let parse_row = |s: &str| {
        s.split(';')
            .map(|e| expr(e, labels))
            .collect::<Run<Vec<_>>>()
    };
    let f = parse_row(drift)?;
    let g = diffusion
        .split('|')
        .map(parse_row)
        .collect::<Run<Vec<_>>>()?;
    if f.len() != d || g.len() != d || g[0].len() > 4 || g.iter().any(|r| r.len() != g[0].len()) {
        return Err(syntax());
    }
    let mut noise = Noise(seed.parse().map_err(|_| syntax())?);
    let mut mean = vec![0.; d];
    let mut cov = vec![vec![0.; d]; d];
    for path in 1..=paths {
        let mut x = initial.clone();
        for k in 0..n {
            rm::limits::tick();
            let env = labels
                .iter()
                .copied()
                .zip(std::iter::once(k as f64 * h).chain(x.iter().copied()))
                .collect::<Vec<_>>();
            let dw = g[0]
                .iter()
                .map(|_| h.sqrt() * noise.normal())
                .collect::<Vec<_>>();
            for j in 0..d {
                let mut dx = h * val(&f[j], &env)?;
                for (e, w) in g[j].iter().zip(&dw) {
                    dx += w * val(e, &env)?
                }
                x[j] = finite(x[j] + dx)?
            }
        }
        let delta = x.iter().zip(&mean).map(|(u, v)| u - v).collect::<Vec<_>>();
        for j in 0..d {
            mean[j] += delta[j] / path as f64
        }
        for i in 0..d {
            for j in 0..d {
                cov[i][j] += delta[i] * (x[j] - mean[j]) / (paths - 1) as f64
            }
        }
    }
    out.variables = labels[1..].iter().map(|x| x.to_string()).collect();
    numerics::rows(
        out,
        std::iter::once(mean).chain(cov).collect(),
        "Euler-Maruyama terminal mean and covariance",
    )
}
fn caputo(args: &[&str], out: &mut Answer) -> Run {
    let &[rhs, order, start, end, steps] = args else {
        return Err(syntax());
    };
    let (n, h) = grid(end, steps, 4096)?;
    let alpha = num(order)?;
    if !(0.0 < alpha && alpha < 1.) {
        return Err(domain());
    }
    let f = expr(rhs, &["t", "x"])?;
    let x0 = num(start)?;
    let eval = |t, x| val(&f, &[("t", t), ("x", x)]);
    let p = h.powf(alpha) / rm::special::gamma(alpha + 1.).map_err(missing)?;
    let c = p / (1. + alpha);
    let weights = (0..=n).map(|j| (j as f64).powf(alpha)).collect::<Vec<_>>();
    let power = |j: usize| j as f64 * weights[j];
    let mut fs = vec![eval(0., x0)?];
    let mut rows = vec![vec![0., x0]];
    for k in 1..=n {
        rm::limits::tick();
        let mut pred = x0;
        let mut corr = x0;
        for (j, g) in fs.iter().enumerate() {
            let m = k - j;
            pred += p * (weights[m] - weights[m - 1]) * g;
            let w = if j == 0 {
                power(k - 1) - (k as f64 - 1. - alpha) * weights[k]
            } else {
                power(m + 1) - 2. * power(m) + power(m - 1)
            };
            corr += c * w * g;
        }
        let t = h * k as f64;
        let y = finite(corr + c * eval(t, pred)?)?;
        fs.push(eval(t, y)?);
        rows.push(vec![t, y]);
    }
    table(out, &["t", "x"], rows, "Caputo Adams PECE")
}
fn layer(args: &[&str], out: &mut Answer) -> Run {
    let &[s, eps, speed, left, right, order, steps] = args else {
        return Err(syntax());
    };
    let (eps, b, l, r) = (num(eps)?, num(speed)?, num(left)?, num(right)?);
    if eps <= 0. || b <= 0. || eps >= b {
        return Err(domain());
    }
    let steps = count(steps, 4096)?;
    let order: usize = order.parse().map_err(|_| syntax())?;
    let mut p = P::from_expr(&expr(s, &["x"])?, "x").ok_or_else(syntax)?;
    if order > 16 || p.degree() > 16 {
        return Err(limit());
    }
    // Truncated inverse (b+εD)^-1 applied to the forcing.
    let mut coeff = vec![0.; p.degree() + 1];
    let mut scale = 1. / b;
    for _ in 0..=order {
        for (i, c) in p.coeffs.iter().enumerate() {
            coeff[i] += scale * c.to_f64() / (i + 1) as f64
        }
        p = p.derivative().ok_or_else(limit)?;
        scale *= -eps / b;
    }
    let primitive = |x: f64| x * coeff.iter().rev().fold(0., |y, c| y * x + c);
    let outer = |x: f64| r + primitive(x) - primitive(1.);
    let den = -(-b / eps).exp_m1();
    let rows = (0..=steps)
        .map(|j| {
            let x = j as f64 / steps as f64;
            let inner = (l - outer(0.)) * ((-b * x / eps).exp() - (-b / eps).exp()) / den;
            vec![x, outer(x), inner, outer(x) + inner]
        })
        .collect();
    table(
        out,
        &["x", "outer", "layer", "y"],
        rows,
        "Matched boundary layer εy'' + b y' = f(x)",
    )
}
fn chaos(args: &[&str], out: &mut Answer) -> Run {
    let &[s, x0, lo, hi, samples, burn, keep] = args else {
        return Err(syntax());
    };
    let (x0, lo, hi) = (num(x0)?, num(lo)?, num(hi)?);
    let (m, b, k) = (
        count(samples, 512)?,
        count(burn, 10000)?,
        count(keep, 4096)?,
    );
    if m * (b + k) > 500000 || m * k > 32768 || hi < lo {
        return Err(limit());
    }
    let f = expr(s, &["x", "r"])?;
    let d = rm::differentiate(&f, "x").map_err(missing)?;
    let mut rows = vec![];
    let mut critical = vec![];
    for i in 0..m {
        let r = lo + (hi - lo) * i as f64 / (m - 1).max(1) as f64;
        let mut x = x0;
        let mut log = 0.;
        let mut points = vec![];
        for j in 0..b + k {
            rm::limits::tick();
            let env = [("x", x), ("r", r)];
            if j >= b {
                let g = val(&d, &env)?.abs();
                log += g.ln()
            }
            x = val(&f, &env)?;
            if j >= b {
                points.push(x)
            }
        }
        if log == f64::NEG_INFINITY {
            critical.push(rows.len());
            log = 0.;
        }
        for x in points {
            rows.push(vec![r, x, log / k as f64])
        }
    }
    table(
        out,
        &["r", "x", "lyapunov"],
        rows,
        "Bifurcation samples and finite-time Lyapunov exponent",
    )?;
    for start in critical {
        for row in &mut out.components[start..start + k] {
            row[2] = "-∞".into()
        }
    }
    let last = out.components.last().ok_or_else(failed)?;
    out.result = format!("r={}, x={}, lyapunov={}", last[0], last[1], last[2]);
    Ok(())
}
pub(super) fn compute(args: &[&str], a: &mut Answer) -> Run {
    let (&op, rest) = args.split_first().ok_or_else(syntax)?;
    match op {
        "flow" => flow(rest, a),
        "radial" => radial(rest, a),
        "lie" => lie(rest, a),
        "delay" => delay(rest, a),
        "sde" => stochastic(rest, a),
        "caputo" => caputo(rest, a),
        "layer" => layer(rest, a),
        "map" => chaos(rest, a),
        _ => Err(syntax()),
    }
}
