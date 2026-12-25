//! Statistical methods. Data rows are separated by semicolons, fields by colons.
use super::*;
use numerics::tape::Tape;
use physics::Noise;
fn syntax() -> Fault {
    fail(
        Reason::Syntax,
        "Veri boyutlarını ve istatistik komutunu kontrol edin",
    )
}
fn domain() -> Fault {
    fail(Reason::Domain, "Geçersiz dağılım veya veri değeri")
}
fn failed() -> Fault {
    fail(Reason::NoConvergence, "Model yakınsamadı veya veri tekil")
}
fn finite(v: f64) -> Run<f64> {
    v.is_finite().then_some(v).ok_or_else(domain)
}
fn num(s: &str) -> Run<f64> {
    finite(s.trim().parse().map_err(|_| syntax())?)
}
fn nat(s: &str, min: usize, max: usize) -> Run<usize> {
    let n = s.parse().map_err(|_| syntax())?;
    if !(min..=max).contains(&n) {
        return Err(domain());
    }
    Ok(n)
}
fn vector(s: &str) -> Run<Vec<f64>> {
    s.split(';').map(num).collect()
}
fn matrix(s: &str) -> Run<Vec<Vec<f64>>> {
    let m = s
        .split(';')
        .map(|r| r.split(':').map(num).collect::<Run<Vec<_>>>())
        .collect::<Run<Vec<_>>>()?;
    if m.is_empty() || m[0].is_empty() || m[0].len() > 32 || m.iter().any(|r| r.len() != m[0].len())
    {
        return Err(syntax());
    }
    Ok(m)
}
fn noise(seed: &str) -> Run<Noise> {
    Ok(Noise(seed.parse().map_err(|_| syntax())?))
}
fn rows(a: &mut Answer, method: &str, fields: &str, data: Vec<Vec<f64>>) -> Run {
    if data.is_empty() || data.iter().flatten().any(|x| !x.is_finite()) {
        return Err(failed());
    }
    a.components = data
        .iter()
        .map(|r| r.iter().map(ToString::to_string).collect())
        .collect();
    a.step(method);
    a.step(fields);
    a.success(
        format!("{} · {}", method, a.components[0].join(", ")),
        Evidence::Numeric,
    );
    Ok(())
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn moments(x: &[f64]) -> Run<(f64, f64)> {
    let mut m = 0.;
    let mut s = 0.;
    if x.len() < 2 {
        return Err(syntax());
    }
    for (i, &v) in x.iter().enumerate() {
        let d = v - m;
        m += d / (i + 1) as f64;
        s += d * (v - m)
    }
    Ok((finite(m)?, finite(s / (x.len() - 1) as f64)?))
}
fn beta(args: &[&str], a: &mut Answer) -> Run {
    let &[alpha, beta, success, n] = args else {
        return Err(syntax());
    };
    let (alpha, beta) = (num(alpha)?, num(beta)?);
    let n = nat(n, 0, 1000000000)?;
    let k = nat(success, 0, n)?;
    if alpha <= 0. || beta <= 0. {
        return Err(domain());
    }
    let (p, q) = (alpha + k as f64, beta + (n - k) as f64);
    let s = finite(p + q)?;
    let m = p / s;
    rows(
        a,
        "Beta–Binom",
        "Sonsal alfa, beta, ortalama ve varyans",
        vec![vec![p, q, m, m * (q / s) / (s + 1.)]],
    )
}
// Random walk Metropolis with an unnormalized log posterior on R.
fn mcmc(args: &[&str], a: &mut Answer) -> Run {
    let &[src, start, scale, burn, n, seed] = args else {
        return Err(syntax());
    };
    let (burn, n) = (nat(burn, 0, 100000)?, nat(n, 20, 100000)?);
    let mut rng = noise(seed)?;
    let (mut x, h) = (num(start)?, num(scale)?);
    if h <= 0. {
        return Err(domain());
    }
    let f = Tape::new(src, &["x".into()])?;
    let mut y = f.value(&[x])?;
    let mut samples = Vec::with_capacity(n);
    let mut accepted = 0;
    for i in 0..burn + n {
        let z = finite(x + h * rng.normal())?;
        let t = f.value(&[z])?;
        if rng.uniform().ln() < t - y {
            x = z;
            y = t;
            if i >= burn {
                accepted += 1
            }
        }
        if i >= burn {
            samples.push(x)
        }
    }
    if accepted == 0 {
        return Err(failed());
    }
    let (mean, var) = moments(&samples)?;
    let summaries = samples
        .chunks_exact(n.isqrt())
        .map(|s| s.iter().sum::<f64>() / s.len() as f64)
        .collect::<Vec<_>>();
    let se = (moments(&summaries)?.1 / summaries.len() as f64).sqrt();
    samples.sort_by(f64::total_cmp);
    a.step(format!("{burn} ısınma, {n} örnek, tohum {seed}"));
    rows(
        a,
        "Metropolis",
        "Ortalama, varyans, kabul oranı, %2.5 ve %97.5 nicelikleri, blok ortalamalarından standart hata",
        vec![vec![
            mean,
            var,
            accepted as f64 / n as f64,
            samples[(n - 1) / 40],
            samples[(n - 1) * 39 / 40],
            se,
        ]],
    )?;
    a.evidence = Evidence::Sampled;
    Ok(())
}

mod data;
mod models;
mod series;
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let (&op, args) = args.split_first().ok_or_else(syntax)?;
    match op {
        "ridge" => models::ridge(args, a),
        "fit" => models::fit(args, a),
        "delta" => models::delta(args, a),
        "pca" => data::pca(args, a),
        "survival" => data::survival(args, a),
        "doe" => data::design(args, a),
        "mc" | "lhs" => data::sample(op, args, a),
        "beta" => beta(args, a),
        "mcmc" => mcmc(args, a),
        "arima" => series::arima(args, a),
        "kalman" => series::kalman(args, a),
        _ => Err(syntax()),
    }
}

mod inference;
pub(super) use inference::models;
