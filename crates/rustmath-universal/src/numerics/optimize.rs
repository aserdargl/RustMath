use super::*;
pub(super) fn program(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[src, names, cons] = args else {
        return Err(syntax());
    };
    let spec = names
        .split(';')
        .map(|v| format!("{v}:0"))
        .collect::<Vec<_>>()
        .join(";");
    let (vars, _) = bounds(&spec)?;
    if vars.len() > 6 || cons.split(';').count() > 14 {
        return Err(limit());
    }
    let proof = convex::program(src, &vars, cons, op == "lp")
        .ok_or_else(|| fail(Reason::NoMethod, "Tam KKT sertifikası bulunamadı"))?;
    a.components
        .push(vars.iter().map(|v| proof.point[v].clone()).collect());
    a.variables = vars;
    a.step("Rasyonel aktif kümeler, KKT ve pozitif yarı tanımlılık denetimi");
    a.success(proof.minimum.clone(), Evidence::Certified);
    a.components
        .push(vec![serde_json::to_string(&proof).map_err(|_| failed())?]);
    Ok(())
}
fn model(src: &str, spec: &str) -> Run<(Vec<String>, Vec<I>, Vec<Tape>)> {
    let (vars, b) = bounds(spec)?;
    let fs = src
        .split(';')
        .map(|s| Tape::new(s, &vars))
        .collect::<Run<Vec<_>>>()?;
    if b.iter().any(|v| !v.width().is_finite()) {
        return Err(domain());
    }
    Ok((vars, b, fs))
}
fn interpolate(b: I, t: f64) -> f64 {
    if t == 1. {
        b.hi
    } else {
        (b.lo + b.width() * t).clamp(b.lo, b.hi)
    }
}
pub(super) fn pareto(args: &[&str], a: &mut Answer) -> Run {
    let &[src, spec, n] = args else {
        return Err(syntax());
    };
    let (vars, b, fs) = model(src, spec)?;
    if fs.len() != 2 {
        return Err(syntax());
    }
    let n = size(n, 50000)?;
    let count = (n + 1)
        .checked_pow(b.len() as u32)
        .filter(|&k| k <= 100000)
        .ok_or_else(limit)?;
    let mut all = Vec::with_capacity(count);
    for mut k in 0..count {
        let x = b
            .iter()
            .map(|&v| {
                let i = k % (n + 1);
                k /= n + 1;
                interpolate(v, i as f64 / n as f64)
            })
            .collect::<Vec<_>>();
        let mut item = vec![fs[0].value(&x)?, fs[1].value(&x)?];
        item.extend(x);
        all.push(item);
    }
    // Normalize signed zero before total ordering so equivalent objectives tie.
    for row in &mut all {
        if row[0] == 0. {
            row[0] = 0.
        }
    }
    all.sort_by(|x, y| x[0].total_cmp(&y[0]).then(x[1].total_cmp(&y[1])));
    let mut best = f64::INFINITY;
    all.retain(|x| {
        if x[1] < best {
            best = x[1];
            true
        } else {
            false
        }
    });
    let len = all.len();
    a.variables = vars;
    rows(a, all, "İki amaç için örneklemde baskılanmayan noktalar")?;
    a.result = format!("{count} örnekte {len} Pareto noktası");
    a.evidence = Evidence::Sampled;
    Ok(())
}

use super::batch::dot;
use physics::Noise;
type Sample = (f64, Vec<f64>);
struct Search {
    b: Vec<I>,
    f: Tape,
    rng: Noise,
    left: usize,
    best: Sample,
}
impl Search {
    fn eval(&mut self, t: Vec<f64>) -> Run<Sample> {
        self.left = self.left.checked_sub(1).ok_or_else(limit)?;
        let x = self
            .b
            .iter()
            .zip(&t)
            .map(|(&b, &v)| interpolate(b, v))
            .collect::<Vec<_>>();
        let y = self.f.value(&x)?;
        if y < self.best.0 {
            self.best = (y, x)
        }
        Ok((y, t))
    }
    fn random(&mut self) -> Vec<f64> {
        self.b.iter().map(|_| self.rng.uniform()).collect()
    }
    // DE/rand/1/bin with a forced crossover component.
    fn de(&mut self) -> Run {
        let n = self.b.len();
        let m = (8 * n).max(12).min(self.left);
        let mut pop = vec![];
        for _ in 0..m {
            let x = self.random();
            pop.push(self.eval(x)?)
        }
        while self.left > 0 {
            for i in 0..m {
                let mut pool = (0..m).filter(|&j| j != i).collect::<Vec<_>>();
                let mut pick =
                    || pool.swap_remove((self.rng.uniform() * pool.len() as f64) as usize);
                let (p, q, r) = (pick(), pick(), pick());
                let forced = (self.rng.uniform() * n as f64) as usize;
                let mut trial = pop[i].1.clone();
                for (j, t) in trial.iter_mut().enumerate() {
                    if j == forced || self.rng.uniform() < 0.9 {
                        *t = (pop[p].1[j] + 0.75 * (pop[q].1[j] - pop[r].1[j])).clamp(0., 1.)
                    }
                }
                let candidate = self.eval(trial)?;
                if candidate.0 <= pop[i].0 {
                    pop[i] = candidate
                }
                if self.left == 0 {
                    break;
                }
            }
        }
        Ok(())
    }
    // Cholesky-whitened CMA-ES with rank-one and rank-mu updates.
    fn cma(&mut self) -> Run {
        let n = self.b.len();
        let d = n as f64;
        let lambda = 4 + (3. * d.ln()).floor() as usize;
        let mu = lambda / 2;
        let mut weights = (1..=mu)
            .map(|i| ((mu as f64 + 0.5) / i as f64).ln())
            .collect::<Vec<_>>();
        let sum = weights.iter().sum::<f64>();
        for w in &mut weights {
            *w /= sum
        }
        let eff = 1. / dot(&weights, &weights);
        let cc = (4. + eff / d) / (d + 4. + 2. * eff / d);
        let cs = (eff + 2.) / (d + eff + 5.);
        let c1 = 2. / ((d + 1.3).powi(2) + eff);
        let cm = (1. - c1).min(2. * (eff - 2. + 1. / eff) / ((d + 2.).powi(2) + eff));
        let damp = 1. + cs + 2. * (((eff - 1.) / (d + 1.)).sqrt() - 1.).max(0.);
        let chi = d.sqrt() * (1. - 1. / (4. * d) + 1. / (21. * d * d));
        let mut mean = vec![0.5; n];
        let mut sigma = 0.25;
        let mut cov = rm::Matrix::zeros(n, n);
        for (i, row) in cov.data.iter_mut().enumerate() {
            row[i] = 1.
        }
        let mut pc = vec![0.; n];
        let mut ps = pc.clone();
        let mut gen_no = 0;
        while self.left > 0 && sigma > 1e-14 {
            let l = cov.cholesky().map_err(|_| failed())?.data;
            let mut pop = vec![];
            for _ in 0..lambda.min(self.left) {
                let z = (0..n).map(|_| self.rng.normal()).collect::<Vec<_>>();
                let x = (0..n)
                    .map(|i| (mean[i] + sigma * dot(&l[i], &z)).clamp(0., 1.))
                    .collect();
                pop.push(self.eval(x)?);
            }
            if pop.len() < mu {
                break;
            }
            pop.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut y = vec![0.; n];
            let mut steps = vec![];
            for (&w, (_, x)) in weights.iter().zip(&pop) {
                let step = x
                    .iter()
                    .zip(&mean)
                    .map(|(x, m)| (x - m) / sigma)
                    .collect::<Vec<_>>();
                for i in 0..n {
                    y[i] += w * step[i]
                }
                steps.push(step)
            }
            let z = forward(&l, &y);
            for i in 0..n {
                mean[i] = (mean[i] + sigma * y[i]).clamp(0., 1.);
                ps[i] = (1. - cs) * ps[i] + (cs * (2. - cs) * eff).sqrt() * z[i];
            }
            gen_no += 1;
            let length = dot(&ps, &ps).sqrt();
            let h = if length / (1. - (1. - cs).powi(2 * gen_no)).sqrt()
                < (1.4 + 2. / (d + 1.)) * chi
            {
                1.
            } else {
                0.
            };
            for i in 0..n {
                pc[i] = (1. - cc) * pc[i] + h * (cc * (2. - cc) * eff).sqrt() * y[i]
            }
            for i in 0..n {
                for j in 0..=i {
                    let rank = weights
                        .iter()
                        .zip(&steps)
                        .map(|(w, s)| w * s[i] * s[j])
                        .sum::<f64>();
                    let v = (1. - c1 - cm + c1 * (1. - h) * cc * (2. - cc)) * cov.data[i][j]
                        + c1 * pc[i] * pc[j]
                        + cm * rank;
                    cov.data[i][j] = v;
                    cov.data[j][i] = v;
                }
            }
            sigma = (sigma * (cs / damp * (length / chi - 1.)).exp()).min(2.);
        }
        Ok(())
    }
}
fn forward(l: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let mut x = vec![];
    for (i, r) in l.iter().enumerate() {
        x.push((y[i] - dot(&r[..i], &x)) / r[i])
    }
    x
}

// Gaussian process, squared exponential kernel, lower confidence bound.
fn kernel(x: &[f64], y: &[f64]) -> f64 {
    (-8. * x.iter().zip(y).map(|(a, b)| (a - b).powi(2)).sum::<f64>()).exp()
}
impl Search {
    fn bayes(&mut self) -> Run {
        let mut data = vec![];
        let n = self.b.len();
        for _ in 0..(n + 2).min(self.left) {
            let x = self.random();
            data.push(self.eval(x)?)
        }
        while self.left > 0 {
            let k = data.len();
            let mut gram = rm::Matrix::zeros(k, k);
            for i in 0..k {
                gram.data[i][i] = 1. + 1e-9;
                for j in 0..i {
                    let v = kernel(&data[i].1, &data[j].1);
                    gram.data[i][j] = v;
                    gram.data[j][i] = v;
                }
            }
            let l = gram.cholesky().map_err(|_| failed())?.data;
            let mean = finite(data.iter().map(|r| r.0).sum::<f64>() / k as f64)?;
            let sd =
                finite((data.iter().map(|r| (r.0 - mean).powi(2)).sum::<f64>() / k as f64).sqrt())?
                    .max(1e-14);
            let y = data.iter().map(|r| (r.0 - mean) / sd).collect::<Vec<_>>();
            let w = forward(&l, &y);
            let center = &data.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1;
            let mut best = (f64::INFINITY, vec![]);
            for i in 0..192 {
                let mut x = self.random();
                if i >= 96 {
                    for j in 0..n {
                        x[j] =
                            (center[j] + self.rng.normal() * 0.5 / (k as f64).sqrt()).clamp(0., 1.)
                    }
                }
                let r = data
                    .iter()
                    .map(|sample| kernel(&sample.1, &x))
                    .collect::<Vec<_>>();
                let z = forward(&l, &r);
                let score = finite(dot(&z, &w) - 1.8 * (1. - dot(&z, &z)).max(0.).sqrt())?;
                if score < best.0 {
                    best = (score, x)
                }
            }
            data.push(self.eval(best.1)?)
        }
        Ok(())
    }
}
pub(super) fn heuristic(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[src, spec, budget, seed] = args else {
        return Err(syntax());
    };
    let (vars, b, mut fs) = model(src, spec)?;
    let left = size(budget, if op == "bayes" { 96 } else { 100000 })?;
    if fs.len() != 1 || left < 12 {
        return Err(syntax());
    }
    let mut s = Search {
        f: fs.remove(0),
        b,
        rng: Noise(seed.parse().map_err(|_| syntax())?),
        left,
        best: (f64::INFINITY, vec![]),
    };
    match op {
        "de" => s.de()?,
        "cmaes" => s.cma()?,
        "bayes" => s.bayes()?,
        _ => return Err(syntax()),
    }
    a.variables = vars;
    a.value = Some(s.best.0);
    rows(a, vec![s.best.1, vec![s.best.0]], op)?;
    a.step(format!("{} değerlendirme, tohum {seed}", left - s.left));
    a.result = format!("{} → {}", a.result, s.best.0);
    a.evidence = Evidence::Sampled;
    Ok(())
}
