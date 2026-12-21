//! Reproducible bounded search with optional local refinement.
use crate::{
    Minimum, OptimizeOptions,
    constrained::{self, ConstrainedMinimum},
};
use serde::Serialize;

pub(crate) fn scales(
    initial: &[f64],
    o: &OptimizeOptions,
    enabled: bool,
) -> Result<Vec<f64>, String> {
    if initial.is_empty()
        || initial.iter().any(|x| !x.is_finite())
        || (!o.bounds.is_empty() && o.bounds.len() != initial.len())
    {
        return Err("Invalid initial point or bounds".into());
    }
    Ok(initial
        .iter()
        .enumerate()
        .map(|(i, x)| {
            if !enabled {
                return 1.;
            }
            if let Some(&(a, b)) = o.bounds.get(i) {
                let w = b - a;
                if w.is_finite() && w > 0. {
                    return w;
                }
            }
            x.abs().max(1.)
        })
        .collect())
}
pub(crate) fn normalize(o: &OptimizeOptions, s: &[f64]) -> OptimizeOptions {
    OptimizeOptions {
        bounds: o
            .bounds
            .iter()
            .zip(s)
            .map(|((a, b), v)| (a / v, b / v))
            .collect(),
        ..o.clone()
    }
}

#[derive(Debug, Serialize)]
#[serde(untagged)]
pub enum Outcome {
    Free(Minimum),
    Constrained(ConstrainedMinimum),
}
impl Outcome {
    pub fn converged(&self) -> bool {
        match self {
            Self::Free(m) => m.converged(),
            Self::Constrained(m) => m.converged(),
        }
    }
    pub fn value(&self) -> f64 {
        match self {
            Self::Free(m) => m.value,
            Self::Constrained(m) => m.value,
        }
    }
}
#[derive(Debug, Serialize)]
pub struct Report {
    pub best: usize,
    pub trials: Vec<Result<Outcome, String>>,
    pub variable_scales: Vec<Vec<f64>>,
    pub converged_range: Option<(f64, f64)>,
}
impl Report {
    pub fn minimum(&self) -> &Outcome {
        self.trials[self.best].as_ref().unwrap()
    }
}

/// Evaluate independent starts in input order. Prefer converged candidates.
/// The spread of converged values measures sensitivity to the starting point.
pub fn multi_start(
    source: &str,
    names: &[String],
    starts: &[Vec<f64>],
    constraints: &[String],
    o: &OptimizeOptions,
    scale: bool,
    workers: usize,
) -> Result<Report, String> {
    if starts.is_empty() || workers == 0 || starts.iter().any(|x| x.len() != names.len()) {
        return Err("Invalid starts or worker count".into());
    }
    let factors = starts
        .iter()
        .map(|x| scales(x, o, scale))
        .collect::<Result<Vec<_>, _>>()?;
    let run = |i: usize| -> Result<Outcome, String> {
        let x = &starts[i];
        if !constraints.is_empty() {
            let solve = if scale {
                constrained::minimize_scaled
            } else {
                constrained::minimize_constrained
            };
            return solve(source, names, x, constraints, o).map(Outcome::Constrained);
        }
        let s = &factors[i];
        let mut m = crate::optimization::scaled_formula(source, names, x, o, s)?;
        for (a, b) in m.x.iter_mut().zip(s) {
            *a *= b
        }
        Ok(Outcome::Free(m))
    };
    let n = starts.len();
    let count = workers
        .min(n)
        .min(std::thread::available_parallelism().map_or(1, usize::from));
    let trials: Vec<_> = if count <= 1 || cfg!(target_arch = "wasm32") {
        (0..n).map(run).collect()
    } else {
        let jobs = (0..n).collect::<Vec<_>>();
        std::thread::scope(|scope| {
            let handles = jobs
                .chunks(n.div_ceil(count))
                .map(|chunk| {
                    scope.spawn(move || chunk.iter().copied().map(run).collect::<Vec<_>>())
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .flat_map(|h| h.join().unwrap())
                .collect()
        })
    };
    let mut range: Option<(f64, f64)> = None;
    let best = trials
        .iter()
        .enumerate()
        .filter_map(|(i, r)| r.as_ref().ok().map(|m| (i, m)))
        .min_by(|(_, a), (_, b)| {
            b.converged()
                .cmp(&a.converged())
                .then(a.value().total_cmp(&b.value()))
        })
        .ok_or_else(|| trials[0].as_ref().unwrap_err().clone())?
        .0;
    for m in trials.iter().flatten().filter(|m| m.converged()) {
        let v = m.value();
        range = Some(range.map_or((v, v), |(a, b)| (a.min(v), b.max(v))))
    }
    Ok(Report {
        best,
        trials,
        variable_scales: factors,
        converged_range: range,
    })
}
struct Random(u64);
impl Random {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / 9007199254740992.
    }
    fn index(&mut self, n: usize) -> usize {
        (self.unit() * n as f64) as usize
    }
}
pub fn sample(bounds: &[(f64, f64)], count: usize, seed: u64) -> Result<Vec<Vec<f64>>, String> {
    if bounds.is_empty()
        || bounds.iter().any(|&(a, b)| a > b || !(b - a).is_finite())
        || count == 0
        || count.saturating_mul(bounds.len()) > 10_000_000
    {
        return Err("Finite bounds and a valid population are required".into());
    }
    let mut rng = Random(seed);
    Ok((0..count)
        .map(|_| {
            bounds
                .iter()
                .map(|&(a, b)| a + (b - a) * rng.unit())
                .collect()
        })
        .collect())
}
#[derive(Debug, Serialize)]
pub struct Evolution {
    pub x: Vec<f64>,
    pub value: f64,
    pub evaluations: usize,
    pub history: Vec<f64>,
}
/// DE/rand/1/bin. History records the incumbent after each generation.
pub fn differential_evolution(
    f: impl Fn(&[f64]) -> f64,
    bounds: &[(f64, f64)],
    size: usize,
    generations: usize,
    seed: u64,
) -> Result<Evolution, String> {
    if size < 4 || generations > 1_000_000 {
        return Err("Invalid DE budget".into());
    }
    let mut pop = sample(bounds, size, seed)?;
    let mut rng = Random(seed ^ 0x9e3779b97f4a7c15);
    let cost = |x: &Vec<f64>| {
        let y = f(x);
        if y.is_finite() { y } else { f64::INFINITY }
    };
    let mut values: Vec<_> = pop.iter().map(cost).collect();
    let mut history = Vec::new();
    for _ in 0..generations {
        let old = pop.clone();
        for i in 0..size {
            let mut pick = |excluded: &[usize]| loop {
                let j = rng.index(size);
                if !excluded.contains(&j) {
                    break j;
                }
            };
            let a = pick(&[i]);
            let b = pick(&[i, a]);
            let c = pick(&[i, a, b]);
            let forced = rng.index(bounds.len());
            let mut trial = old[i].clone();
            for (j, &(lo, hi)) in bounds.iter().enumerate() {
                if j == forced || rng.unit() < 0.9 {
                    trial[j] = (old[a][j] + 0.8 * (old[b][j] - old[c][j])).clamp(lo, hi)
                }
            }
            let v = cost(&trial);
            if v <= values[i] {
                pop[i] = trial;
                values[i] = v
            }
        }
        history.push(values.iter().copied().fold(f64::INFINITY, f64::min));
    }
    let (i, &value) = values
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.total_cmp(b.1))
        .unwrap();
    if !value.is_finite() {
        return Err("No finite candidate".into());
    }
    Ok(Evolution {
        x: pop.swap_remove(i),
        value,
        evaluations: size * (1 + generations),
        history,
    })
}
