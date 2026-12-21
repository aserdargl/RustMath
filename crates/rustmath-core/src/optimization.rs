//! Smooth local minimization using full or limited-memory inverse Hessian updates.
//! Optional box constraints use projection and a feasible Armijo line search.
use crate::{differentiate, eval, mathlist_to_expr, parse_auto, validate_formula};
use serde::Serialize;
use std::collections::{HashMap, VecDeque};

#[derive(Clone, Copy, Debug)]
pub enum Method {
    Bfgs,
    Lbfgs(usize),
}
#[derive(Clone, Debug)]
pub struct OptimizeOptions {
    pub method: Method,
    pub max_iterations: usize,
    pub gradient_tolerance: f64,
    /// One inclusive interval per dimension. Empty means unconstrained.
    pub bounds: Vec<(f64, f64)>,
}
impl Default for OptimizeOptions {
    fn default() -> Self {
        Self {
            method: Method::Lbfgs(10),
            max_iterations: 500,
            gradient_tolerance: 1e-8,
            bounds: Vec::new(),
        }
    }
}
#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
pub enum StopReason {
    ProjectedGradient,
    IterationLimit,
    LineSearchFailed,
}
#[derive(Clone, Debug, Serialize)]
pub struct Minimum {
    pub x: Vec<f64>,
    pub value: f64,
    pub projected_gradient_norm: f64,
    pub iterations: usize,
    pub evaluations: usize,
    pub reason: StopReason,
}
impl Minimum {
    pub fn converged(&self) -> bool {
        self.reason == StopReason::ProjectedGradient
    }
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn axpy(x: &mut [f64], alpha: f64, y: &[f64]) {
    for (a, b) in x.iter_mut().zip(y) {
        *a += alpha * b;
    }
}
fn diff(x: &[f64], y: &[f64]) -> Vec<f64> {
    x.iter().zip(y).map(|(a, b)| a - b).collect()
}
struct Pair {
    s: Vec<f64>,
    y: Vec<f64>,
    rho: f64,
}
enum Inverse {
    Dense(Vec<Vec<f64>>),
    Limited(usize, VecDeque<Pair>),
}
impl Inverse {
    fn apply(&self, g: &[f64]) -> Vec<f64> {
        match self {
            Self::Dense(h) => h.iter().map(|row| dot(row, g)).collect(),
            Self::Limited(_, pairs) => {
                let mut v = g.to_vec();
                let mut weights = Vec::with_capacity(pairs.len());
                for pair in pairs.iter().rev() {
                    let a = pair.rho * dot(&pair.s, &v);
                    axpy(&mut v, -a, &pair.y);
                    weights.push(a);
                }
                if let Some(last) = pairs.back() {
                    let scale = dot(&last.s, &last.y) / dot(&last.y, &last.y);
                    for a in &mut v {
                        *a *= scale;
                    }
                }
                for (pair, a) in pairs.iter().zip(weights.into_iter().rev()) {
                    let b = pair.rho * dot(&pair.y, &v);
                    axpy(&mut v, a - b, &pair.s);
                }
                v
            }
        }
    }
    fn update(&mut self, s: Vec<f64>, y: Vec<f64>) {
        let sy = dot(&s, &y);
        if !sy.is_finite()
            || sy <= 1e-12 * dot(&s, &s).sqrt() * dot(&y, &y).sqrt()
            || !sy.recip().is_finite()
        {
            // A nonpositive curvature pair invalidates local scaling. Restart
            // instead of repeating stale short steps in a curved valley.
            if let Self::Limited(_, pairs) = self {
                pairs.clear();
            }
            return;
        }
        let rho = 1. / sy;
        match self {
            Self::Dense(h) => {
                let hy: Vec<_> = h.iter().map(|row| dot(row, &y)).collect();
                let scale = rho * (1. + rho * dot(&y, &hy));
                for (i, row) in h.iter_mut().enumerate() {
                    for (j, hij) in row.iter_mut().enumerate() {
                        *hij += scale * s[i] * s[j] - rho * (s[i] * hy[j] + hy[i] * s[j]);
                    }
                }
            }
            Self::Limited(cap, pairs) => {
                if pairs.len() == *cap {
                    pairs.pop_front();
                }
                pairs.push_back(Pair { s, y, rho });
            }
        }
    }
}

/// The callback returns a scalar cost and its analytic gradient. Invalid trial
/// points can return Err and will be retried with a shorter step.
pub fn minimize<F>(mut f: F, initial: &[f64], options: &OptimizeOptions) -> Result<Minimum, String>
where
    F: FnMut(&[f64]) -> Result<(f64, Vec<f64>), String>,
{
    let n = initial.len();
    if n == 0
        || !initial.iter().all(|v| v.is_finite())
        || !options.gradient_tolerance.is_finite()
        || options.gradient_tolerance <= 0.
    {
        return Err("Başlangıç noktası veya tolerans geçersiz".into());
    }
    let bounds = if options.bounds.is_empty() {
        vec![(f64::NEG_INFINITY, f64::INFINITY); n]
    } else {
        options.bounds.clone()
    };
    if bounds.len() != n
        || bounds.iter().any(|&(l, h)| {
            l.is_nan() || h.is_nan() || l > h || l == f64::INFINITY || h == f64::NEG_INFINITY
        })
    {
        return Err("Değişken sınırları geçersiz".into());
    }
    let mut h = match options.method {
        Method::Bfgs if n > 4096 => return Err("Büyük problemler için L-BFGS seçin".into()),
        Method::Bfgs => Inverse::Dense(
            (0..n)
                .map(|i| {
                    let mut row = vec![0.; n];
                    row[i] = 1.;
                    row
                })
                .collect(),
        ),
        Method::Lbfgs(0) => return Err("L-BFGS bellek uzunluğu sıfır olamaz".into()),
        Method::Lbfgs(k) => Inverse::Limited(k, VecDeque::new()),
    };
    let project = |x: &[f64]| {
        x.iter()
            .zip(&bounds)
            .map(|(&a, &(l, u))| a.clamp(l, u))
            .collect::<Vec<_>>()
    };
    let mut x = project(initial);
    let (mut cost, mut g) = f(&x)?;
    let valid =
        |v: f64, d: &[f64]| v.is_finite() && d.len() == n && d.iter().all(|a| a.is_finite());
    if !valid(cost, &g) {
        return Err("Geçersiz amaç değeri veya gradyan".into());
    }
    let mut evaluations = 1;
    for iterations in 0..=options.max_iterations {
        let free = |i: usize, d: f64| {
            if (x[i] <= bounds[i].0 && d < 0.) || (x[i] >= bounds[i].1 && d > 0.) {
                0.
            } else {
                d
            }
        };
        let descent: Vec<_> = g.iter().enumerate().map(|(i, &a)| free(i, -a)).collect();
        let norm = descent.iter().map(|a| a.abs()).fold(0., f64::max);
        let stop = |reason, evaluations| Minimum {
            x: x.clone(),
            value: cost,
            iterations,
            evaluations,
            projected_gradient_norm: norm,
            reason,
        };
        if norm <= options.gradient_tolerance {
            return Ok(stop(StopReason::ProjectedGradient, evaluations));
        }
        if iterations == options.max_iterations {
            return Ok(stop(StopReason::IterationLimit, evaluations));
        }
        let mut dir = h.apply(&descent);
        for (i, d) in dir.iter_mut().enumerate() {
            *d = free(i, *d);
        }
        let mut accepted = None;
        for direction in [&dir, &descent] {
            let slope = dot(direction, &g);
            if !slope.is_finite() || slope >= 0. {
                continue;
            }
            let mut step = 1.;
            for _ in 0..48 {
                let mut trial = x.clone();
                axpy(&mut trial, step, direction);
                let trial = project(&trial);
                let s = diff(&trial, &x);
                let change = dot(&s, &g);
                if change < 0. && trial.iter().all(|a| a.is_finite()) {
                    evaluations += 1;
                    if let Ok((v, d)) = f(&trial) {
                        if d.len() != n {
                            return Err("Gradyan boyutu değişti".into());
                        }
                        // At machine precision the Armijo decrease can be smaller
                        // than a single representable step in the objective.
                        // Accept a tied cost only when stationarity improves.
                        let roundoff = 8.0 * f64::EPSILON * cost.abs();
                        let tiny = change.abs() <= roundoff;
                        let improved = if tiny {
                            v <= cost + roundoff && dot(&d, &d) < dot(&g, &g)
                        } else {
                            v <= cost + 1e-4 * change
                        };
                        if valid(v, &d) && improved {
                            accepted = Some((trial, v, d, s));
                            break;
                        }
                    }
                }
                step *= 0.5;
            }
            if accepted.is_some() || dir == descent {
                break;
            }
        }
        let Some((trial, v, d, s)) = accepted else {
            return Ok(stop(StopReason::LineSearchFailed, evaluations));
        };
        h.update(s, diff(&d, &g));
        x = trial;
        cost = v;
        g = d;
    }
    unreachable!()
}

/// Parse once and differentiate once per variable, then reuse the resulting trees.
pub fn minimize_formula(
    source: &str,
    names: &[String],
    initial: &[f64],
    options: &OptimizeOptions,
) -> Result<Minimum, String> {
    scaled_formula(source, names, initial, options, &vec![1.; initial.len()])
}
pub(crate) fn scaled_formula(
    source: &str,
    names: &[String],
    initial: &[f64],
    options: &OptimizeOptions,
    s: &[f64],
) -> Result<Minimum, String> {
    validate_formula(source)?;
    let e = mathlist_to_expr(&parse_auto(source))?;
    let mut env: HashMap<_, _> = names.iter().cloned().zip(initial.iter().copied()).collect();
    if names.len() != initial.len()
        || env.len() != names.len()
        || names
            .iter()
            .any(|v| matches!(v.as_str(), "" | "pi" | "π" | "e"))
    {
        return Err("Değişken adları ve başlangıç değerleri uyuşmuyor".into());
    }
    let grad = names
        .iter()
        .map(|v| differentiate(&e, v))
        .collect::<Result<Vec<_>, _>>()?;
    minimize(
        |x| {
            for ((v, &a), scale) in names.iter().zip(x).zip(s) {
                *env.get_mut(v).unwrap() = a * scale;
            }
            Ok((
                eval(&e, &env)?,
                grad.iter()
                    .zip(s)
                    .map(|(d, scale)| eval(d, &env).map(|v| v * scale))
                    .collect::<Result<Vec<_>, _>>()?,
            ))
        },
        &initial
            .iter()
            .zip(s)
            .map(|(a, b)| a / b)
            .collect::<Vec<_>>(),
        &crate::search::normalize(options, s),
    )
}
