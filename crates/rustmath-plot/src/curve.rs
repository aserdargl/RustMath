use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use rustmath_core::cas::{coalesce_known_aliases, eval, mathlist_to_expr, Expr};
use rustmath_core::interval::{eval_interval, Interval};
use rustmath_core::parser::parse_auto;

/// Kind of detected curve discontinuity for CarbonPlot & native 2D plotters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiscontinuityKind {
    /// Finite step jump (e.g. Heaviside `H(x)`, `sgn(x)`, multi-branch `cases`).
    Jump,
    /// Vertical asymptote / pole (e.g. `1/x`, `tan(x)`).
    Asymptote,
    /// Isolated undefined point (removable singularity / domain boundary).
    Hole,
}

/// Pinpointed discontinuity coordinate and one-sided limits so plotters can draw crisp breaks
/// and optional open/closed step markers (`○` / `●`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PlotDiscontinuity {
    pub x: f64,
    pub y_left: Option<f64>,
    pub y_right: Option<f64>,
    pub kind: DiscontinuityKind,
}

/// Complete sampled curve payload designed to feed Rust's CarbonPlot (or any native/Qt plotter)
/// directly without Python per-point loops.
#[derive(Debug, Clone, Serialize)]
pub struct PlotCurveData {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub id: Option<String>,
    pub var_name: String,
    /// Flat X array with `NaN` separators at discontinuities/asymptotes (zero-copy friendly for CarbonPlot/NumPy).
    pub xs: Vec<f64>,
    /// Flat Y array aligned with `xs` (`NaN` at breaks).
    pub ys: Vec<f64>,
    /// Pre-split continuous polyline segments `[[[x, y], ...], ...]`.
    pub segments: Vec<Vec<[f64; 2]>>,
    /// Detected step jumps, vertical asymptotes, and domain holes.
    pub discontinuities: Vec<PlotDiscontinuity>,
    /// Approximate roots (`f(x) = 0`) found within `[x_min, x_max]` via bisection on continuous spans.
    pub roots: Vec<f64>,
    /// Approximate local minima/maxima `[x, y]` within `[x_min, x_max]`.
    pub extrema: Vec<[f64; 2]>,
    /// Robust suggested viewport bounds (resistant to vertical asymptote blow-ups).
    pub y_min: f64,
    pub y_max: f64,
    pub sample_count: usize,
}

/// Request entry for sampling multiple curves in a single Rust batch call.
#[derive(Debug, Clone, Deserialize)]
pub struct BatchPlotRequest {
    #[serde(default)]
    pub id: Option<String>,
    pub text: String,
    #[serde(default = "default_var")]
    pub var_name: String,
    pub x_min: f64,
    pub x_max: f64,
    #[serde(default = "default_samples")]
    pub num_samples: usize,
    #[serde(default)]
    pub vars: HashMap<String, f64>,
    #[serde(default)]
    pub aliases: Vec<String>,
}

/// Larger values would overflow the span arithmetic; the viewport clips long before this.
const VALUE_LIMIT: f64 = 1e300;

fn default_var() -> String {
    String::from("x")
}

fn default_samples() -> usize {
    600
}

/// Compiled mathematical expression ready for sub-millisecond pan/zoom sampling in CarbonPlot.
#[derive(Debug, Clone)]
pub struct PlotSampler {
    expr: Expr,
    var_name: String,
    base_vars: HashMap<String, f64>,
}

impl PlotSampler {
    /// Parse & compile a LaTeX or Datenburg formula once for fast repeated sampling.
    pub fn compile(
        text: &str,
        var_name: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        let trimmed = text.trim();
        if trimmed.is_empty() {
            return Err("Boş ifade çizilemez".into());
        }
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        let raw_ast = parse_auto(trimmed);
        let ast = coalesce_known_aliases(&raw_ast, aliases);
        let parsed = mathlist_to_expr(&ast)?;

        let sampler = Self::from_expression(parsed, var_name, vars);
        rustmath_core::evaluation_scope::check_variable_binding(sampler.var_name())?;
        Ok(sampler)
    }

    /// Sample a computed expression without printing and parsing it again.
    pub fn from_expression(parsed: Expr, var_name: &str, vars: HashMap<String, f64>) -> Self {
        let mut chosen_var = var_name.trim().to_string();
        let expr = match parsed {
            Expr::Equation(lhs, rhs) => {
                match *lhs {
                    Expr::Var(_) => *rhs,
                    Expr::Call(_, arg) => {
                        if chosen_var.is_empty()
                            && let Expr::Var(v) = *arg {
                                chosen_var = v;
                            }
                        *rhs
                    }
                    Expr::CallMulti(_, ref args) if args.len() == 1 => {
                        if chosen_var.is_empty()
                            && let Expr::Var(ref v) = args[0] {
                                chosen_var = v.clone();
                            }
                        *rhs
                    }
                    // Handle LaTeX `f(x) = ...`, `H(x) = ...`, `g(t) = ...` parsed as `Mul(Var(fn), Var(arg))`
                    Expr::Mul(box_fn, box_arg)
                        if matches!(*box_fn, Expr::Var(_)) && matches!(*box_arg, Expr::Var(_)) =>
                    {
                        if chosen_var.is_empty()
                            && let Expr::Var(v) = *box_arg {
                                chosen_var = v;
                            }
                        *rhs
                    }
                    other => Expr::Sub(Box::new(other), rhs),
                }
            }
            other => other,
        };

        if chosen_var.is_empty() {
            chosen_var = String::from("x");
        }

        let mut vars = vars;
        vars.retain(|name, _| rustmath_core::evaluation_scope::check_variable_binding(name).is_ok());
        Self { expr, var_name: chosen_var, base_vars: vars }
    }

    pub fn var_name(&self) -> &str {
        &self.var_name
    }

    pub fn set_var(&mut self, name: impl Into<String>, value: f64) {
        let name = name.into();
        if rustmath_core::evaluation_scope::check_variable_binding(&name).is_ok() {
            self.base_vars.insert(name, value);
        }
    }

    /// Evaluate the compiled expression at a single point `x`.
    #[inline]
    pub fn eval_at(&self, x: f64) -> Option<f64> {
        let mut env = self.base_vars.clone();
        crate::bind(&mut env, &self.var_name, x);
        eval(&self.expr, &env).ok().filter(|v| v.is_finite())
    }

    /// Sample `[x_min, x_max]` with automatic jump/asymptote splitting, root finding, and robust Y bounds.
    pub fn sample(&self, x_min: f64, x_max: f64, num_samples: usize) -> PlotCurveData {
        let (x0_range, x1_range) = if x_min < x_max {
            (x_min, x_max)
        } else {
            // Limits given in reverse describe the same range.
            (x_max, if x_min > x_max { x_min } else { x_min + 1.0 })
        };
        let n = num_samples.clamp(16, 50_000);
        let dx = (x1_range - x0_range) / (n - 1) as f64;

        let mut env = self.base_vars.clone();
        let mut raw_x = Vec::with_capacity(n);
        let mut raw_y = Vec::with_capacity(n);
        let mut finite_ys = Vec::with_capacity(n);

        for i in 0..n {
            let x = x0_range + dx * i as f64;
            crate::bind(&mut env, &self.var_name, x);
            let y = eval(&self.expr, &env).ok().filter(|v| v.abs() < VALUE_LIMIT);
            raw_x.push(x);
            raw_y.push(y);
            if let Some(yv) = y {
                finite_ys.push(yv);
            }
        }

        // Compute robust vertical scale via 5th–95th percentiles so poles like `1/x` don't flatten the view
        let (y_min, y_max, robust_span) = compute_robust_y_bounds(&mut finite_ys);
        let clip_limit = (y_max - y_min).max(1.0) * 18.0 + y_min.abs().max(y_max.abs());
        let jump_detect_dy = (robust_span * 0.28).max(0.35);

        let mut segments: Vec<Vec<[f64; 2]>> = Vec::new();
        let mut current: Vec<[f64; 2]> = Vec::new();
        let mut discontinuities: Vec<PlotDiscontinuity> = Vec::new();
        let mut roots: Vec<f64> = Vec::new();
        let mut extrema: Vec<[f64; 2]> = Vec::new();

        let eval_fast = |env: &mut HashMap<String, f64>, x: f64| -> Option<f64> {
            crate::bind(env, &self.var_name, x);
            eval(&self.expr, env).ok().filter(|v| v.abs() < VALUE_LIMIT)
        };

        let mut iv_env: HashMap<String, Interval> = self
            .base_vars
            .iter()
            .filter_map(|(k, &v)| Interval::around(v).map(|iv| (k.clone(), iv)))
            .collect();

        for i in 0..n {
            let x = raw_x[i];
            let y_opt = raw_y[i].filter(|v| v.abs() <= clip_limit);

            if i == 0 {
                if let Some(y) = y_opt {
                    current.push([x, y]);
                }
                continue;
            }

            let prev_x = raw_x[i - 1];
            let prev_y_opt = raw_y[i - 1].filter(|v| v.abs() <= clip_limit);

            match (prev_y_opt, y_opt) {
                (Some(py), Some(cy)) => {
                    let dy = (cy - py).abs();
                    let interval_pole = if py * cy < 0.0 || dy > jump_detect_dy {
                        if let Some(iv) = Interval::new(prev_x, x) {
                            crate::bind(&mut iv_env, &self.var_name, iv);
                            eval_interval(&self.expr, &iv_env).is_none()
                        } else {
                            false
                        }
                    } else {
                        false
                    };
                    // A step stands out from its neighbours even when it is small on the plot.
                    let step = |a: Option<f64>, b: f64| a.map_or(0.0, |a| (a - b).abs());
                    let local = step(i.checked_sub(2).and_then(|k| raw_y[k]), py)
                        .max(step(raw_y.get(i + 1).copied().flatten(), cy));
                    let stands_out = dy > 3.0 * local + 1e-9 * robust_span;
                    let suspected = dy > jump_detect_dy || interval_pole || stands_out;
                    let mut broke = false;

                    if suspected {
                        // Bisect [prev_x, x] to distinguish a real jump/asymptote from a steep smooth curve
                        if let Some(disc) =
                            refine_discontinuity(&self.expr, &self.var_name, &mut env, prev_x, x, py, cy, robust_span)
                        {
                            match disc.kind {
                                DiscontinuityKind::Jump => {
                                    if let Some(yl) = disc.y_left
                                        && yl.abs() <= clip_limit {
                                            current.push([disc.x, yl]);
                                        }
                                    if !current.is_empty() {
                                        segments.push(std::mem::take(&mut current));
                                    }
                                    if let Some(yr) = disc.y_right
                                        && yr.abs() <= clip_limit {
                                            current.push([disc.x, yr]);
                                        }
                                    current.push([x, cy]);
                                }
                                DiscontinuityKind::Asymptote | DiscontinuityKind::Hole => {
                                    if !current.is_empty() {
                                        segments.push(std::mem::take(&mut current));
                                    }
                                    current.push([x, cy]);
                                }
                            }
                            discontinuities.push(disc);
                            broke = true;
                        }
                    }

                    if !broke {
                        // Sign-change root refinement on continuous spans
                        if py == 0.0 && cy != 0.0 {
                            push_unique_root(&mut roots, prev_x, dx);
                        } else if ((py < 0.0 && cy > 0.0) || (py > 0.0 && cy < 0.0))
                            && let Some(rx) = bisect_root(&mut env, prev_x, x, py, &eval_fast) {
                                push_unique_root(&mut roots, rx, dx * 0.5);
                            }
                        current.push([x, cy]);
                    }
                }
                (Some(py), None) => {
                    if let Some(disc) = probe_boundary(&mut env, prev_x, x, Some(py), None, &eval_fast) {
                        discontinuities.push(disc);
                    }
                    if !current.is_empty() {
                        segments.push(std::mem::take(&mut current));
                    }
                }
                (None, Some(cy)) => {
                    if let Some(disc) = probe_boundary(&mut env, prev_x, x, None, Some(cy), &eval_fast) {
                        discontinuities.push(disc);
                    }
                    current.push([x, cy]);
                }
                (None, None) => {}
            }
        }

        if !current.is_empty() {
            segments.push(current);
        }

        // Detect local extrema across continuous segments
        for seg in &segments {
            if seg.len() < 3 {
                continue;
            }
            for w in seg.windows(3) {
                let (y0, y1, y2) = (w[0][1], w[1][1], w[2][1]);
                if ((y1 > y0 && y1 > y2) || (y1 < y0 && y1 < y2))
                    && extrema.len() < 32 {
                        extrema.push(w[1]);
                    }
            }
        }

        // Build flat NaN-delimited arrays for CarbonPlot / NumPy zero-overhead consumption
        let total_pts: usize = segments.iter().map(|s| s.len() + 1).sum();
        let mut xs = Vec::with_capacity(total_pts);
        let mut ys = Vec::with_capacity(total_pts);
        for (idx, seg) in segments.iter().enumerate() {
            if idx > 0 {
                xs.push(f64::NAN);
                ys.push(f64::NAN);
            }
            for &[px, py] in seg {
                xs.push(px);
                ys.push(py);
            }
        }

        let sample_count = xs.len();
        PlotCurveData {
            id: None,
            var_name: self.var_name.clone(),
            xs,
            ys,
            segments,
            discontinuities,
            roots,
            extrema,
            y_min,
            y_max,
            sample_count,
        }
    }
}

/// One-shot convenience wrapper: compile & sample a curve in a single call.
pub fn sample_plot_curve(
    text: &str,
    var_name: &str,
    x_min: f64,
    x_max: f64,
    num_samples: usize,
    vars: HashMap<String, f64>,
    aliases: &[String],
) -> Result<PlotCurveData, String> {
    let sampler = PlotSampler::compile(text, var_name, vars, aliases)?;
    Ok(sampler.sample(x_min, x_max, num_samples))
}

/// Sample a batch of curves in one Rust pass (ideal for multi-curve CarbonPlot refreshes).
pub fn sample_plot_curves_batch(requests: &[BatchPlotRequest]) -> Vec<Result<PlotCurveData, String>> {
    requests
        .iter()
        .map(|req| {
            let sampler =
                PlotSampler::compile(&req.text, &req.var_name, req.vars.clone(), &req.aliases)?;
            let mut data = sampler.sample(req.x_min, req.x_max, req.num_samples);
            data.id = req.id.clone();
            Ok(data)
        })
        .collect()
}

fn compute_robust_y_bounds(finite_ys: &mut [f64]) -> (f64, f64, f64) {
    if finite_ys.is_empty() {
        return (-5.0, 5.0, 10.0);
    }
    finite_ys.sort_by(|a, b| a.total_cmp(b));
    let len = finite_ys.len();
    let lo_idx = (len as f64 * 0.03) as usize;
    let hi_idx = ((len as f64 * 0.97) as usize).min(len - 1);
    let mut y_min = finite_ys[lo_idx];
    let mut y_max = finite_ys[hi_idx];

    // If full range is well-behaved (no extreme outliers), include exact global min/max
    let full_min = finite_ys[0];
    let full_max = finite_ys[len - 1];
    let core_span = (y_max - y_min).max(1e-6);
    if (y_min - full_min) <= core_span * 1.5 {
        y_min = full_min;
    }
    if (full_max - y_max) <= core_span * 1.5 {
        y_max = full_max;
    }

    if (y_max - y_min).abs() < 1e-9 {
        y_min -= 1.0;
        y_max += 1.0;
    }
    let span = (y_max - y_min).max(1e-6);
    (y_min, y_max, span)
}

#[allow(clippy::too_many_arguments)]
fn refine_discontinuity(
    expr: &Expr,
    var_name: &str,
    env: &mut HashMap<String, f64>,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    robust_span: f64,
) -> Option<PlotDiscontinuity> {
    let mut a = x0;
    let mut b = x1;
    let mut ya = y0;
    let mut yb = y1;

    for _ in 0..40 {
        let mid = 0.5 * (a + b);
        if mid <= a || mid >= b {
            break;
        }
        env.insert(var_name.to_string(), mid);
        let ym_opt = eval(expr, env).ok().filter(|v| v.abs() < VALUE_LIMIT);
        match ym_opt {
            None => {
                // Pole / hole sits right around mid
                return Some(PlotDiscontinuity {
                    x: mid,
                    y_left: Some(ya),
                    y_right: Some(yb),
                    kind: if ya.abs().max(yb.abs()) > robust_span * 4.0 {
                        DiscontinuityKind::Asymptote
                    } else {
                        DiscontinuityKind::Hole
                    },
                });
            }
            Some(ym) => {
                let dl = (ym - ya).abs();
                let dr = (yb - ym).abs();
                if dl >= dr {
                    b = mid;
                    yb = ym;
                } else {
                    a = mid;
                    ya = ym;
                }
            }
        }
    }

    let final_dy = (yb - ya).abs();
    let max_mag = ya.abs().max(yb.abs());
    let x_mid = 0.5 * (a + b);

    // A continuous curve closes the gap as the interval narrows by up to 2^40; a jump keeps it.
    if max_mag > robust_span * 15.0 && (ya * yb < 0.0 || max_mag > 1e4) {
        return Some(PlotDiscontinuity {
            x: x_mid,
            y_left: Some(ya),
            y_right: Some(yb),
            kind: DiscontinuityKind::Asymptote,
        });
    }
    if final_dy > 0.25 * (y1 - y0).abs() && final_dy > 1e-9 * robust_span {
        return Some(PlotDiscontinuity {
            x: x_mid,
            y_left: Some(ya),
            y_right: Some(yb),
            kind: DiscontinuityKind::Jump,
        });
    }
    None
}

fn probe_boundary<F>(
    env: &mut HashMap<String, f64>,
    x0: f64,
    x1: f64,
    y0: Option<f64>,
    y1: Option<f64>,
    eval_fast: &F,
) -> Option<PlotDiscontinuity>
where
    F: Fn(&mut HashMap<String, f64>, f64) -> Option<f64>,
{
    let mid = 0.5 * (x0 + x1);
    let ym = eval_fast(env, mid);
    if ym.is_none() {
        let mag = y0.unwrap_or(0.0).abs().max(y1.unwrap_or(0.0).abs());
        Some(PlotDiscontinuity {
            x: mid,
            y_left: y0,
            y_right: y1,
            kind: if mag > 50.0 {
                DiscontinuityKind::Asymptote
            } else {
                DiscontinuityKind::Hole
            },
        })
    } else {
        None
    }
}

fn bisect_root<F>(
    env: &mut HashMap<String, f64>,
    mut a: f64,
    mut b: f64,
    mut ya: f64,
    eval_fast: &F,
) -> Option<f64>
where
    F: Fn(&mut HashMap<String, f64>, f64) -> Option<f64>,
{
    for _ in 0..20 {
        let mid = 0.5 * (a + b);
        let ym = eval_fast(env, mid)?;
        if ym.abs() < 1e-12 {
            return Some(mid);
        }
        if (ya < 0.0 && ym < 0.0) || (ya > 0.0 && ym > 0.0) {
            a = mid;
            ya = ym;
        } else {
            b = mid;
        }
    }
    Some(0.5 * (a + b))
}

fn push_unique_root(roots: &mut Vec<f64>, x: f64, tol: f64) {
    if roots.len() >= 64 {
        return;
    }
    if roots.iter().all(|&r| (r - x).abs() > tol.max(1e-6)) {
        roots.push(x);
    }
}
