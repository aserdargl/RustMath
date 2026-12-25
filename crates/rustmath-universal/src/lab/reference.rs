use super::*;
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Case {
    pub(super) group: String,
    pub(super) request: Request,
    status: Option<Status>,
    value: Option<f64>,
    exact: Option<String>,
    roots: Option<Vec<[f64; 2]>>,
    samples: Option<Vec<[f64; 2]>>,
    differences: Option<Vec<[f64; 2]>>,
}
fn close(x: f64, y: f64) -> bool {
    x.is_finite() && y.is_finite() && (x - y).abs() <= 1e-8 * (1. + y.abs())
}
impl Case {
    pub(super) fn matches(&self, a: &Answer) -> bool {
        if a.status != self.status.unwrap_or(Status::Solved) {
            return false;
        }
        if self.exact.as_ref().is_some_and(|s| s != &a.result) {
            return false;
        }
        if let Some(y) = self.value {
            return a.value.is_some_and(|x| close(x, y));
        }
        if let Some(roots) = &self.roots {
            let mut remaining = a.roots.clone();
            for [re, im] in roots {
                let Some(i) = remaining
                    .iter()
                    .position(|z| close(z.re, *re) && close(z.im, *im))
                else {
                    return false;
                };
                remaining.swap_remove(i);
            }
            return remaining.is_empty();
        }
        if let Some(samples) = self.samples.as_ref().or(self.differences.as_ref()) {
            let Some(expr) = a.expression.as_ref() else {
                return false;
            };
            let mut offset = None;
            for &[x, y] in samples {
                let Ok(actual) =
                    rustmath_core::eval(expr, &HashMap::from([(a.variable.clone(), x)]))
                else {
                    return false;
                };
                let constant = if self.differences.is_some() {
                    *offset.get_or_insert(actual - y)
                } else {
                    0.
                };
                if !close(actual - constant, y) {
                    return false;
                }
            }
            return samples.len() >= 2;
        }
        self.status.is_some() || self.exact.is_some()
    }
}
#[derive(Default, Serialize)]
pub(super) struct Counts {
    pub(super) total: usize,
    pub(super) matched: usize,
    wrong: usize,
    unresolved: usize,
    partial: usize,
    solved: usize,
    elapsed_us: u128,
}
impl Counts {
    pub(super) fn record(&mut self, status: Status, matched: bool, elapsed: u128) {
        self.total += 1;
        self.elapsed_us += elapsed;
        if status == Status::Partial {
            self.partial += 1
        }
        if matches!(status, Status::Solved | Status::NoSolution) {
            self.solved += 1
        }
        if matched {
            self.matched += 1
        } else if matches!(status, Status::Solved | Status::NoSolution) {
            self.wrong += 1
        } else {
            self.unresolved += 1
        }
    }
}
