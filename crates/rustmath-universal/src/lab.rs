//! Reference runner. Emits JSON, never writes into the checkout.
use rustmath_universal::{Answer, Request, Status, run};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{
    collections::{BTreeMap, HashMap},
    time::Instant,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Case {
    group: String,
    request: Request,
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
    fn matches(&self, a: &Answer) -> bool {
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
struct Counts {
    total: usize,
    matched: usize,
    wrong: usize,
    unresolved: usize,
    partial: usize,
    solved: usize,
    elapsed_us: u128,
}
impl Counts {
    fn record(&mut self, status: Status, matched: bool, elapsed: u128) {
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
const BUILTIN: &str = include_str!("../tests/cases.jsonl");
fn main() {
    let custom = std::env::args().nth(1);
    let data = custom
        .as_ref()
        .map(|s| std::fs::read_to_string(s).expect("Dosya okunamadı"));
    let mut total = Counts::default();
    let mut groups = BTreeMap::<String, Counts>::new();
    let mut reasons = BTreeMap::<String, usize>::new();
    let mut by_status = BTreeMap::<String, usize>::new();
    let mut by_task = BTreeMap::<String, Counts>::new();
    let mut evidence = BTreeMap::<String, usize>::new();
    let mut details = vec![];
    let mut times = vec![];
    let mut slowest = String::new();
    let mut max = 0;
    for (i, line) in data.as_deref().unwrap_or(BUILTIN).lines().enumerate() {
        let c: Case = serde_json::from_str(line).unwrap_or_else(|e| panic!("Satır {}: {e}", i + 1));
        let request = c.request.clone();
        let t = Instant::now();
        let a = run(request);
        let ns = t.elapsed().as_nanos();
        if ns > max {
            max = ns;
            slowest = c.request.input.clone()
        }
        times.push(ns);
        let ok = c.matches(&a);
        total.record(a.status, ok, ns / 1000);
        *by_status.entry(format!("{:?}", a.status)).or_default() += 1;
        by_task
            .entry(format!("{:?}", a.task))
            .or_default()
            .record(a.status, ok, ns / 1000);
        groups
            .entry(c.group.clone())
            .or_default()
            .record(a.status, ok, ns / 1000);
        *evidence.entry(format!("{:?}", a.evidence)).or_default() += 1;
        if let Some(r) = a.reason {
            *reasons.entry(format!("{r:?}")).or_default() += 1;
        }
        if !ok || a.reason.is_some() {
            details.push(
                json!({"case":i+1,"group":c.group,"request":c.request,"matched":ok,"answer":a}),
            );
        }
    }
    assert!(!times.is_empty());
    if custom.is_none() {
        assert_eq!(times.len(), 1000)
    }
    times.sort_unstable();
    let report = json!({"profile":if cfg!(debug_assertions){"debug"}else{"release"},
 "counts":total,"reference_match_pct":100.*total.matched as f64/total.total as f64,
 "groups":groups,"tasks":by_task,"statuses":by_status,"reasons":reasons,"evidence":evidence,"details":details,
 "time_ns":{"median":times[times.len()/2],"p95":times[(times.len()*95).div_ceil(100)-1],"max":max,"slowest":slowest}});
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
    if total.matched != total.total {
        std::process::exit(1)
    }
}
