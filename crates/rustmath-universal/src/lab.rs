//! Reference runner. Emits JSON, never writes into the checkout.
use rustmath_universal::{Answer, Request, Status, runtime::run_batch};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{
    collections::{BTreeMap, HashMap},
    time::Instant,
};

#[path = "lab/memory.rs"]
mod memory;
#[path = "lab/reference.rs"]
mod reference;
use reference::{Case, Counts};
use std::io::{BufRead, BufReader};
const BUILTIN: &str = include_str!("../tests/cases.jsonl");
fn main() {
    let mut args = std::env::args().skip(1).peekable();
    let large = args.next_if(|a| a == "--large").is_some();
    let custom = args.next();
    assert!(!large || custom.is_some(), "lab --large cases.jsonl [jobs]");
    let jobs = args
        .next()
        .map(|s| s.parse::<usize>().expect("jobs"))
        .unwrap_or(1)
        .clamp(1, 32);
    let start = Instant::now();
    let data: Box<dyn BufRead> = match &custom {
        Some(path) => Box::new(BufReader::new(
            std::fs::File::open(path).expect("Dosya okunamadı"),
        )),
        None => Box::new(BUILTIN.as_bytes()),
    };
    let cancel = rustmath_core::limits::Cancel::new();
    let mut lines = data.lines().enumerate();
    let mut durations = BTreeMap::<String, Vec<u128>>::new();
    let mut omitted = 0usize;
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
    loop {
        let batch: Vec<(usize, Case)> = lines
            .by_ref()
            .take(512)
            .map(|(i, line)| {
                (
                    i,
                    serde_json::from_str(&line.expect("read"))
                        .unwrap_or_else(|e| panic!("Satır {}: {e}", i + 1)),
                )
            })
            .collect();
        if batch.is_empty() {
            break;
        }
        let answers = run_batch(
            batch.iter().map(|(_, c)| c.request.clone()).collect(),
            jobs,
            Some(std::time::Duration::from_secs(10)),
            &cancel,
        );
        for ((i, c), (a, ns)) in batch.into_iter().zip(answers) {
            durations.entry(c.group.clone()).or_default().push(ns);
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
                if details.len() >= 1000 {
                    omitted += 1;
                    continue;
                }
                details.push(
                    json!({"case":i+1,"group":c.group,"request":c.request,"matched":ok,"answer":a}),
                );
            }
        }
    }
    let wall_ms = start.elapsed().as_millis();
    let heap = memory::PEAK.load(std::sync::atomic::Ordering::Relaxed);
    if large {
        for (key, count) in [
            ("algebra", 15000),
            ("integrals", 20000),
            ("calculus", 10000),
            ("differential", 10000),
            ("linear_algebra", 10000),
            ("optimization", 5000),
            ("statistics", 10000),
            ("special", 10000),
            ("engineering", 10000),
        ] {
            assert_eq!(groups.get(key).map(|g| g.total), Some(count), "{key}");
        }
        assert_eq!(total.total, 100000);
    }
    let mut group_latency = BTreeMap::new();
    for (group, mut v) in durations {
        v.sort_unstable();
        group_latency.insert(
            group,
            json!({"median":v[v.len()/2],"p95":v[(v.len()*95).div_ceil(100)-1]}),
        );
    }
    assert!(!times.is_empty());
    if custom.is_none() {
        assert_eq!(times.len(), 1000)
    }
    times.sort_unstable();
    let report = json!({"profile":if cfg!(debug_assertions){"debug"}else{"release"},
 "counts":total,"workers":jobs,"elapsed_ms":wall_ms,"peak_heap_bytes":heap,"engine_probe":large.then(probe),"group_latency_ns":group_latency,"omitted_details":omitted,"reference_match_pct":100.*total.matched as f64/total.total as f64,
 "groups":groups,"tasks":by_task,"statuses":by_status,"reasons":reasons,"evidence":evidence,"details":details,
 "time_ns":{"median":times[times.len()/2],"p95":times[(times.len()*95).div_ceil(100)-1],"max":max,"slowest":slowest}});
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
    if total.matched != total.total {
        std::process::exit(1)
    }
}

// Separate from corpus timing. The same workload is compiled cold and hot
// and both paths are compared with an independent scalar expression.
fn probe() -> serde_json::Value {
    use rustmath_universal::runtime::{Budget, Program};
    let e = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto("((x+2)*(2+x)+1)/(x^2+1)"))
        .unwrap();
    let xs: Vec<_> = (0..32768).map(|i| i as f64 / 1024. - 16.).collect();
    let execute = |count| {
        let started = Instant::now();
        let p = Program::compile(&e, "x", count, Budget::default()).unwrap();
        let compile_ns = started.elapsed().as_nanos();
        let stats = p.stats();
        let t = Instant::now();
        let ys = p
            .evaluate(&xs, &rustmath_core::limits::Cancel::new())
            .unwrap();
        let eval_ns = t.elapsed().as_nanos();
        for (&x, y) in xs.iter().zip(ys) {
            let z = x + 2.;
            assert_eq!(y, (z * z + 1.) / (x * x + 1.));
        }
        json!({"backend":format!("{:?}",stats.backend),"nodes":stats.nodes,"source_visits":stats.visits,
               "enodes":stats.enodes,"compile_ns":compile_ns,"eval_ns":eval_ns})
    };
    json!({"points":xs.len(),"cold":execute(1),"hot":execute(xs.len())})
}
