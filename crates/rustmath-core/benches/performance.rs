//! Stable Rust benchmark. Timings include allocations and destruction of results.
use rustmath_core::*;
use std::{
    collections::HashMap,
    hint::black_box,
    time::{Duration, Instant},
};

fn measure<T>(name: &str, mut task: impl FnMut() -> T) {
    let run = |count: u64, task: &mut dyn FnMut() -> T| {
        let start = Instant::now();
        for _ in 0..count {
            black_box(task());
        }
        start.elapsed()
    };
    let mut count = 1;
    while run(count, &mut task) < Duration::from_millis(15) {
        count *= 2;
    }
    let mut samples: Vec<_> = (0..21)
        .map(|_| run(count, &mut task).as_nanos() as f64 / count as f64)
        .collect();
    samples.sort_by(f64::total_cmp);
    println!(
        "{name},{count},{:.1},{:.1},{:.1}",
        samples[0], samples[10], samples[19]
    );
}

fn main() {
    println!("operation,iterations_per_sample,min_ns,median_ns,p95_ns");
    let formula = "sin(x)+x^2/3";
    let tree = mathlist_to_expr(&parse_auto(formula)).unwrap();
    let vars = HashMap::from([("x".to_owned(), 1.5)]);
    let points: Vec<_> = (0..1000).map(|i| i as f64 / 100.).collect();
    let batch = eval_batch(&tree, "x", &points, &vars);
    assert!(batch.iter().all(Result::is_ok));
    measure("parse", || {
        mathlist_to_expr(&parse_auto(black_box(formula))).unwrap()
    });
    measure("eval", || eval(black_box(&tree), black_box(&vars)).unwrap());
    measure("batch_1000", || {
        eval_batch(black_box(&tree), "x", &points, &vars)
    });
    measure("derivative", || {
        differentiate(black_box(&tree), "x").unwrap()
    });
    measure("lean_generate_derivative", || {
        symbolic_proof(black_box(formula), "x", SymbolicOperation::Derivative).unwrap()
    });
    let poly = mathlist_to_expr(&parse_auto("(x+y+1)^6")).unwrap();
    measure("expand", || expand(black_box(&poly)));
    for p in [50, 100, 500] {
        measure(&format!("sqrt2_{p}"), || {
            evaluate_decimal(black_box("sqrt(2)"), &Default::default(), p).unwrap()
        });
        measure(&format!("sin1_{p}"), || {
            evaluate_decimal(black_box("sin(1)"), &Default::default(), p).unwrap()
        });
    }
    for (label, method) in [("bfgs", Method::Bfgs), ("lbfgs", Method::Lbfgs(8))] {
        let opts = OptimizeOptions {
            method,
            ..Default::default()
        };
        let solve = || {
            minimize(
                |v| {
                    let (x, y) = (v[0], v[1]);
                    let t = y - x * x;
                    Ok((
                        (1. - x).powi(2) + 100. * t * t,
                        vec![2. * (x - 1.) - 400. * x * t, 200. * t],
                    ))
                },
                black_box(&[-1.2, 1.]),
                &opts,
            )
            .unwrap()
        };
        let r = solve();
        assert!(r.converged() && r.value < 1e-14);
        measure(&format!("rosenbrock_{label}"), solve);
    }
}
