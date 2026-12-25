use rustmath_core::{self as rm, limits::Cancel};
use rustmath_universal::{Request, Status, run, runtime::*, solve};
fn expression(s: &str) -> rm::Expr {
    rm::mathlist_to_expr(&rm::parse_auto(s)).unwrap()
}
fn program(s: &str, n: usize) -> Program {
    Program::compile(&expression(s), "x", n, Budget::default()).unwrap()
}

#[test]
fn sharing_and_equality_extraction() {
    let p = program("((x+3)*1)*(3+x)+(x+3)^2", 1);
    assert!(p.stats().enodes > p.stats().nodes);
    assert_eq!(p.stats().nodes, 5);
    assert_eq!(
        p.evaluate(&[2., 2., -3.], &Cancel::new()),
        Ok(vec![50., 50., 0.])
    );
    let negzero = program("x*1", 1)
        .evaluate(&[0., -0.], &Cancel::new())
        .unwrap();
    assert!(negzero[0].is_sign_positive() && negzero[1].is_sign_negative());
    for s in ["x/x", "0*(1/x)", "(1/x)-(1/x)", "ln(x)"] {
        assert_eq!(
            program(s, 50000).evaluate(&[0.], &Cancel::new()),
            Err(Error::Domain)
        );
    }
}
#[test]
fn native_and_portable_match_core() {
    let cancel = Cancel::new();
    let xs: Vec<f64> = (-512..513).map(|i| i as f64 / 32.).collect();
    for s in [
        "(x+3)*(3+x)/(x^2+1)-7",
        "sqrt(x^2+1)+x",
        "sin(x)+exp(x)",
        "-(-x)",
    ] {
        let tree = expression(s);
        let cold = program(s, 1);
        let hot = program(s, 100_000);
        assert_eq!(cold.stats().backend, Backend::Dag);
        if cfg!(all(feature = "native-jit", target_arch = "x86_64")) && s.contains("x^2") {
            assert_eq!(hot.stats().backend, Backend::Native)
        }
        let values = hot.evaluate(&xs, &cancel).unwrap();
        assert_eq!(values, cold.evaluate(&xs, &cancel).unwrap());
        for (&x, v) in xs.iter().zip(values) {
            let expected =
                rm::eval(&tree, &std::collections::HashMap::from([("x".into(), x)])).unwrap();
            assert!(
                (v - expected).abs() <= 1e-13 * (1. + expected.abs()),
                "{s} {x} {v}"
            );
        }
    }
}
#[test]
fn budgets_and_cancellation() {
    let tree = expression("(x+1)^2");
    for b in [
        Budget {
            max_nodes: 2,
            ..Default::default()
        },
        Budget {
            max_bytes: 256,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            Program::compile(&tree, "x", 10, b),
            Err(Error::Budget)
        ));
    }
    let p = Program::compile(
        &tree,
        "x",
        10,
        Budget {
            max_ops: 12,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(p.evaluate(&[2.; 10], &Cancel::new()).is_ok());
    assert_eq!(
        p.evaluate(&[1., 2., 3.], &Cancel::new()),
        Err(Error::Budget)
    );
    let c = Cancel::new();
    c.cancel();
    assert_eq!(p.evaluate(&[2.], &c), Err(Error::Cancelled));
    assert!(matches!(
        Program::compile(&expression("x+y"), "x", 2, Budget::default()),
        Err(Error::Unsupported)
    ));
}
#[test]
fn parallel_order_and_isolation() {
    let qs: Vec<_> = [
        "x^2=4",
        "1/3",
        "diff(x^3,x)",
        "integrate(sqrt(x+exp(x)),x,0,1)",
        "sqrt(-1)",
    ]
    .into_iter()
    .map(|s| Request {
        input: s.to_owned(),
        ..Default::default()
    })
    .collect();
    for ((a, _), q) in run_batch(qs.clone(), 3, None, &Cancel::new())
        .into_iter()
        .zip(qs.clone())
    {
        assert_eq!(
            serde_json::to_value(a).unwrap(),
            serde_json::to_value(run(q)).unwrap()
        );
    }
    let c = Cancel::new();
    c.cancel();
    assert!(
        run_batch(qs, 3, None, &c)
            .iter()
            .all(|(a, _)| a.status != Status::Solved)
    );
    assert_eq!(
        solve(r"matrix(\det\begin{pmatrix}1&2\\2&4\end{pmatrix})").status,
        Status::Solved
    );
}

#[test]
fn monotone_grids_and_domain_failures() {
    let p = program("1/(x-2)+sqrt(x+3)", 100_000);
    let c = Cancel::new();
    assert_eq!(p.evaluate(&[1., 2., 3.], &c), Err(Error::Domain));
    assert_eq!(p.evaluate(&[-4., 0.], &c), Err(Error::Domain));
    let xs = [0., 1., 3., 4.];
    let ys = p.evaluate(&xs, &c).unwrap();
    for (&x, y) in xs.iter().zip(ys) {
        assert_eq!(y, 1. / (x - 2.) + (x + 3.).sqrt());
    }
    assert_eq!(
        program("2+3", 100_000).evaluate(&xs, &c).unwrap(),
        vec![5.; 4]
    );
}

#[test]
fn expensive_integral_keeps_independent_check() {
    let a = solve("integrate(exp(sin(x))+exp(cos(x))+sin(x+1)+cos(x+2)+sin(x+3)+cos(x+4),x,0,1)");
    assert_eq!(a.status, Status::Solved, "{a:?}");
    assert!((a.value.unwrap() - 3.6232455186885284).abs() < 1e-10);
}
