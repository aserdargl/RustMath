use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

fn row(s: &str, i: usize) -> Vec<f64> {
    ok(s).components[i]
        .iter()
        .map(|x| x.parse().unwrap())
        .collect()
}
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-6, "{x} vs {y}")
}

#[test]
fn bayes() {
    let s = "learn(bayes,1:0;0:1,2;4,0;0,1:0;0:1,1)";
    assert_eq!(row(s, 0).len(), 2);
    near(row(s, 0)[1], 2.);
    near(row(s, 1)[0], 0.5);
    bad("learn(bayes,1,2,0,-1,1)")
}
#[test]
fn sampling() {
    for (op, n) in [("hmc", 7), ("nuts", 5)] {
        let cmd = format!("learn({op},-(x^2+y^2)/2,x:0;y:0,0.25,{n},100,1200,42)");
        let a = ok(&cmd);
        assert_eq!(a.components.len(), 1200);
        for j in 0..2 {
            let x = a
                .components
                .iter()
                .map(|r| r[j].parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let mean = x.iter().sum::<f64>() / 1200.;
            let second = x.iter().map(|v| v * v).sum::<f64>() / 1200.;
            assert!(
                mean.abs() < 0.2 && (second - 1.).abs() < 0.25,
                "{op} {mean} {second}"
            );
        }
    }
    bad("learn(nuts,-x^2,x:1,-1,4,0,20,42)")
}
#[test]
fn gp() {
    let s = "learn(gp,0;1,1;3,0;1,1,1,0)";
    near(row(s, 1)[0], 3.);
    near(row(s, 0)[1], 0.);
    bad("learn(gp,0;0,1;2,0,1,1,0)")
}
#[test]
fn ensemble() {
    let s = "learn(forest,1;2;3;4;5;6,0;0;0;1;1;1,1;6,80,3,42)";
    assert!(row(s, 1)[0] > 0.9 && row(s, 0)[0] < 0.1);
    near(row("learn(boost,1;2;3;4,0;0;1;1,1;4,1,1,1)", 1)[0], 1.);
    bad("learn(boost,1;2,1;2,1,3,2,0)")
}
#[test]
fn unsupervised() {
    let a = ok("learn(kmeans,0;1;10;11,2,3)");
    assert_eq!(a.components[0][0], a.components[1][0]);
    assert_ne!(a.components[0][0], a.components[2][0]);
    near(row("learn(pca,1:1;2:2;3:3,1)", 0)[0], 2.);
    bad("learn(kmeans,0;0,2,1)")
}
#[test]
fn changes() {
    assert_eq!(row("learn(change,1;1;1;5;5;5,2,2)", 1), [3., 6., 5.]);
    near(row("learn(anomaly,1;2;3;4;50,3)", 4)[1], 1.);
    bad("learn(anomaly,1;1;1,2)")
}
#[test]
fn design() {
    // f(x,y) = x*y on a full-rank quadratic design
    near(
        row(
            "learn(surface,0:0;1:0;-1:0;0:1;0:-1;1:1,0;0;0;0;0;1,2:3)",
            1,
        )[0],
        6.,
    );
    assert_eq!(ok("learn(ccd,2,3)").components.len(), 11);
    near(row("learn(surface,-1;0;1,1;0;1,2)", 1)[0], 4.);
    bad("learn(surface,1;1;1,2;3;4,1)")
}
#[test]
fn selection() {
    let v = row("learn(cv,1;2;3;4;5;6,3;5;7;9;11;13,100;1;0,3,42)", 0);
    near(v[0], 0.);
    near(v[1], 0.);
    bad("learn(cv,1;2,1;2,-1,2,1)")
}
