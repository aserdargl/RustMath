use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn row(a: &Answer, i: usize) -> Vec<f64> {
    a.components[i].iter().map(|v| v.parse().unwrap()).collect()
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved)
}
fn near(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} != {y}")
}
#[test]
fn posterior() {
    let a = ok("science(beta,1,1,7,8)");
    near(row(&a, 0)[2], 0.8, 1e-12);
    let s = "science(mcmc,-(x-2)^2/2,0,1.5,500,12000,17)";
    let a = ok(s);
    assert_eq!(a.components, ok(s).components);
    near(row(&a, 0)[0], 2., 0.1);
    near(row(&a, 0)[1], 1., 0.12);
    bad("science(beta,1,1,9,8)");
}

#[test]
fn time_series() {
    let q = ok(
        "science(arima,-1.5746277921887004;-0.5392768216320484;1.42503000478969;-0.008348336444064254;0.03551745136516979;-0.0919777711027646;0.029912415029612276;-0.048232179413876974;0.8592416027570832;1.5017888054372908,1,0,0,3)",
    );
    assert_eq!(row(&q, 0).len(), 3);
    let a = ok("science(arima,1;3;5;7;9;11;13,0,1,0,2)");
    assert_eq!(row(&a, 0), [15., 17.]);
    let a = ok("science(arima,0;1;1.5;1.75;1.875;1.9375;1.96875,1,0,0,1)");
    near(row(&a, 0)[0], 1.984375, 1e-6);
    let a = ok("science(kalman,2;?;4,0,1,0,1)");
    near(row(&a, 2)[1], 2., 1e-12);
    assert_eq!(row(&a, 1)[3], 0.);
    bad("science(kalman,1;2,0,1,-1,1)");
}

#[test]
fn principal_components() {
    let a = ok("science(pca,1:2;2:4;3:6)");
    assert_eq!(row(&a, 0), [2., 4.]);
    near(row(&a, 1)[0], 5., 1e-10);
    near(row(&a, 1)[1], 1., 1e-10);
    bad("science(pca,1:1;1:1)");
}
#[test]
fn censored() {
    let a = ok("science(survival,2:1;1:0;1:1;3:1)");
    assert_eq!(row(&a, 0)[1..5], [4., 1., 1., 0.75]);
    near(row(&a, 1)[4], 0.375, 1e-12);
    assert_eq!(row(&a, 2)[4], 0.);
    bad("science(survival,1:2)");
}
#[test]
fn design() {
    let s = "science(doe,ccd,3,2,47)";
    let a = ok(s);
    assert_eq!(a.components.len(), 16);
    assert_eq!(a.components, ok(s).components);
    let b = ok("science(doe,factorial,4,0,13)");
    assert_eq!(
        b.components
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        16
    );
}
#[test]
fn sampling() {
    let a = ok("science(lhs,x+y,x:0:1;y:0:1,64,1)");
    for j in 0..2 {
        assert_eq!(
            (1..=64)
                .map(|i| (64. * row(&a, i)[j]) as usize)
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            64
        )
    }
    near(a.value.unwrap(), 1., 0.016);
    let b = ok("science(mc,x^2,x:0:1,3000,13)");
    near(b.value.unwrap(), 1. / 3., 0.02);
}

#[test]
fn fitting() {
    let a = ok("science(ridge,0;1;2;3,1;3;5;7,0)");
    near(row(&a, 0)[1], 2., 1e-9);
    let a = ok("science(ridge,0;1;2;3,1;3;5;7,5)");
    near(row(&a, 0)[1], 1., 1e-9);
    let a = ok("science(fit,a*exp(b*x),0;1;2;3,2;4;8;16,a:1;b:0.4)");
    near(row(&a, 0)[0], 2., 1e-5);
    near(row(&a, 0)[1], 2f64.ln(), 1e-5);
}
#[test]
fn uncertainty() {
    let a = ok("science(delta,x*y,x:2;y:3,1:0.5;0.5:4)");
    assert_eq!(row(&a, 1), [3., 2.]);
    near(row(&a, 0)[2], 31., 1e-10);
    bad("science(delta,x+y,x:1;y:1,1:2;2:1)");
    bad("science(delta,x+y,x:1;y:1,1:1;0:1)");
    let a = ok("science(delta,x-y,x:1;y:1,1:1;1:1)");
    near(row(&a, 0)[2], 0., 1e-14);
}
