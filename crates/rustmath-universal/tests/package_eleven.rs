use rustmath_universal::{Answer, Evidence, Status, numerics::*, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s}: {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved)
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8 * (1. + y.abs()), "{x} != {y}")
}
#[test]
fn gaussian() {
    let a = ok("numeric(complex,div,1,1,3,0,80)");
    assert_eq!(a.components[1][0], format!("0.{}", "3".repeat(80)));
    let z = BigComplex::parse("-1.005", "0.0000000000000000000000000000001").unwrap();
    assert_eq!(z.decimal(2)[0], "-1.01");
    assert_eq!(z.times(&z).quotient(&z), Some(z));
    bad("numeric(complex,div,1,2,0,0,8)");
}

#[test]
fn enclosure() {
    let a = ok("numeric(bounds,x^2+1/3,x:-2:1)");
    assert_eq!(a.evidence, Evidence::Certified);
    let r = &a.components[0];
    assert!(
        r[0].parse::<f64>().unwrap() <= 1. / 3. && r[1].parse::<f64>().unwrap() >= 4. + 1. / 3.
    );
    bad("numeric(bounds,1/x,x:-1:1)");
    bad("numeric(bounds,sqrt(x),x:-1:1)");
}
#[test]
fn derivatives() {
    for mode in ["forward", "reverse"] {
        let a = ok(&format!("numeric({mode},x*x*y+sin(y)/x+exp(x),x:2;y:0)"));
        let v = a.components[0]
            .iter()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<f64>>();
        close(v[0], 2f64.exp());
        close(v[1], 2f64.exp());
        close(v[2], 4.5);
    }
}

#[test]
fn sparse_solvers() {
    for solver in ["cg", "bicgstab"] {
        let a = ok(&format!("numeric({solver},2,0:0:4;0:1:1;1:0:1;1:1:3,6;7)"));
        close(a.components[0][0].parse().unwrap(), 1.);
        close(a.components[0][1].parse().unwrap(), 2.);
    }
    bad("numeric(cg,2,0:1:1;1:1:2,1;2)");
    let a = ok("numeric(bicgstab,2,0:0:2;0:1:1;1:1:1,4;2)");
    close(a.components[0][0].parse().unwrap(), 1.);
}
#[test]
fn ritz() {
    let a = ok("numeric(lanczos,2,0:0:2;0:1:1;1:0:1;1:1:2,2)");
    close(a.value.unwrap(), 3.);
    let m = Sparse::new(
        20000,
        (0..20000).map(|i| (i, i, if i == 5 { 12. } else { -50. })),
    )
    .unwrap();
    let (l, r) = m.lanczos(8).unwrap();
    close(l, 12.);
    assert!(r.residual < 1e-8);
}
#[test]
fn parallel_product() {
    let a = (0..103 * 17).map(|i| i as f64).collect::<Vec<_>>();
    let x = [1.; 17];
    let y = matvec(&a, &x, 4).unwrap();
    for (r, v) in a.chunks(17).zip(y) {
        close(r.iter().sum(), v)
    }
}

#[test]
fn gpu_product() {
    assert!(gpu_matvec(&[1.], &[]).is_err());
    if std::env::var_os("RUSTMATH_TEST_CUDA").is_none() {
        return;
    }
    let a = (0..1031 * 257)
        .map(|i| (i as f64).sin())
        .collect::<Vec<_>>();
    let x = (0..257).map(|i| (i as f64).cos()).collect::<Vec<_>>();
    let gpu = gpu_matvec(&a, &x).unwrap();
    for (v, w) in gpu.into_iter().zip(matvec(&a, &x, 2).unwrap()) {
        close(v, w)
    }
}

#[test]
fn conditioning() {
    let a = ok("numeric(stability,1;0;0;0.000000001,1;1)");
    close(a.components[1][0].parse().unwrap(), 1e9);
    assert!(a.components[1][2].parse::<f64>().unwrap() < 1e-14);
    bad("numeric(stability,1;2;2;4,1;1)");
}
