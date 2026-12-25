use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

use rustmath_core::Matrix;
use rustmath_universal::numerics::*;
fn near(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-8, "{x} != {y}")
}
fn tri(n: usize) -> Sparse {
    let mut a = vec![];
    for i in 0..n {
        a.push((i, i, 3.));
        if i > 0 {
            a.push((i, i - 1, -1.));
            a.push((i - 1, i, -1.))
        }
    }
    Sparse::new(n, a).unwrap()
}
#[test]
fn blocked() {
    let a = ok("numeric(blocked,1;2;3|4;5;6,1;2|3;4|5;6,2,2)");
    assert_eq!(a.components[1], ["49", "64"]);
    bad("numeric(blocked,1;2,1;2,2,1)");
    let a = Matrix::identity(33);
    assert_eq!(blocked_mul(&a, &a, 7, 3).unwrap().data, a.data)
}
#[test]
fn direct() {
    let a = ok("numeric(lu,2,0:1:1;1:0:2;1:1:3,2;8)");
    assert_eq!(a.components[0], ["1", "2"]);
    bad("numeric(cholesky,2,0:0:-1;1:1:1,1;1)");
    let m = tri(12);
    for f in [m.cholesky().unwrap(), m.lu().unwrap()] {
        assert!(f.nnz() <= 36);
        for v in [2., 3.] {
            let rhs = m.parallel_mv(&[v; 12], 1).unwrap();
            for x in f.solve(&rhs).unwrap() {
                near(x, v)
            }
        }
    }
}
#[test]
fn krylov() {
    let a = ok("numeric(minres,2,0:1:1;1:0:1,2;1)");
    near(a.components[0][0].parse().unwrap(), 1.);
    bad("numeric(minres,2,0:1:1,1;1)");
    let m = tri(50);
    assert!(
        m.gmres(&[1.; 50], 1e-10, 100, 5, Preconditioner::None)
            .unwrap()
            .residual
            < 1e-8
    );
    assert!(m.minres(&[1.; 50], 1e-10, 100).unwrap().residual < 1e-8)
}
#[test]
fn precondition() {
    let a = tri(100);
    for p in [
        Preconditioner::Ilu0,
        Preconditioner::Icc0,
        Preconditioner::Amg,
    ] {
        assert!(a.gmres(&[1.; 100], 1e-10, 40, 8, p).unwrap().residual < 1e-8)
    }
    ok("numeric(gmres,2,0:0:4;1:1:2;1:0:1,4;5,2,ilu)");
}
#[test]
fn eigen() {
    let a = tri(8);
    let d = a.arnoldi(&[1., 0., 0., 0., 0., 0., 0., 0.], 4).unwrap();
    for j in 0..4 {
        for (i, v) in a.parallel_mv(&d.q[j], 1).unwrap().iter().enumerate() {
            near(*v, (0..d.q.len()).map(|k| d.q[k][i] * d.h[k][j]).sum())
        }
    }
    let (x, r) = a.restarted_lanczos(5, 32, 1e-10).unwrap();
    near(x, 3. + 2. * (std::f64::consts::PI / 9.).cos());
    assert!(r.residual < 1e-8 && r.iterations > 5);
    ok("numeric(restart,2,0:0:1;1:1:2,2,3)");
    ok("numeric(arnoldi,2,0:1:1;1:0:1,1;0,2)");
}
#[test]
fn generalized() {
    let a = ok("numeric(geigen,3;1|1;3,2;1|1;2)");
    near(a.components[0][0].parse().unwrap(), 4. / 3.);
    near(a.components[1][0].parse().unwrap(), 2.);
    bad("numeric(geigen,1;0|0;2,1;0|0;-1)");
}
#[test]
fn lowrank() {
    assert_eq!(ok("numeric(rsvd,0;0|0;0,1,1,2)").estimated_error, Some(0.));
    let a = ok("numeric(rsvd,1;2;3|2;4;6,1,1,13)");
    near(a.estimated_error.unwrap(), 0.);
    let mut m = Matrix::identity(24);
    m.data[0][0] = 20.;
    let f = randomized_svd(&m, 1, 4, 1).unwrap();
    near(f.singular[0], 20.);
    near(f.error, 23f64.sqrt())
}
#[test]
fn parallel() {
    let a = tri(50000);
    let x = vec![1.; 50000];
    let y = a.parallel_mv(&x, 4).unwrap();
    assert_eq!(y, a.parallel_mv(&x, 1).unwrap());
    near(y[1], 1.);
    assert!(a.parallel_mv(&x, 0).is_none());
    ok("numeric(spmv,2,0:1:1;1:0:1,1;2,2)");
}
