use rustmath_core::{
    cas::{Expr, mathlist_to_expr},
    linalg::Matrix,
    parse_auto,
};
use rustmath_engineering::{
    differential::Geometry,
    geometry::*,
    graph::*,
    programming::{ComparisonOp::*, Domain::*, OptimizationDirection::*, SolutionStatus, solve},
    sparse::Csr,
    tensor::*,
};
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} vs {b}");
}
fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap()
}

#[test]
fn sparse_assembly_product_and_cg() {
    let a = Csr::assemble(
        2,
        2,
        [(0, 0, 2.), (1, 1, 3.), (0, 1, 1.), (1, 0, 1.), (0, 0, 2.)],
    )
    .unwrap();
    assert_eq!(a.storage().nnz(), 4);
    let result = a.solve_cg(&[6., 7.], 1e-12, 2).unwrap();
    near(result.x[0], 1.);
    near(result.x[1], 2.);
    assert!(result.residual_norm < 1e-12);
    assert!(a.solve_cg(&[6., 7.], 1e-12, 1).is_err());
    let b =
        Csr::from_dense(&Matrix::new(vec![vec![1., 2., 0.], vec![0., 1., 3.]]).unwrap()).unwrap();
    let gram = b.multiply(&b.transpose()).unwrap();
    assert_eq!(gram.apply(&[1., 2.]).unwrap(), [9., 22.]);
}
#[test]
fn sparse_large_diagonal_and_bad_inputs() {
    let n = 20_000;
    let a = Csr::assemble(n, n, (0..n).map(|i| (i, i, 2.))).unwrap();
    let result = a.solve_cg(&vec![4.; n], 1e-10, 3).unwrap();
    assert_eq!(result.iterations, 1);
    assert_eq!(result.x[n - 1], 2.);
    assert!(Csr::assemble(2, 2, [(2, 1, 1.)]).is_err());
    assert!(
        Csr::assemble(2, 2, [(1, 0, 1.)])
            .unwrap()
            .solve_cg(&[1., 2.], 1e-8, 5)
            .is_err()
    );
    assert!(
        Csr::assemble(1, 1, [(0, 0, -1.)])
            .unwrap()
            .solve_cg(&[1.], 1e-8, 5)
            .is_err()
    );
}
#[test]
fn continuous_and_integer_optima_differ() {
    let a = Csr::assemble(1, 2, [(0, 0, 2.), (0, 1, 3.)]).unwrap();
    let lp = solve(
        Maximize,
        &[3., 4.],
        &[Continuous(0., f64::INFINITY); 2],
        &a,
        &[(Le, 5.)],
    )
    .unwrap();
    near(lp.objective, 7.5);
    let mip = solve(
        Maximize,
        &[3., 4.],
        &[Integer(0, 5), Binary],
        &a,
        &[(Le, 5.)],
    )
    .unwrap();
    assert_eq!(mip.status, SolutionStatus::Optimal);
    near(mip.objective, 7.);
    let integer = solve(
        Maximize,
        &[5., 4.],
        &[Integer(0, 5), Binary],
        &a,
        &[(Le, 5.)],
    )
    .unwrap();
    assert_eq!(integer.objective, 10.);
    assert_eq!(integer.values, [2., 0.]);
    near(mip.values[0], 1.);
    near(mip.values[1], 1.);
    let mixed = solve(
        Minimize,
        &[1., 1.],
        &[Continuous(0., 3.), Binary],
        &a,
        &[(Ge, 4.)],
    )
    .unwrap();
    near(mixed.objective, 1.5);
}
#[test]
fn infeasible_and_unbounded() {
    let a = Csr::assemble(1, 1, [(0, 0, 1.)]).unwrap();
    use rustmath_engineering::programming::Error;
    assert_eq!(
        solve(Minimize, &[1.], &[Binary], &a, &[(Eq, 0.5)]).unwrap_err(),
        Error::Infeasible
    );
    assert_eq!(
        solve(
            Maximize,
            &[1.],
            &[Continuous(0., f64::INFINITY)],
            &a,
            &[(Ge, 1.)]
        )
        .unwrap_err(),
        Error::Unbounded
    );
    assert!(solve(Maximize, &[1.], &[Continuous(1., 0.)], &a, &[(Ge, 1.)]).is_err());
}
#[test]
fn tensor_contraction_and_index_order() {
    let v = Tensor::from_shape_vec(IxDyn(&[2]), vec![1., 2.]).unwrap();
    let m = contract(&v, &v, &[]).unwrap();
    near(trace(&m, 0, 1).unwrap()[IxDyn(&[])], 5.);
    near(
        contract(&m, &m, &[(0, 1), (1, 0)]).unwrap()[IxDyn(&[])],
        25.,
    );
    let t = contract(&m, &v, &[]).unwrap();
    let map = Matrix::new(vec![vec![2., 3.]]).unwrap();
    let transformed = transform_axis(&t, 1, &map).unwrap();
    assert_eq!(transformed.shape(), [2, 1, 2]);
    near(transformed[[1, 0, 1]], 32.);
    assert!(contract(&m, &m, &[(0, 1), (0, 0)]).is_err());
    assert!(trace(&m, 1, 1).is_err());
}
#[test]
fn polar_plane() {
    let g = [vec![expr("1"), expr("0")], vec![expr("0"), expr("r^2")]];
    let geo = Geometry::at(&["r", "t"], &g, &[2., 0.]).unwrap();
    near(geo.christoffel[[0, 1, 1]], -2.);
    near(geo.christoffel[[1, 0, 1]], 0.5);
    near(geo.scalar, 0.);
    let d = geo.covariant_derivative(&[expr("r"), expr("0")]).unwrap();
    near(d.data[0][0], 1.);
    near(d.data[1][1], 1.);
    assert!(Geometry::at(&["r", "t"], &g, &[0., 1.]).is_err());
}
#[test]
fn sphere_and_hyperbolic_curvature() {
    for (g22, r) in [("sin(t)^2", 2.), ("exp(2*t)", -2.)] {
        let g = [vec![expr("1"), expr("0")], vec![expr("0"), expr(g22)]];
        let geo = Geometry::at(&["t", "p"], &g, &[0.7, 0.1]).unwrap();
        near(geo.scalar, r);
        near(geo.ricci[[0, 0]], r / 2.);
        near(geo.riemann[[0, 1, 0, 1]], r / 2. * geo.metric.data[1][1]);
    }
}
#[test]
fn planar_interior_and_hull() {
    let pts = [[0., 0.], [1., 0.], [1., 1.], [0., 1.], [0.5, 0.5]];
    let m = delaunay(&pts).unwrap();
    near(m.area, 1.);
    assert_eq!(m.triangles.len(), 4);
    assert_eq!(m.hull.len(), 4);
    assert!(!m.hull.contains(&4));
    assert!(m.triangles.iter().all(|t| t.contains(&4)));
    assert!(delaunay(&[[0., 0.], [1., 1.], [2., 2.]]).is_err());
    assert!(delaunay(&[pts[0], pts[1], pts[2], pts[0]]).is_err());
}
#[test]
fn translated_cube_volume() {
    let mut pts: Vec<_> = (0..8)
        .map(|i| {
            [
                10. + (i & 1) as f64,
                20. + ((i >> 1) & 1) as f64,
                30. + ((i >> 2) & 1) as f64,
            ]
        })
        .collect();
    assert!(convex_hull_3d(&pts[..4]).is_err());
    pts.push([10.5, 20.5, 30.5]);
    let h = convex_hull_3d(&pts).unwrap();
    near(h.volume, 1.);
    near(h.area, 6.);
    assert_eq!(h.vertices.len(), 8);
}
#[test]
fn weighted_network() {
    let edges = [(0, 1, 1.), (1, 2, 1.), (0, 2, 5.), (2, 3, 1.)];
    let g = Network::new(5, &edges).unwrap();
    assert_eq!(g.components(), 2);
    assert_eq!(g.shortest_path(0, 3).unwrap(), Some((3., vec![0, 1, 2, 3])));
    assert!(g.shortest_path(0, 4).unwrap().is_none());
    assert_eq!(g.matching().len(), 2);
    near(g.spanning_forest().iter().map(|e| e.2).sum(), 3.);
    let colors = g.coloring();
    for (i, j, _) in edges {
        assert_ne!(colors[i], colors[j])
    }
    assert_eq!(g.laplacian().unwrap().apply(&[1.; 5]).unwrap(), [0.; 5]);
    assert!(Network::new(2, &[(0, 1, -1.)]).is_err());
}
#[test]
fn flow_and_cut() {
    let (value, flows) = max_flow(
        4,
        &[(0, 1, 3), (0, 2, 2), (1, 3, 2), (2, 3, 4), (1, 2, 1)],
        0,
        3,
    )
    .unwrap();
    assert_eq!(value, 5);
    assert_eq!(flows, [3, 2, 2, 3, 1]);
    assert!(max_flow(4, &[], 1, 1).is_err());
}

#[test]
fn polar_operators_and_skew_coordinates() {
    let g = [vec![expr("1"), expr("0")], vec![expr("0"), expr("r^2")]];
    let geo = Geometry::at(&["r", "t"], &g, &[2., 0.]).unwrap();
    near(geo.gradient(&expr("t")).unwrap()[1], 0.25);
    near(geo.laplacian(&expr("r^2")).unwrap(), 4.);
    near(geo.divergence(&[expr("r"), expr("0")]).unwrap(), 2.);
    // Euclidean plane in coordinates X=u, Y=v+u².
    let skew = [
        vec![expr("1+4*u^2"), expr("2*u")],
        vec![expr("2*u"), expr("1")],
    ];
    let geo = Geometry::at(&["u", "v"], &skew, &[1., 3.]).unwrap();
    near(geo.scalar, 0.);
    near(geo.christoffel[[1, 0, 0]], 2.);
}
#[test]
fn degenerate_inputs() {
    assert!(convex_hull_3d(&[[1.; 3]; 4]).is_err());
    assert!(delaunay(&[[0., 0.], [1., 2.], [f64::NAN, 0.]]).is_err());
    assert!(
        Geometry::at(
            &["t", "t"],
            &[vec![expr("1"); 2], vec![expr("1"); 2]],
            &[0., 1.]
        )
        .is_err()
    );
    assert!(Csr::assemble(1, 1, [(0, 0, f64::MAX), (0, 0, f64::MAX)]).is_err());
}
