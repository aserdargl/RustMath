# RustMath Engineering

Use this workspace crate from Rust with a path dependency on `crates/rustmath-engineering`.
It uses RustMath expressions and dense matrices. All indices start at zero.
Inputs are plain numbers without units; convert quantities to one consistent system first.
Run `cargo test --locked -p rustmath-engineering` for the examples and regression tests.

## Sparse systems and linear optimization

`Csr::assemble` sums duplicate contributions. Its sprs storage supports rectangular
matrices, transpose, multiplication and matrix-vector products. Conjugate gradients
require a symmetric positive definite system. The stopping tolerance is absolute.

```rust
use rustmath_engineering::{sparse::Csr, programming::*};

let a = Csr::assemble(2, 2, [(0,0,4.), (0,1,1.), (1,0,1.), (1,1,3.)])?;
let solution = a.solve_cg(&[6., 7.], 1e-10, 10)?;
assert!((solution.x[1] - 2.).abs() < 1e-9);

// Maximize 3x + 4y with 2x + 3y ≤ 5.
let budget = Csr::assemble(1, 2, [(0,0,2.), (0,1,3.)])?;
let result = solve(OptimizationDirection::Maximize, &[3., 4.],
    &[Domain::Integer(0, 5), Domain::Binary], &budget, &[(ComparisonOp::Le, 5.)])?;
assert_eq!(result.status, SolutionStatus::Optimal);
assert!((result.objective - 7.).abs() < 1e-9);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The microlp solver accepts continuous, integer and binary domains with equality
and inequality constraints. Results use floating-point tolerances. Check the
status and distinguish infeasible and unbounded errors. Integer bounds use i32.

## Tensors and local differential geometry

Use ndarray-backed tensors for outer products, arbitrary axis contractions,
traces and index transformations. The metric uses RustMath CAS expressions.
The derivatives are symbolic and the returned components are evaluated at one
point in a smooth coordinate chart. Use small coordinate dimensions since
the Riemann tensor alone stores n⁴ components.

```rust
use rustmath_core::{cas::mathlist_to_expr, parse_auto};
use rustmath_engineering::{differential::Geometry, tensor::*};

let e = |s: &str| mathlist_to_expr(&parse_auto(s)).unwrap();
let metric = [vec![e("1"), e("0")], vec![e("0"), e("sin(t)^2")]];
let sphere = Geometry::at(&["t","p"], &metric, &[0.8, 0.])?;
assert!((sphere.scalar - 2.).abs() < 1e-9);
let raised = transform_axis(&sphere.ricci, 0, &sphere.inverse)?;
assert!((trace(&raised, 0, 1)?[IxDyn(&[])] - sphere.scalar).abs() < 1e-9);
# Ok::<(), String>(())
```

The metric must be symmetric and invertible at the point. Available operators
include gradient, divergence, covariant derivative of a vector and Laplace–Beltrami.

## Meshes and networks

Spade provides unconstrained 2D Delaunay triangulation and the convex boundary.
Parry computes the triangular boundary of a 3D convex hull, its area and volume.
Convex hull volume fills concavities and holes. Use distinct, well-scaled inputs.

```rust
use rustmath_engineering::{geometry::delaunay, graph::Network};

let points = [[0., 0.], [3., 0.], [0., 4.]];
let mesh = delaunay(&points)?;
assert_eq!(mesh.area, 6.);
let [a,b,c] = mesh.triangles[0];
let edges = [(a,b), (b,c), (c,a)].map(|(i,j)| {
    let [x,y] = points[i];
    (i,j,(x-points[j][0]).hypot(y-points[j][1]))
});
let graph = Network::new(points.len(), &edges)?;
assert_eq!(graph.shortest_path(1, 2)?.unwrap().0, 5.);
assert_eq!(graph.laplacian()?.apply(&[1.;3])?, [0.;3]);
# Ok::<(), String>(())
```

Undirected networks use nonnegative weights. Use connected components,
minimum spanning forests, maximum cardinality matching, greedy coloring and
shortest paths on petgraph graphs. Directed maximum flow takes integer capacities.

