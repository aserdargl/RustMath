//! Planar Delaunay triangles and solid convex polyhedra.
use parry3d_f64::{na::Point3, transformation::try_convex_hull};
use spade::{DelaunayTriangulation, Point2, Triangulation};

#[derive(Debug)]
pub struct PlanarMesh {
    /// Indices into the original points.
    pub triangles: Vec<[usize; 3]>,
    /// Boundary vertices in cyclic order without a repeated endpoint.
    pub hull: Vec<usize>,
    pub area: f64,
}

/// Triangulate the convex envelope of distinct points. Reject degenerate input.
pub fn delaunay(points: &[[f64; 2]]) -> Result<PlanarMesh, String> {
    let vertices = points.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    let mesh = DelaunayTriangulation::<Point2<f64>>::bulk_load_stable(vertices)
        .map_err(|e| format!("{e:?}"))?;
    if mesh.num_vertices() != points.len() || mesh.num_inner_faces() == 0 {
        return Err("Duplicate or collinear points".into());
    }
    let triangles = mesh
        .inner_faces()
        .map(|face| face.vertices().map(|v| v.index()))
        .collect();
    let hull = mesh.convex_hull().map(|e| e.from().index()).collect();
    let area = mesh.inner_faces().map(|face| face.area()).sum();
    Ok(PlanarMesh {
        triangles,
        hull,
        area,
    })
}

#[derive(Debug)]
pub struct Polyhedron {
    pub vertices: Vec<[f64; 3]>,
    /// Triangle indices refer to the returned vertices.
    pub faces: Vec<[u32; 3]>,
    pub area: f64,
    pub volume: f64,
}

/// Compute the convex hull of a full-dimensional 3D point cloud.
pub fn convex_hull_3d(points: &[[f64; 3]]) -> Result<Polyhedron, String> {
    if points.len() < 4 || points.iter().flatten().any(|v| !v.is_finite()) {
        return Err("Expected at least four finite points".into());
    }
    // Guard the backend's normalization against a zero or overflowing diagonal.
    let mut span = 0_f64;
    for axis in 0..3 {
        let (mut lo, mut hi) = (points[0][axis], points[0][axis]);
        for p in points {
            lo = lo.min(p[axis]);
            hi = hi.max(p[axis]);
        }
        span += (hi - lo).powi(2);
        if !(lo + hi).is_finite() {
            return Err("Coordinate overflow".into());
        }
    }
    if span == 0. || !span.is_finite() {
        return Err("Invalid point cloud extent".into());
    }
    let pts: Vec<_> = points.iter().copied().map(Point3::from).collect();
    let (vertices, faces) = try_convex_hull(&pts).map_err(|e| format!("{e:?}"))?;
    let origin = vertices.first().ok_or("Empty hull")?;
    let mut area = 0.;
    let mut volume = 0.;
    for &face in &faces {
        let [a, b, c] = face.map(|i| vertices[i as usize]);
        let normal = (b - a).cross(&(c - a));
        area += normal.norm() / 2.;
        volume += (a - origin).dot(&normal) / 6.;
    }
    if volume == 0. || !volume.is_finite() || !area.is_finite() {
        return Err("Degenerate or nonfinite hull".into());
    }
    Ok(Polyhedron {
        vertices: vertices.into_iter().map(|p| p.into()).collect(),
        faces,
        area,
        volume: volume.abs(),
    })
}
