use std::collections::HashMap;

use serde::Serialize;

use rustmath_core::cas::{coalesce_known_aliases, eval, mathlist_to_expr, Expr};
use rustmath_core::parser::parse_auto;

/// Complete GPU-ready 3D triangle mesh (CarbonPlot / wgpu / Qt 3D direct input).
#[derive(Debug, Clone, Serialize)]
pub struct Mesh3DData {
    /// Flat vertex positions `[x, y, z]` (length `N`).
    pub vertices: Vec<[f64; 3]>,
    /// Smooth unit vertex normals `[nx, ny, nz]` aligned 1:1 with `vertices`.
    pub normals: Vec<[f64; 3]>,
    /// Triangle index buffer (`3 * num_triangles`, counter-clockwise winding).
    pub indices: Vec<u32>,
    /// Optional structured grid dimensions `(nx, ny)` when generated from a regular grid.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub grid_dims: Option<[usize; 2]>,
    /// Axis-aligned finite bounding box `[min_x, min_y, min_z]` and `[max_x, max_y, max_z]`.
    pub bounds_min: [f64; 3],
    pub bounds_max: [f64; 3],
    /// Robust Z/scalar color-map range (resistant to vertical asymptote spikes).
    pub scalar_min: f64,
    pub scalar_max: f64,
    pub vertex_count: usize,
    pub triangle_count: usize,
}

/// Iso-elevation contour level extracted via Marching Squares on a 2D surface grid `z = f(x, y)`.
#[derive(Debug, Clone, Serialize)]
pub struct ContourLevel {
    pub level: f64,
    /// Line segments `[[x0, y0], [x1, y1]]` at elevation `z = level`.
    pub segments: Vec<[[f64; 2]; 2]>,
}

/// Complete 3D parametric space curve `(x(t), y(t), z(t))` with differential geometry metrics.
#[derive(Debug, Clone, Serialize)]
pub struct Curve3DData {
    pub param_name: String,
    /// Flat arrays with `NaN` separators at discontinuities (CarbonPlot / NumPy friendly).
    pub xs: Vec<f64>,
    pub ys: Vec<f64>,
    pub zs: Vec<f64>,
    /// Pre-split continuous 3D polyline segments.
    pub segments: Vec<Vec<[f64; 3]>>,
    /// Unit tangent vectors `T(t)` aligned with `xs/ys/zs` (`[0,0,0]` at breaks).
    pub tangents: Vec<[f64; 3]>,
    /// Approximate curvature `κ(t)` at each sample.
    pub curvatures: Vec<f64>,
    /// Total finite arc length over `[t_min, t_max]`.
    pub arc_length: f64,
    pub bounds_min: [f64; 3],
    pub bounds_max: [f64; 3],
}

/// Single 3D vector arrow for vector field visualization.
#[derive(Debug, Clone, Serialize)]
pub struct VectorArrow3D {
    pub origin: [f64; 3],
    pub vector: [f64; 3],
    pub magnitude: f64,
}

/// Sampled 3D vector field `F(x, y, z) = (Fx, Fy, Fz)`.
#[derive(Debug, Clone, Serialize)]
pub struct VectorField3DData {
    pub arrows: Vec<VectorArrow3D>,
    pub mag_min: f64,
    pub mag_max: f64,
    pub grid_dims: [usize; 3],
}

/// 3D RK4 streamline trajectory traced through a vector field.
#[derive(Debug, Clone, Serialize)]
pub struct Streamline3DData {
    pub points: Vec<[f64; 3]>,
    pub speeds: Vec<f64>,
    pub length: f64,
}

/// Helper: compile a formula string into an `Expr`, stripping `z = ...` or `f(x, y) = ...` LHS cleanly.
fn compile_rhs_expr(text: &str, aliases: &[String]) -> Result<Expr, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Err("Boş 3B ifade derlenemez".into());
    }
    let raw = parse_auto(trimmed);
    let ast = coalesce_known_aliases(&raw, aliases);
    let expr = mathlist_to_expr(&ast)?;
    Ok(match expr {
        Expr::Equation(lhs, rhs) => match *lhs {
            Expr::Var(_) | Expr::Call(_, _) | Expr::CallMulti(_, _) => *rhs,
            Expr::Mul(ref a, ref b)
                if matches!(a.as_ref(), Expr::Var(_))
                    && matches!(b.as_ref(), Expr::Var(_) | Expr::Mul(_, _)) =>
            {
                *rhs
            }
            other => Expr::Sub(Box::new(other), rhs),
        },
        other => other,
    })
}

/// Helper: compile an implicit equation `lhs = rhs` into `F(x,y,z) = lhs - rhs`.
fn compile_implicit_expr(text: &str, aliases: &[String]) -> Result<Expr, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Err("Boş örtük yüzey denklemi derlenemez".into());
    }
    let raw = parse_auto(trimmed);
    let ast = coalesce_known_aliases(&raw, aliases);
    let expr = mathlist_to_expr(&ast)?;
    Ok(match expr {
        Expr::Equation(lhs, rhs) => Expr::Sub(lhs, rhs),
        other => other,
    })
}

// ============================================================================
// 1. Explicit 3D Surface Sampler: z = f(x, y) + Normals + Marching Squares Contours
// ============================================================================

#[derive(Debug, Clone)]
pub struct SurfaceSampler {
    expr: Expr,
    x_var: String,
    y_var: String,
    base_vars: HashMap<String, f64>,
}

impl SurfaceSampler {
    pub fn compile(
        text: &str,
        x_var: &str,
        y_var: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        rustmath_core::evaluation_scope::check_variable_binding(x_var)?;
        rustmath_core::evaluation_scope::check_variable_binding(y_var)?;
        let expr = compile_rhs_expr(text, aliases)?;
        Ok(Self {
            expr,
            x_var: if x_var.trim().is_empty() {
                "x".into()
            } else {
                x_var.trim().into()
            },
            y_var: if y_var.trim().is_empty() {
                "y".into()
            } else {
                y_var.trim().into()
            },
            base_vars: vars,
        })
    }

    pub fn set_var(&mut self, name: impl Into<String>, value: f64) {
        let name = name.into();
        if rustmath_core::evaluation_scope::check_variable_binding(&name).is_ok() {
            self.base_vars.insert(name, value);
        }
    }

    #[inline]
    pub fn eval_at(&self, x: f64, y: f64) -> Option<f64> {
        let mut env = self.base_vars.clone();
        crate::bind(&mut env, &self.x_var, x);
        crate::bind(&mut env, &self.y_var, y);
        eval(&self.expr, &env)
            .ok()
            .filter(|v| v.is_finite() && v.abs() < 1e12)
    }

    /// Evaluate `z = f(x, y)` on an `nx × ny` grid, returning GPU-ready vertices, smooth normals,
    /// and discontinuity-aware triangle indices.
    #[allow(clippy::too_many_arguments)]
    pub fn sample_grid(
        &self,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        nx: usize,
        ny: usize,
    ) -> Mesh3DData {
        let nx = nx.clamp(4, 400);
        let ny = ny.clamp(4, 400);
        let (x0, x1) = ordered_pair(x_min, x_max);
        let (y0, y1) = ordered_pair(y_min, y_max);
        let dx = (x1 - x0) / (nx - 1) as f64;
        let dy = (y1 - y0) / (ny - 1) as f64;

        let total = nx * ny;
        let mut vertices = Vec::with_capacity(total);
        let mut z_grid = Vec::with_capacity(total);
        let mut finite_zs = Vec::with_capacity(total);
        let mut env = self.base_vars.clone();

        for iy in 0..ny {
            let y = y0 + dy * iy as f64;
            crate::bind(&mut env, &self.y_var, y);
            for ix in 0..nx {
                let x = x0 + dx * ix as f64;
                crate::bind(&mut env, &self.x_var, x);
                let z = eval(&self.expr, &env)
                    .ok()
                    .filter(|v| v.is_finite() && v.abs() < 1e12)
                    .unwrap_or(f64::NAN);
                vertices.push([x, y, z]);
                z_grid.push(z);
                if z.is_finite() {
                    finite_zs.push(z);
                }
            }
        }

        let (z_min, z_max, z_span) = compute_robust_bounds(&mut finite_zs);
        let clip_z = z_span * 14.0 + z_min.abs().max(z_max.abs());
        let cliff_limit = (z_span * 0.45).max(1.0);

        // Mask out extreme pole spikes so mesh doesn't explode vertically
        for i in 0..total {
            if z_grid[i].is_finite() && z_grid[i].abs() > clip_z {
                z_grid[i] = f64::NAN;
                vertices[i][2] = f64::NAN;
            }
        }

        // Compute smooth vertex normals via central/one-sided finite differences: n = normalize((-dz/dx, -dz/dy, 1))
        let mut normals = vec![[0.0, 0.0, 1.0]; total];
        for iy in 0..ny {
            for ix in 0..nx {
                let idx = iy * nx + ix;
                let zc = z_grid[idx];
                if !zc.is_finite() {
                    continue;
                }
                let dz_dx = finite_diff_1d(
                    if ix > 0 { z_grid[idx - 1] } else { f64::NAN },
                    zc,
                    if ix + 1 < nx { z_grid[idx + 1] } else { f64::NAN },
                    dx,
                );
                let dz_dy = finite_diff_1d(
                    if iy > 0 { z_grid[idx - nx] } else { f64::NAN },
                    zc,
                    if iy + 1 < ny { z_grid[idx + nx] } else { f64::NAN },
                    dy,
                );
                normals[idx] = normalize3([-dz_dx, -dz_dy, 1.0]);
            }
        }

        // Build clean triangle index buffer, skipping NaN holes and steep step/asymptote cliffs
        let mut indices = Vec::with_capacity((nx - 1) * (ny - 1) * 6);
        for iy in 0..(ny - 1) {
            for ix in 0..(nx - 1) {
                let i00 = iy * nx + ix;
                let i10 = i00 + 1;
                let i01 = i00 + nx;
                let i11 = i01 + 1;

                let (z00, z10, z01, z11) = (z_grid[i00], z_grid[i10], z_grid[i01], z_grid[i11]);
                if z00.is_finite()
                    && z10.is_finite()
                    && z11.is_finite()
                    && (z00 - z10).abs() <= cliff_limit
                    && (z10 - z11).abs() <= cliff_limit
                    && (z00 - z11).abs() <= cliff_limit
                {
                    indices.push(i00 as u32);
                    indices.push(i10 as u32);
                    indices.push(i11 as u32);
                }
                if z00.is_finite()
                    && z11.is_finite()
                    && z01.is_finite()
                    && (z00 - z01).abs() <= cliff_limit
                    && (z01 - z11).abs() <= cliff_limit
                    && (z00 - z11).abs() <= cliff_limit
                {
                    indices.push(i00 as u32);
                    indices.push(i11 as u32);
                    indices.push(i01 as u32);
                }
            }
        }

        let triangle_count = indices.len() / 3;
        Mesh3DData {
            vertices,
            normals,
            indices,
            grid_dims: Some([nx, ny]),
            bounds_min: [x0, y0, z_min],
            bounds_max: [x1, y1, z_max],
            scalar_min: z_min,
            scalar_max: z_max,
            vertex_count: total,
            triangle_count,
        }
    }

    /// Extract iso-elevation contour line segments via Marching Squares on `z = f(x, y)`.
    #[allow(clippy::too_many_arguments)]
    pub fn sample_contours(
        &self,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        nx: usize,
        ny: usize,
        num_levels: usize,
    ) -> Vec<ContourLevel> {
        let mesh = self.sample_grid(x_min, x_max, y_min, y_max, nx, ny);
        let [gnx, gny] = mesh.grid_dims.unwrap_or([nx, ny]);
        let n_lvl = num_levels.clamp(1, 50);
        let z_min = mesh.scalar_min;
        let z_max = mesh.scalar_max;
        if (z_max - z_min).abs() < 1e-12 {
            return Vec::new();
        }

        let mut out = Vec::with_capacity(n_lvl);
        for k in 0..n_lvl {
            let level = z_min + (z_max - z_min) * (k as f64 + 1.0) / (n_lvl as f64 + 1.0);
            let mut segs = Vec::new();
            for iy in 0..(gny - 1) {
                for ix in 0..(gnx - 1) {
                    let p00 = mesh.vertices[iy * gnx + ix];
                    let p10 = mesh.vertices[iy * gnx + ix + 1];
                    let p11 = mesh.vertices[(iy + 1) * gnx + ix + 1];
                    let p01 = mesh.vertices[(iy + 1) * gnx + ix];
                    if !p00[2].is_finite()
                        || !p10[2].is_finite()
                        || !p11[2].is_finite()
                        || !p01[2].is_finite()
                    {
                        continue;
                    }
                    let corners = [p00, p10, p11, p01];
                    let mut crossings = Vec::with_capacity(4);
                    for e in 0..4 {
                        let a = corners[e];
                        let b = corners[(e + 1) % 4];
                        let da = a[2] - level;
                        let db = b[2] - level;
                        if (da <= 0.0 && db > 0.0) || (da > 0.0 && db <= 0.0) {
                            let t = da / (da - db);
                            crossings.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
                        }
                    }
                    if crossings.len() == 2 {
                        segs.push([crossings[0], crossings[1]]);
                    } else if crossings.len() == 4 {
                        segs.push([crossings[0], crossings[1]]);
                        segs.push([crossings[2], crossings[3]]);
                    }
                }
            }
            out.push(ContourLevel {
                level,
                segments: segs,
            });
        }
        out
    }
}

// ============================================================================
// 2. Parametric 3D Surface Sampler: (x(u, v), y(u, v), z(u, v))
// ============================================================================

#[derive(Debug, Clone)]
pub struct ParametricSurfaceSampler {
    x_expr: Expr,
    y_expr: Expr,
    z_expr: Expr,
    u_var: String,
    v_var: String,
    base_vars: HashMap<String, f64>,
}

impl ParametricSurfaceSampler {
    pub fn compile(
        x_text: &str,
        y_text: &str,
        z_text: &str,
        u_var: &str,
        v_var: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        rustmath_core::evaluation_scope::check_variable_binding(u_var)?;
        rustmath_core::evaluation_scope::check_variable_binding(v_var)?;
        Ok(Self {
            x_expr: compile_rhs_expr(x_text, aliases)?,
            y_expr: compile_rhs_expr(y_text, aliases)?,
            z_expr: compile_rhs_expr(z_text, aliases)?,
            u_var: if u_var.trim().is_empty() { "u".into() } else { u_var.trim().into() },
            v_var: if v_var.trim().is_empty() { "v".into() } else { v_var.trim().into() },
            base_vars: vars,
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn sample_grid(
        &self,
        u_min: f64,
        u_max: f64,
        v_min: f64,
        v_max: f64,
        nu: usize,
        nv: usize,
    ) -> Mesh3DData {
        let nu = nu.clamp(4, 300);
        let nv = nv.clamp(4, 300);
        let (u0, u1) = ordered_pair(u_min, u_max);
        let (v0, v1) = ordered_pair(v_min, v_max);
        let du = (u1 - u0) / (nu - 1) as f64;
        let dv = (v1 - v0) / (nv - 1) as f64;

        let total = nu * nv;
        let mut vertices = Vec::with_capacity(total);
        let mut env = self.base_vars.clone();
        let mut bmin = [f64::INFINITY; 3];
        let mut bmax = [f64::NEG_INFINITY; 3];
        let mut finite_zs = Vec::with_capacity(total);

        for iv in 0..nv {
            let v = v0 + dv * iv as f64;
            crate::bind(&mut env, &self.v_var, v);
            for iu in 0..nu {
                let u = u0 + du * iu as f64;
                crate::bind(&mut env, &self.u_var, u);
                let px = eval(&self.x_expr, &env).ok().filter(|n| n.is_finite()).unwrap_or(f64::NAN);
                let py = eval(&self.y_expr, &env).ok().filter(|n| n.is_finite()).unwrap_or(f64::NAN);
                let pz = eval(&self.z_expr, &env).ok().filter(|n| n.is_finite()).unwrap_or(f64::NAN);
                let pt = [px, py, pz];
                if pt_finite(pt) {
                    for k in 0..3 {
                        bmin[k] = bmin[k].min(pt[k]);
                        bmax[k] = bmax[k].max(pt[k]);
                    }
                    finite_zs.push(pz);
                }
                vertices.push(pt);
            }
        }

        if !bmin[0].is_finite() {
            bmin = [-1.0, -1.0, -1.0];
            bmax = [1.0, 1.0, 1.0];
        }
        let (scalar_min, scalar_max, _) = compute_robust_bounds(&mut finite_zs);

        // Normals via ∂r/∂u × ∂r/∂v
        let mut normals = vec![[0.0, 0.0, 1.0]; total];
        for iv in 0..nv {
            for iu in 0..nu {
                let idx = iv * nu + iu;
                let pc = vertices[idx];
                if !pt_finite(pc) {
                    continue;
                }
                let ru = tangent_diff(
                    if iu > 0 { vertices[idx - 1] } else { [f64::NAN; 3] },
                    pc,
                    if iu + 1 < nu { vertices[idx + 1] } else { [f64::NAN; 3] },
                    du,
                );
                let rv = tangent_diff(
                    if iv > 0 { vertices[idx - nu] } else { [f64::NAN; 3] },
                    pc,
                    if iv + 1 < nv { vertices[idx + nu] } else { [f64::NAN; 3] },
                    dv,
                );
                normals[idx] = normalize3(cross3(ru, rv));
            }
        }

        let mut indices = Vec::with_capacity((nu - 1) * (nv - 1) * 6);
        for iv in 0..(nv - 1) {
            for iu in 0..(nu - 1) {
                let i00 = iv * nu + iu;
                let i10 = i00 + 1;
                let i01 = i00 + nu;
                let i11 = i01 + 1;
                if pt_finite(vertices[i00]) && pt_finite(vertices[i10]) && pt_finite(vertices[i11]) {
                    indices.extend_from_slice(&[i00 as u32, i10 as u32, i11 as u32]);
                }
                if pt_finite(vertices[i00]) && pt_finite(vertices[i11]) && pt_finite(vertices[i01]) {
                    indices.extend_from_slice(&[i00 as u32, i11 as u32, i01 as u32]);
                }
            }
        }

        let triangle_count = indices.len() / 3;
        Mesh3DData {
            vertices,
            normals,
            indices,
            grid_dims: Some([nu, nv]),
            bounds_min: bmin,
            bounds_max: bmax,
            scalar_min,
            scalar_max,
            vertex_count: total,
            triangle_count,
        }
    }
}

// ============================================================================
// 3. Parametric 3D Space Curve Sampler: (x(t), y(t), z(t)) + Arc Length + Curvature
// ============================================================================

#[derive(Debug, Clone)]
pub struct ParametricCurve3DSampler {
    x_expr: Expr,
    y_expr: Expr,
    z_expr: Expr,
    t_var: String,
    base_vars: HashMap<String, f64>,
}

impl ParametricCurve3DSampler {
    pub fn compile(
        x_text: &str,
        y_text: &str,
        z_text: &str,
        t_var: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        rustmath_core::evaluation_scope::check_variable_binding(t_var)?;
        Ok(Self {
            x_expr: compile_rhs_expr(x_text, aliases)?,
            y_expr: compile_rhs_expr(y_text, aliases)?,
            z_expr: compile_rhs_expr(z_text, aliases)?,
            t_var: if t_var.trim().is_empty() { "t".into() } else { t_var.trim().into() },
            base_vars: vars,
        })
    }

    pub fn sample(&self, t_min: f64, t_max: f64, num_samples: usize) -> Curve3DData {
        let n = num_samples.clamp(8, 25_000);
        let (t0, t1) = ordered_pair(t_min, t_max);
        let dt = (t1 - t0) / (n - 1) as f64;
        let mut env = self.base_vars.clone();

        let mut pts = Vec::with_capacity(n);
        let mut bmin = [f64::INFINITY; 3];
        let mut bmax = [f64::NEG_INFINITY; 3];

        for i in 0..n {
            let t = t0 + dt * i as f64;
            crate::bind(&mut env, &self.t_var, t);
            let px = eval(&self.x_expr, &env).ok().filter(|v| v.is_finite()).unwrap_or(f64::NAN);
            let py = eval(&self.y_expr, &env).ok().filter(|v| v.is_finite()).unwrap_or(f64::NAN);
            let pz = eval(&self.z_expr, &env).ok().filter(|v| v.is_finite()).unwrap_or(f64::NAN);
            let pt = [px, py, pz];
            if pt_finite(pt) {
                for k in 0..3 {
                    bmin[k] = bmin[k].min(pt[k]);
                    bmax[k] = bmax[k].max(pt[k]);
                }
            }
            pts.push(pt);
        }

        if !bmin[0].is_finite() {
            bmin = [-1.0; 3];
            bmax = [1.0; 3];
        }
        let diag = norm3(sub3(bmax, bmin)).max(1.0);
        let jump_thresh = diag * 0.45;

        let mut segments: Vec<Vec<[f64; 3]>> = Vec::new();
        let mut current: Vec<[f64; 3]> = Vec::new();
        let mut arc_length = 0.0;

        for pt in pts {
            if !pt_finite(pt) {
                if !current.is_empty() {
                    segments.push(std::mem::take(&mut current));
                }
                continue;
            }
            if let Some(&prev) = current.last() {
                let d = norm3(sub3(pt, prev));
                if d > jump_thresh {
                    segments.push(std::mem::take(&mut current));
                } else {
                    arc_length += d;
                }
            }
            current.push(pt);
        }
        if !current.is_empty() {
            segments.push(current);
        }

        let mut xs = Vec::with_capacity(n + segments.len());
        let mut ys = Vec::with_capacity(n + segments.len());
        let mut zs = Vec::with_capacity(n + segments.len());
        let mut tangents = Vec::with_capacity(n + segments.len());
        let mut curvatures = Vec::with_capacity(n + segments.len());

        for (s_idx, seg) in segments.iter().enumerate() {
            if s_idx > 0 {
                xs.push(f64::NAN);
                ys.push(f64::NAN);
                zs.push(f64::NAN);
                tangents.push([0.0, 0.0, 0.0]);
                curvatures.push(0.0);
            }
            for i in 0..seg.len() {
                xs.push(seg[i][0]);
                ys.push(seg[i][1]);
                zs.push(seg[i][2]);
                let t_vec = if seg.len() < 2 {
                    [1.0, 0.0, 0.0]
                } else if i == 0 {
                    normalize3(sub3(seg[1], seg[0]))
                } else if i + 1 == seg.len() {
                    normalize3(sub3(seg[i], seg[i - 1]))
                } else {
                    normalize3(sub3(seg[i + 1], seg[i - 1]))
                };
                tangents.push(t_vec);

                let kappa = if i > 0 && i + 1 < seg.len() {
                    let v1 = sub3(seg[i], seg[i - 1]);
                    let v2 = sub3(seg[i + 1], seg[i]);
                    let d1 = norm3(v1);
                    let d2 = norm3(v2);
                    let d12 = norm3(sub3(seg[i + 1], seg[i - 1]));
                    let denom = d1 * d2 * d12;
                    if denom > 1e-12 {
                        2.0 * norm3(cross3(v1, v2)) / denom
                    } else {
                        0.0
                    }
                } else {
                    0.0
                };
                curvatures.push(kappa);
            }
        }

        Curve3DData {
            param_name: self.t_var.clone(),
            xs,
            ys,
            zs,
            segments,
            tangents,
            curvatures,
            arc_length,
            bounds_min: bmin,
            bounds_max: bmax,
        }
    }
}

// ============================================================================
// 4. 3D Vector Field Sampler + RK4 Streamlines
// ============================================================================

#[derive(Debug, Clone)]
pub struct VectorField3DSampler {
    fx: Expr,
    fy: Expr,
    fz: Expr,
    base_vars: HashMap<String, f64>,
}

impl VectorField3DSampler {
    pub fn compile(
        fx_text: &str,
        fy_text: &str,
        fz_text: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        Ok(Self {
            fx: compile_rhs_expr(fx_text, aliases)?,
            fy: compile_rhs_expr(fy_text, aliases)?,
            fz: compile_rhs_expr(fz_text, aliases)?,
            base_vars: vars,
        })
    }

    #[inline]
    pub fn eval_at(&self, x: f64, y: f64, z: f64) -> Option<[f64; 3]> {
        let mut env = self.base_vars.clone();
        crate::bind(&mut env, "x", x);
        crate::bind(&mut env, "y", y);
        crate::bind(&mut env, "z", z);
        let vx = eval(&self.fx, &env).ok()?;
        let vy = eval(&self.fy, &env).ok()?;
        let vz = eval(&self.fz, &env).ok()?;
        let v = [vx, vy, vz];
        if pt_finite(v) {
            Some(v)
        } else {
            None
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn sample_grid(
        &self,
        bounds_min: [f64; 3],
        bounds_max: [f64; 3],
        nx: usize,
        ny: usize,
        nz: usize,
    ) -> VectorField3DData {
        let nx = nx.clamp(2, 32);
        let ny = ny.clamp(2, 32);
        let nz = nz.clamp(2, 32);
        let mut arrows = Vec::with_capacity(nx * ny * nz);
        let mut mag_min = f64::INFINITY;
        let mut mag_max = 0.0_f64;

        for iz in 0..nz {
            let z = lerp(bounds_min[2], bounds_max[2], iz, nz);
            for iy in 0..ny {
                let y = lerp(bounds_min[1], bounds_max[1], iy, ny);
                for ix in 0..nx {
                    let x = lerp(bounds_min[0], bounds_max[0], ix, nx);
                    if let Some(v) = self.eval_at(x, y, z) {
                        let mag = norm3(v);
                        mag_min = mag_min.min(mag);
                        mag_max = mag_max.max(mag);
                        arrows.push(VectorArrow3D {
                            origin: [x, y, z],
                            vector: v,
                            magnitude: mag,
                        });
                    }
                }
            }
        }
        if !mag_min.is_finite() {
            mag_min = 0.0;
        }
        VectorField3DData {
            arrows,
            mag_min,
            mag_max,
            grid_dims: [nx, ny, nz],
        }
    }

    /// Trace an RK4 streamline starting at `seed` through `F(x, y, z)`.
    pub fn trace_streamline(
        &self,
        seed: [f64; 3],
        step_size: f64,
        max_steps: usize,
    ) -> Streamline3DData {
        let h = step_size.clamp(1e-4, 2.0);
        let steps = max_steps.clamp(4, 2000);
        let mut p = seed;
        let mut points = Vec::with_capacity(steps + 1);
        let mut speeds = Vec::with_capacity(steps + 1);
        let mut length = 0.0;

        let Some(v0) = self.eval_at(p[0], p[1], p[2]) else {
            return Streamline3DData {
                points,
                speeds,
                length,
            };
        };
        points.push(p);
        speeds.push(norm3(v0));

        for _ in 0..steps {
            let Some(k1) = self.eval_at(p[0], p[1], p[2]) else { break };
            let m1 = norm3(k1);
            if m1 < 1e-10 {
                break;
            }
            let u1 = scale3(k1, 1.0 / m1);
            let p2 = add3(p, scale3(u1, 0.5 * h));
            let Some(k2) = self.eval_at(p2[0], p2[1], p2[2]) else { break };
            let m2 = norm3(k2);
            if m2 < 1e-10 {
                break;
            }
            let u2 = scale3(k2, 1.0 / m2);
            let p3 = add3(p, scale3(u2, 0.5 * h));
            let Some(k3) = self.eval_at(p3[0], p3[1], p3[2]) else { break };
            let m3 = norm3(k3);
            if m3 < 1e-10 {
                break;
            }
            let u3 = scale3(k3, 1.0 / m3);
            let p4 = add3(p, scale3(u3, h));
            let Some(k4) = self.eval_at(p4[0], p4[1], p4[2]) else { break };
            let m4 = norm3(k4);
            if m4 < 1e-10 {
                break;
            }
            let u4 = scale3(k4, 1.0 / m4);

            let dp = [
                (u1[0] + 2.0 * u2[0] + 2.0 * u3[0] + u4[0]) * (h / 6.0),
                (u1[1] + 2.0 * u2[1] + 2.0 * u3[1] + u4[1]) * (h / 6.0),
                (u1[2] + 2.0 * u2[2] + 2.0 * u3[2] + u4[2]) * (h / 6.0),
            ];
            let next = add3(p, dp);
            if !pt_finite(next) || norm3(next) > 1e6 {
                break;
            }
            length += norm3(dp);
            p = next;
            let spd = self.eval_at(p[0], p[1], p[2]).map(norm3).unwrap_or(0.0);
            points.push(p);
            speeds.push(spd);
        }

        Streamline3DData {
            points,
            speeds,
            length,
        }
    }
}

// ============================================================================
// 5. Implicit 3D Isosurface Sampler: F(x, y, z) = 0 via Surface Nets
// ============================================================================

#[derive(Debug, Clone)]
pub struct ImplicitSurface3DSampler {
    expr: Expr,
    base_vars: HashMap<String, f64>,
}

impl ImplicitSurface3DSampler {
    /// Compile an implicit surface equation like `x^2 + y^2 + z^2 = 4` or `sin(x)*cos(y) + sin(y)*cos(z) + sin(z)*cos(x) = 0`.
    pub fn compile(
        text: &str,
        vars: HashMap<String, f64>,
        aliases: &[String],
    ) -> Result<Self, String> {
        rustmath_core::evaluation_scope::check_bindings(&vars)?;
        Ok(Self {
            expr: compile_implicit_expr(text, aliases)?,
            base_vars: vars,
        })
    }

    #[inline]
    pub fn eval_at(&self, x: f64, y: f64, z: f64) -> f64 {
        let mut env = self.base_vars.clone();
        crate::bind(&mut env, "x", x);
        crate::bind(&mut env, "y", y);
        crate::bind(&mut env, "z", z);
        eval(&self.expr, &env).ok().filter(|v| v.is_finite()).unwrap_or(f64::NAN)
    }

    /// Extract a smooth triangle mesh for `F(x, y, z) = iso` using Surface Nets.
    pub fn sample_mesh(
        &self,
        bounds_min: [f64; 3],
        bounds_max: [f64; 3],
        nx: usize,
        ny: usize,
        nz: usize,
        iso: f64,
    ) -> Mesh3DData {
        let nx = nx.clamp(6, 72);
        let ny = ny.clamp(6, 72);
        let nz = nz.clamp(6, 72);
        let (x0, x1) = ordered_pair(bounds_min[0], bounds_max[0]);
        let (y0, y1) = ordered_pair(bounds_min[1], bounds_max[1]);
        let (z0, z1) = ordered_pair(bounds_min[2], bounds_max[2]);
        let dx = (x1 - x0) / (nx - 1) as f64;
        let dy = (y1 - y0) / (ny - 1) as f64;
        let dz = (z1 - z0) / (nz - 1) as f64;

        let mut env = self.base_vars.clone();
        let mut field = vec![f64::NAN; nx * ny * nz];
        let idx3 = |ix: usize, iy: usize, iz: usize| -> usize { (iz * ny + iy) * nx + ix };

        for iz in 0..nz {
            let z = z0 + dz * iz as f64;
            crate::bind(&mut env, "z", z);
            for iy in 0..ny {
                let y = y0 + dy * iy as f64;
                crate::bind(&mut env, "y", y);
                for ix in 0..nx {
                    let x = x0 + dx * ix as f64;
                    crate::bind(&mut env, "x", x);
                    let val = eval(&self.expr, &env)
                        .ok()
                        .filter(|v| v.is_finite())
                        .map(|v| v - iso)
                        .unwrap_or(f64::NAN);
                    field[idx3(ix, iy, iz)] = val;
                }
            }
        }

        // Cube corner offsets (bit 0 = x, bit 1 = y, bit 2 = z) and 12 cube edges
        const CORNERS: [[usize; 3]; 8] = [
            [0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
            [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1],
        ];
        const EDGES: [[usize; 2]; 12] = [
            [0, 1], [2, 3], [4, 5], [6, 7], // x-edges
            [0, 2], [1, 3], [4, 6], [5, 7], // y-edges
            [0, 4], [1, 5], [2, 6], [3, 7], // z-edges
        ];

        let cx = nx - 1;
        let cy = ny - 1;
        let cz = nz - 1;
        let cell_idx = |ix: usize, iy: usize, iz: usize| -> usize { (iz * cy + iy) * cx + ix };
        let mut cell_vertex: Vec<Option<u32>> = vec![None; cx * cy * cz];
        let mut vertices: Vec<[f64; 3]> = Vec::new();
        let mut normals: Vec<[f64; 3]> = Vec::new();
        let mut bmin = [f64::INFINITY; 3];
        let mut bmax = [f64::NEG_INFINITY; 3];

        // 1. Place one smooth Surface Nets vertex in every sign-changing voxel
        for iz in 0..cz {
            for iy in 0..cy {
                for ix in 0..cx {
                    let mut vals = [0.0; 8];
                    let mut mask = 0u8;
                    let mut ok = true;
                    for c in 0..8 {
                        let [ox, oy, oz] = CORNERS[c];
                        let v = field[idx3(ix + ox, iy + oy, iz + oz)];
                        if !v.is_finite() {
                            ok = false;
                            break;
                        }
                        vals[c] = v;
                        if v < 0.0 {
                            mask |= 1 << c;
                        }
                    }
                    if !ok || mask == 0 || mask == 0xFF {
                        continue;
                    }

                    let mut sum = [0.0; 3];
                    let mut count = 0.0;
                    for &[a, b] in &EDGES {
                        let va = vals[a];
                        let vb = vals[b];
                        if (va < 0.0) != (vb < 0.0) {
                            let t = (va / (va - vb)).clamp(0.0, 1.0);
                            let ca = CORNERS[a];
                            let cb = CORNERS[b];
                            sum[0] += x0 + dx * (ix as f64 + ca[0] as f64 + t * (cb[0] as f64 - ca[0] as f64));
                            sum[1] += y0 + dy * (iy as f64 + ca[1] as f64 + t * (cb[1] as f64 - ca[1] as f64));
                            sum[2] += z0 + dz * (iz as f64 + ca[2] as f64 + t * (cb[2] as f64 - ca[2] as f64));
                            count += 1.0;
                        }
                    }
                    if count < 1.0 {
                        continue;
                    }
                    let pt = [sum[0] / count, sum[1] / count, sum[2] / count];
                    // Gradient normal from finite difference of the scalar field
                    let gx = (vals[1] + vals[3] + vals[5] + vals[7]) - (vals[0] + vals[2] + vals[4] + vals[6]);
                    let gy = (vals[2] + vals[3] + vals[6] + vals[7]) - (vals[0] + vals[1] + vals[4] + vals[5]);
                    let gz = (vals[4] + vals[5] + vals[6] + vals[7]) - (vals[0] + vals[1] + vals[2] + vals[3]);
                    let nrm = normalize3([gx / dx, gy / dy, gz / dz]);

                    let vid = vertices.len() as u32;
                    for k in 0..3 {
                        bmin[k] = bmin[k].min(pt[k]);
                        bmax[k] = bmax[k].max(pt[k]);
                    }
                    vertices.push(pt);
                    normals.push(nrm);
                    cell_vertex[cell_idx(ix, iy, iz)] = Some(vid);
                }
            }
        }

        // 2. Emit 2 oriented triangles (1 quad) for every interior grid edge with a sign change
        let mut indices: Vec<u32> = Vec::new();
        let mut emit_quad = |v0: Option<u32>, v1: Option<u32>, v2: Option<u32>, v3: Option<u32>, flip: bool| {
            if let (Some(a), Some(b), Some(c), Some(d)) = (v0, v1, v2, v3) {
                if flip {
                    indices.extend_from_slice(&[a, d, c, a, c, b]);
                } else {
                    indices.extend_from_slice(&[a, b, c, a, c, d]);
                }
            }
        };

        // X-directed interior edges
        for iz in 1..cz {
            for iy in 1..cy {
                for ix in 0..cx {
                    let va = field[idx3(ix, iy, iz)];
                    let vb = field[idx3(ix + 1, iy, iz)];
                    if va.is_finite() && vb.is_finite() && (va < 0.0) != (vb < 0.0) {
                        emit_quad(
                            cell_vertex[cell_idx(ix, iy - 1, iz - 1)],
                            cell_vertex[cell_idx(ix, iy, iz - 1)],
                            cell_vertex[cell_idx(ix, iy, iz)],
                            cell_vertex[cell_idx(ix, iy - 1, iz)],
                            va >= 0.0,
                        );
                    }
                }
            }
        }
        // Y-directed interior edges
        for iz in 1..cz {
            for iy in 0..cy {
                for ix in 1..cx {
                    let va = field[idx3(ix, iy, iz)];
                    let vb = field[idx3(ix, iy + 1, iz)];
                    if va.is_finite() && vb.is_finite() && (va < 0.0) != (vb < 0.0) {
                        emit_quad(
                            cell_vertex[cell_idx(ix - 1, iy, iz - 1)],
                            cell_vertex[cell_idx(ix - 1, iy, iz)],
                            cell_vertex[cell_idx(ix, iy, iz)],
                            cell_vertex[cell_idx(ix, iy, iz - 1)],
                            va >= 0.0,
                        );
                    }
                }
            }
        }
        // Z-directed interior edges
        for iz in 0..cz {
            for iy in 1..cy {
                for ix in 1..cx {
                    let va = field[idx3(ix, iy, iz)];
                    let vb = field[idx3(ix, iy, iz + 1)];
                    if va.is_finite() && vb.is_finite() && (va < 0.0) != (vb < 0.0) {
                        emit_quad(
                            cell_vertex[cell_idx(ix - 1, iy - 1, iz)],
                            cell_vertex[cell_idx(ix, iy - 1, iz)],
                            cell_vertex[cell_idx(ix, iy, iz)],
                            cell_vertex[cell_idx(ix - 1, iy, iz)],
                            va >= 0.0,
                        );
                    }
                }
            }
        }

        if !bmin[0].is_finite() {
            bmin = [x0, y0, z0];
            bmax = [x1, y1, z1];
        }
        let vertex_count = vertices.len();
        let triangle_count = indices.len() / 3;
        Mesh3DData {
            vertices,
            normals,
            indices,
            grid_dims: None,
            bounds_min: bmin,
            bounds_max: bmax,
            scalar_min: bmin[2],
            scalar_max: bmax[2],
            vertex_count,
            triangle_count,
        }
    }
}

// --- Math helpers ---

fn ordered_pair(a: f64, b: f64) -> (f64, f64) {
    if a < b { (a, b) } else { (b, a + 1.0) }
}

fn lerp(a: f64, b: f64, i: usize, n: usize) -> f64 {
    if n <= 1 { a } else { a + (b - a) * (i as f64) / ((n - 1) as f64) }
}

fn pt_finite(p: [f64; 3]) -> bool {
    p[0].is_finite() && p[1].is_finite() && p[2].is_finite()
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn normalize3(a: [f64; 3]) -> [f64; 3] {
    let len = norm3(a);
    if len > 1e-12 && len.is_finite() {
        [a[0] / len, a[1] / len, a[2] / len]
    } else {
        [0.0, 0.0, 1.0]
    }
}

fn finite_diff_1d(prev: f64, curr: f64, next: f64, h: f64) -> f64 {
    if h.abs() < 1e-12 {
        return 0.0;
    }
    if prev.is_finite() && next.is_finite() {
        (next - prev) / (2.0 * h)
    } else if next.is_finite() {
        (next - curr) / h
    } else if prev.is_finite() {
        (curr - prev) / h
    } else {
        0.0
    }
}

fn tangent_diff(prev: [f64; 3], curr: [f64; 3], next: [f64; 3], h: f64) -> [f64; 3] {
    if h.abs() < 1e-12 {
        return [1.0, 0.0, 0.0];
    }
    if pt_finite(prev) && pt_finite(next) {
        scale3(sub3(next, prev), 1.0 / (2.0 * h))
    } else if pt_finite(next) {
        scale3(sub3(next, curr), 1.0 / h)
    } else if pt_finite(prev) {
        scale3(sub3(curr, prev), 1.0 / h)
    } else {
        [1.0, 0.0, 0.0]
    }
}

fn compute_robust_bounds(vals: &mut [f64]) -> (f64, f64, f64) {
    if vals.is_empty() {
        return (-1.0, 1.0, 2.0);
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    let mut lo = vals[(n as f64 * 0.02) as usize];
    let mut hi = vals[((n as f64 * 0.98) as usize).min(n - 1)];
    let span = (hi - lo).max(1e-6);
    if lo - vals[0] <= span * 1.5 {
        lo = vals[0];
    }
    if vals[n - 1] - hi <= span * 1.5 {
        hi = vals[n - 1];
    }
    if (hi - lo).abs() < 1e-9 {
        lo -= 1.0;
        hi += 1.0;
    }
    (lo, hi, (hi - lo).max(1e-6))
}
