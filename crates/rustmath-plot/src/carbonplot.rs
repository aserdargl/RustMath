//! Bridge between `rustmath-plot` formula samplers and **CarbonPlot** (`carbonplot-core`).
//!
//! Keeps `rustmath-plot` as the symbolic-to-numeric sampling layer and produces
//! ready-to-render JSON scene requests (and, with `--features carbonplot`, direct
//! `carbonplot_core` scene objects) for 2D curves, 3D surfaces, 3D curves, and vector fields.

use serde_json::{json, Value};

use crate::curve::PlotCurveData;
use crate::surface::{Curve3DData, Mesh3DData, VectorField3DData};

fn f64_slice_to_json_array(vals: &[f64]) -> Vec<Value> {
    vals.iter()
        .map(|&v| {
            if v.is_finite() {
                json!(v)
            } else {
                Value::Null
            }
        })
        .collect()
}

/// Convert a sampled 2D [`PlotCurveData`] into a CarbonPlot `entries[]` item.
pub fn to_carbonplot_2d_entry(curve: &PlotCurveData, name: &str, index: usize) -> Value {
    let id = curve
        .id
        .clone()
        .unwrap_or_else(|| format!("rustmath_series_{index}"));
    json!({
        "id": id,
        "name": name,
        "kind": "series",
        "x": f64_slice_to_json_array(&curve.xs),
        "y": f64_slice_to_json_array(&curve.ys),
        "style": {
            "line_width": 2.0
        }
    })
}

/// Build a complete CarbonPlot 2D `main_plot::prepare` request from one or more sampled curves.
pub fn to_carbonplot_2d_request(curves: &[(&PlotCurveData, &str)], title: Option<&str>) -> Value {
    let entries: Vec<Value> = curves
        .iter()
        .enumerate()
        .map(|(i, (c, name))| to_carbonplot_2d_entry(c, name, i))
        .collect();

    let mut req = json!({
        "config": {
            "plot_type": 0,
            "legend_style": "carbonplot"
        },
        "entries": entries
    });
    if let Some(t) = title {
        req["config"]["title"] = json!(t);
    }
    req
}

/// Build a CarbonPlot `Scene3D` JSON request for a 3D parametric curve [`Curve3DData`].
pub fn to_carbonplot_3d_curve_request(curve: &Curve3DData, name: &str) -> Value {
    let points: Vec<Value> = curve
        .xs
        .iter()
        .zip(curve.ys.iter())
        .zip(curve.zs.iter())
        .map(|((&x, &y), &z)| {
            if x.is_finite() && y.is_finite() && z.is_finite() {
                json!([x, y, z])
            } else {
                Value::Null
            }
        })
        .collect();
    json!({
        "mode": "lines",
        "series": [{
            "name": name,
            "points": points
        }]
    })
}

/// Build a CarbonPlot `Scene3D` JSON request for a 3D surface [`Mesh3DData`].
///
/// When `mesh.grid_dims` is present (`[nx, ny]`), emits a structured `"matrix"` +
/// `"x_labels"` / `"y_labels"` surface request; otherwise emits `"series"` points.
pub fn to_carbonplot_3d_surface_request(mesh: &Mesh3DData, name: &str) -> Value {
    if let Some([nx, ny]) = mesh.grid_dims
        && nx >= 2 && ny >= 2 && mesh.vertices.len() == nx * ny {
            let x_labels: Vec<String> = (0..nx)
                .map(|ix| format!("{:.6}", mesh.vertices[ix][0]))
                .collect();
            let y_labels: Vec<String> = (0..ny)
                .map(|iy| format!("{:.6}", mesh.vertices[iy * nx][1]))
                .collect();
            // matrix[row][col] where row = y index, col = x index (row-major: iy * nx + ix)
            let mut matrix = Vec::with_capacity(ny);
            for iy in 0..ny {
                let mut row = Vec::with_capacity(nx);
                for ix in 0..nx {
                    let z = mesh.vertices[iy * nx + ix][2];
                    row.push(if z.is_finite() { json!(z) } else { Value::Null });
                }
                matrix.push(row);
            }
            return json!({
                "mode": "surface",
                "matrix": matrix,
                "x_labels": x_labels,
                "y_labels": y_labels
            });
        }

    let points: Vec<Value> = mesh
        .vertices
        .iter()
        .map(|&[x, y, z]| {
            if x.is_finite() && y.is_finite() && z.is_finite() {
                json!([x, y, z])
            } else {
                Value::Null
            }
        })
        .collect();
    json!({
        "mode": "points",
        "series": [{
            "name": name,
            "points": points
        }]
    })
}

/// Build a CarbonPlot `Scene3D` JSON request for a 3D vector field [`VectorField3DData`].
pub fn to_carbonplot_3d_vector_field_request(field: &VectorField3DData, name: &str) -> Value {
    let mut points: Vec<Value> = Vec::with_capacity(field.arrows.len() * 3);
    for arrow in &field.arrows {
        let [ox, oy, oz] = arrow.origin;
        let [vx, vy, vz] = arrow.vector;
        let tip = [ox + vx, oy + vy, oz + vz];
        if ox.is_finite() && oy.is_finite() && oz.is_finite() && tip.iter().all(|v| v.is_finite()) {
            points.push(json!([ox, oy, oz]));
            points.push(json!(tip));
            points.push(Value::Null);
        }
    }
    json!({
        "mode": "lines",
        "series": [{
            "name": name,
            "points": points
        }]
    })
}

#[cfg(feature = "carbonplot")]
pub fn prepare_carbonplot_2d(
    curves: &[(&PlotCurveData, &str)],
    title: Option<&str>,
) -> Result<Value, String> {
    let req = to_carbonplot_2d_request(curves, title);
    carbonplot_core::main_plot::prepare(&req).map_err(|e| e.to_string())
}

#[cfg(feature = "carbonplot")]
pub fn create_carbonplot_scene3d(
    request: &Value,
) -> Result<carbonplot_core::scene3d::Scene3D, String> {
    carbonplot_core::scene3d::Scene3D::new(&request.to_string()).map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::*;
    use crate::curve::sample_plot_curve;
    use crate::surface::{ParametricCurve3DSampler, SurfaceSampler};

    #[test]
    fn carbonplot_json_requests_are_well_formed() {
        let curve = sample_plot_curve("x^2", "x", -2.0, 2.0, 20, HashMap::new(), &[]).unwrap();
        let req2d = to_carbonplot_2d_request(&[(&curve, "y = x^2")], Some("Parabola"));
        assert_eq!(req2d["config"]["plot_type"], 0);
        assert_eq!(req2d["entries"].as_array().unwrap().len(), 1);

        let surf = SurfaceSampler::compile("x^2 + y^2", "x", "y", HashMap::new(), &[]).unwrap();
        let mesh = surf.sample_grid(-1.0, 1.0, -1.0, 1.0, 6, 6);
        let req_surf = to_carbonplot_3d_surface_request(&mesh, "Paraboloid");
        assert_eq!(req_surf["mode"], "surface");
        assert_eq!(req_surf["matrix"].as_array().unwrap().len(), 6);

        let c3d = ParametricCurve3DSampler::compile("cos(t)", "sin(t)", "t", "t", HashMap::new(), &[]).unwrap();
        let c3d_data = c3d.sample(0.0, std::f64::consts::PI, 15);
        let req_c3d = to_carbonplot_3d_curve_request(&c3d_data, "Helix");
        assert_eq!(req_c3d["mode"], "lines");
        assert_eq!(req_c3d["series"][0]["points"].as_array().unwrap().len(), 15);
    }

    #[cfg(feature = "carbonplot")]
    #[test]
    fn carbonplot_core_live_integration_2d_and_3d() {
        let curve = sample_plot_curve("sin(x)", "x", 0.0, 6.28, 40, HashMap::new(), &[]).unwrap();
        let prepared = prepare_carbonplot_2d(&[(&curve, "sin(x)")], Some("Sine")).unwrap();
        assert_eq!(prepared["result"]["analysis"]["series"][0]["name"], "sin(x)");

        let surf = SurfaceSampler::compile("x^2 - y^2", "x", "y", HashMap::new(), &[]).unwrap();
        let mesh = surf.sample_grid(-1.0, 1.0, -1.0, 1.0, 5, 5);
        let req_surf = to_carbonplot_3d_surface_request(&mesh, "Saddle");
        let scene = create_carbonplot_scene3d(&req_surf).unwrap();
        let cam = scene.camera_json();
        assert!(!cam.is_empty());
    }
}
