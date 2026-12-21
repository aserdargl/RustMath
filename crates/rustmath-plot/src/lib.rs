//! # rustmath-plot
//!
//! Turns formulas into numbers you can draw: sampled 2D curves (with
//! discontinuity and asymptote detection) and 3D surfaces, parametric curves,
//! vector fields and implicit surfaces. It produces data only; drawing is left
//! to the host program.
//!
//! All results are approximate (`f64` samples).
//!
//! ```
//! use std::collections::HashMap;
//! let curve = rustmath_plot::sample_plot_curve("x^2", "x", -1.0, 1.0, 50, HashMap::new(), &[]).unwrap();
//! assert!(!curve.xs.is_empty());
//! ```

mod carbonplot;
mod curve;
mod surface;

pub use carbonplot::{
    to_carbonplot_2d_entry, to_carbonplot_2d_request, to_carbonplot_3d_curve_request,
    to_carbonplot_3d_surface_request, to_carbonplot_3d_vector_field_request,
};
#[cfg(feature = "carbonplot")]
pub use carbonplot::{create_carbonplot_scene3d, prepare_carbonplot_2d};

pub use curve::{
    BatchPlotRequest, DiscontinuityKind, PlotCurveData, PlotDiscontinuity, PlotSampler,
    sample_plot_curve, sample_plot_curves_batch,
};
pub use surface::{
    ContourLevel, Curve3DData, ImplicitSurface3DSampler, Mesh3DData, ParametricCurve3DSampler,
    ParametricSurfaceSampler, Streamline3DData, SurfaceSampler, VectorArrow3D, VectorField3DData,
    VectorField3DSampler,
};

// Reuse variable keys in dense sampling loops instead of allocating a String per point.
fn bind<T>(env: &mut std::collections::HashMap<String,T>, name: &str, value: T) {
    if let Some(slot) = env.get_mut(name) {
        *slot = value;
    } else {
        env.insert(name.to_owned(), value);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn differential_binding_is_reserved() {
        let vars = std::collections::HashMap::from([("d".to_owned(), 2.0)]);
        assert!(crate::PlotSampler::compile("d*x", "x", vars, &[]).is_err());
    }

    #[test]
    fn sample_2d_curve_detects_asymptote_and_batch_samples() {
        let inv = sample_plot_curve("1 / x", "x", -2.0, 2.0, 200, HashMap::new(), &[]).unwrap();
        assert!(!inv.discontinuities.is_empty());
        assert!(inv
            .discontinuities
            .iter()
            .any(|d| matches!(d.kind, DiscontinuityKind::Asymptote | DiscontinuityKind::Hole)));

        let reqs = vec![
            BatchPlotRequest {
                id: Some("sq".into()),
                text: "x^2".into(),
                var_name: "x".into(),
                x_min: -1.0,
                x_max: 1.0,
                num_samples: 30,
                vars: HashMap::new(),
                aliases: Vec::new(),
            },
            BatchPlotRequest {
                id: Some("sin".into()),
                text: "sin(x)".into(),
                var_name: "x".into(),
                x_min: 0.0,
                x_max: std::f64::consts::PI,
                num_samples: 30,
                vars: HashMap::new(),
                aliases: Vec::new(),
            },
        ];
        let batch = sample_plot_curves_batch(&reqs);
        assert_eq!(batch.len(), 2);
        assert!(batch[0].as_ref().is_ok_and(|c| c.xs.len() >= 30));
        assert!(batch[1].as_ref().is_ok_and(|c| c.xs.len() >= 30));
    }

    #[test]
    fn sample_3d_surface_parametric_vector_field_and_implicit() {
        let surf = SurfaceSampler::compile("x^2 - y^2", "x", "y", HashMap::new(), &[]).unwrap();
        let mesh = surf.sample_grid(-1.0, 1.0, -1.0, 1.0, 8, 8);
        assert_eq!(mesh.grid_dims, Some([8, 8]));
        assert!(!mesh.vertices.is_empty());

        let p_surf = ParametricSurfaceSampler::compile(
            "cos(u)",
            "sin(u)",
            "v",
            "u",
            "v",
            HashMap::new(),
            &[],
        )
        .unwrap();
        let p_mesh = p_surf.sample_grid(0.0, std::f64::consts::TAU, -1.0, 1.0, 8, 4);
        assert!(!p_mesh.indices.is_empty());

        let vf = VectorField3DSampler::compile("-y", "x", "0.5", HashMap::new(), &[]).unwrap();
        let vf_data = vf.sample_grid([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0], 3, 3, 3);
        assert_eq!(vf_data.arrows.len(), 27);

        let imp =
            ImplicitSurface3DSampler::compile("x^2 + y^2 + z^2 = 1", HashMap::new(), &[]).unwrap();
        let imp_mesh = imp.sample_mesh([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5], 8, 8, 8, 0.0);
        assert!(!imp_mesh.vertices.is_empty());
    }
}
