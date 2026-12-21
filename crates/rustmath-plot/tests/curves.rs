use std::collections::HashMap;

use rustmath_plot::{sample_plot_curve, DiscontinuityKind, PlotCurveData};

fn curve(text: &str, x_min: f64, x_max: f64, samples: usize) -> PlotCurveData {
    sample_plot_curve(text, "x", x_min, x_max, samples, HashMap::new(), &[]).unwrap()
}

#[test]
fn steps_are_breaks_and_not_slopes() {
    // Many steps on a tall axis: each one is small compared with the plot.
    for (text, x_min, x_max, steps) in [("floor(x)", -10.0, 10.0, 19), ("floor(x)", 0.5, 100.5, 100), ("x+0.1*floor(x)", 0.5, 5.5, 5)] {
        let data = curve(text, x_min, x_max, 600);
        assert!(data.segments.len() > steps, "{text}: {}", data.segments.len());
        for segment in &data.segments {
            for w in segment.windows(2) {
                let rise = (w[1][1] - w[0][1]).abs();
                assert!(rise <= 1.0001 * (w[1][0] - w[0][0]).abs() + 1e-6, "{text}: {w:?}");
            }
        }
    }
}

#[test]
fn smooth_curves_stay_whole() {
    for (text, x_min, x_max) in [
        ("sin(20*x)", -10.0, 10.0),
        ("atan(100*x)", -5.0, 5.0),
        ("exp(x)", -5.0, 5.0),
        ("x^9", -10.0, 10.0),
        ("abs(x)", -3.0, 3.0),
        ("sqrt(abs(x))", -3.0, 3.0),
        ("x*sin(x)", -50.0, 50.0),
        ("1000000+0.001*x", -5.0, 5.0),
        ("5", -5.0, 5.0),
        ("exp(-100*x^2)", -10.0, 10.0),
    ] {
        let data = curve(text, x_min, x_max, 600);
        assert_eq!(data.segments.len(), 1, "{text}: {:?}", data.discontinuities);
    }
}

#[test]
fn large_values_are_drawn() {
    let data = curve("exp(x)", 0.0, 40.0, 600);
    assert_eq!(data.segments.len(), 1);
    let last = data.segments[0].last().unwrap();
    assert!(last[0] == 40.0 && last[1] > 2e17, "{last:?}");
}

#[test]
fn reversed_limits_describe_the_same_range() {
    let (forward, reversed) = (curve("x^2", -2.0, 3.0, 50), curve("x^2", 3.0, -2.0, 50));
    assert_eq!(forward.xs, reversed.xs);
}

#[test]
fn poles_are_still_asymptotes() {
    for text in ["1/x", "tan(x)"] {
        let data = curve(text, -2.0, 2.0, 200);
        assert!(data.discontinuities.iter().any(|d| d.kind != DiscontinuityKind::Jump), "{text}");
        assert!(data.segments.len() > 1);
    }
}
