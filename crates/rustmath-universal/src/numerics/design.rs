//! Finite scenario, sparse integer, nonlinear and conic minimization.
use super::*;
use batch::dot;
mod barrier;
mod discrete;
mod nonlinear;
pub use barrier::{Cone, interior};
pub use discrete::{Incumbent, LinearRow, MixedModel, Variable};
pub use nonlinear::{adjoint, sqp};
fn matrix(s: &str) -> Run<Vec<Vec<f64>>> {
    let a = s.split('|').map(vector).collect::<Run<Vec<_>>>()?;
    if a.iter().any(|r| r.len() != a[0].len()) {
        return Err(syntax());
    }
    Ok(a)
}
fn good(x: &[f64]) -> bool {
    x.iter().all(|x| x.is_finite())
}
fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0f64, |a, &v| a.hypot(v))
}
fn report(a: &mut Answer, x: Vec<f64>, value: f64, info: Vec<f64>, op: &str) -> Run {
    a.value = Some(finite(value)?);
    rows(a, vec![x, vec![value], info], op)?;
    a.result = format!("{} → {value}", a.result);
    Ok(())
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    match op {
        "milp" | "robust" | "stochastic" => discrete::command(op, args, a),
        "interior" | "socp" | "sdp" => barrier::command(op, args, a),
        _ => nonlinear::command(op, args, a),
    }
}
