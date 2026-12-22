//! Independent reference values for variable-coefficient PDEs.
use rustmath_core::{
    eval,
    pde::{pdsolve, pdsolve_at},
};
use std::f64::consts::PI;

#[path = "variable_coefficient_pde/canonical.rs"]
mod canonical;
#[path = "variable_coefficient_pde/characteristics.rs"]
mod characteristics;
#[path = "variable_coefficient_pde/geometry.rs"]
mod geometry;
#[path = "variable_coefficient_pde/numeric.rs"]
mod numeric;
#[path = "variable_coefficient_pde/reductions.rs"]
mod reductions;
#[path = "variable_coefficient_pde/separation.rs"]
mod separation;
#[path = "variable_coefficient_pde/time.rs"]
mod time;

fn exact(eq: &str, cs: &[&str], env: &[(&str, f64)], want: f64) {
    let s = pdsolve(eq, cs).unwrap_or_else(|e| panic!("{eq} {cs:?}: {e}"));
    let value = eval(s.rhs(), &env.iter().map(|(k, v)| (k.to_string(), *v)).collect())
        .unwrap_or_else(|e| panic!("{eq} {}: {e}", s.to_latex()));
    assert!(
        (value - want).abs() < 2e-8 * (1. + want.abs()),
        "{eq} {cs:?} got {value} expected {want} ({})",
        s.to_latex()
    );
}
fn xt(eq: &str, cs: &[&str], want: f64) {
    exact(eq, cs, &[("x", 0.3), ("t", 0.2)], want)
}
