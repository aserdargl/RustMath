//! # rustmath-lean
//!
//! Checks Lean 4 / Mathlib code with a local Lean installation.
//!
//! `rustmath-core` only *translates*: it turns formulas into Lean text
//! (`to_lean4`, `generate_lean4_theorem`, `steps_to_lean4_calc`,
//! `lean4_value_theorem`). This crate *runs* Lean on that text. Lean itself is
//! not bundled: it must be installed (`elan`, `lean`, and for Mathlib a Lake
//! project). When Lean is missing, [`verify_lean4_code`] returns
//! `available: false` instead of failing.
//!
//! ```no_run
//! use rustmath_core::{evaluate_latex, lean4_value_theorem};
//! use rustmath_lean::verify_lean4_code;
//!
//! let value = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &Default::default()).unwrap();
//! let code = lean4_value_theorem(r"\frac{1}{3}+\frac{1}{6}", &value, "half").unwrap();
//! let result = verify_lean4_code(&code);
//! println!("verified: {}", result.verified);
//! ```

mod verify;

pub use verify::{Lean4VerifyResult, verify_lean4_code, warmup_lean4_server};

/// Translate a formula with `rustmath-core`, then check the theorem with Lean.
///
/// Convenience for the common "build theorem, then verify" step.
pub fn verify_theorem(list: &rustmath_core::MathList, theorem_name: &str) -> Lean4VerifyResult {
    verify_lean4_code(&rustmath_core::generate_lean4_theorem(list, theorem_name))
}

/// Generate a Lean 4 `calc` proof from step-by-step CAS steps and verify it with Lean.
/// Returns `(lean_code, verify_result)`.
pub fn verify_steps_lean4(
    steps: &[rustmath_core::SolutionStep],
    theorem_name: &str,
) -> (String, Lean4VerifyResult) {
    let code = rustmath_core::steps_to_lean4_calc(steps, theorem_name);
    let res = verify_lean4_code(&code);
    (code, res)
}
