//! Evaluate a formula exactly, write it as a Lean theorem and let Lean check it.
//!
//! cargo run -p rustmath-lean --example value_theorem -- "\frac{1}{3}+\frac{1}{6}"

use std::collections::HashMap;

use rustmath_core::{evaluate_latex, lean4_value_theorem};
use rustmath_lean::verify_lean4_code;

fn main() {
    let source = std::env::args()
        .nth(1)
        .unwrap_or_else(|| r"\frac{1}{3}+\frac{1}{6}".to_string());
    let value = match evaluate_latex(&source, &HashMap::new()) {
        Ok(v) => v,
        Err(e) => return eprintln!("cannot evaluate: {e}"),
    };
    println!("{source} = {value}  ({:?})", value.exactness());

    let code = match lean4_value_theorem(&source, &value, "rustmath_value") {
        Ok(code) => code,
        Err(e) => return eprintln!("no Lean theorem: {e}"),
    };
    println!("\n{code}");

    let result = verify_lean4_code(&code);
    if !result.available {
        println!("Lean is not installed: {}", result.messages.join("; "));
    } else if result.verified {
        println!("Lean verified the theorem.");
    } else {
        println!("Lean rejected the theorem:\n{}", result.raw_output);
    }
}
