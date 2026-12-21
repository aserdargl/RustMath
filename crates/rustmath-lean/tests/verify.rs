use std::collections::HashMap;

use rustmath_core::{
    evaluate_latex, lean4_derivative_theorem, lean4_identity_theorem, lean4_value_theorem,
    parse_latex,
};
use rustmath_lean::{verify_lean4_code, verify_theorem};

/// The verifier must never panic, whether or not Lean is installed.
#[test]
fn verifier_reports_missing_lean_instead_of_panicking() {
    let res = verify_lean4_code("theorem t : 1 + 1 = 2 := rfl");
    if !res.available {
        assert!(!res.verified);
        assert!(!res.messages.is_empty());
    }
}

#[test]
#[ignore = "requires local Lean 4 + Mathlib project; run with `cargo test -p rustmath-lean -- --ignored`"]
fn exact_value_theorem_is_accepted_when_lean_is_installed() {
    let src = r"\frac{1}{3}+\frac{1}{6}";
    let value = evaluate_latex(src, &HashMap::new()).unwrap();
    let code = lean4_value_theorem(src, &value, "halves").unwrap();
    let res = verify_lean4_code(&code);
    if res.available {
        assert!(res.verified, "Lean rejected:\n{code}\n{}", res.raw_output);
    }
}

#[test]
#[ignore = "requires local Lean 4 + Mathlib project; run with `cargo test -p rustmath-lean -- --ignored`"]
fn verify_theorem_builds_and_checks_in_one_step() {
    let res = verify_theorem(&parse_latex("x + x = 2 x"), "double");
    assert!(res.available && res.verified, "{}",res.raw_output);
}

#[test]
fn incomplete_proof_never_verifies() {
    let result = verify_lean4_code("theorem unfinished : False := by sorry\n");
    assert!(!result.verified, "Lean accepted a proof containing sorry");
}

#[test]
#[ignore = "requires local Lean 4 + Mathlib project; run with `cargo test -p rustmath-lean -- --ignored`"]
fn identity_and_derivative_theorems_verify_when_lean_installed() {
    let id_code = lean4_identity_theorem("(x + 1)^2", "x^2 + 2*x + 1", "sq_sum_id").unwrap();
    let res_id = verify_lean4_code(&id_code);
    if res_id.available {
        assert!(res_id.verified, "Lean rejected identity:\n{id_code}\n{}", res_id.raw_output);
    }

    let deriv_code = lean4_derivative_theorem("x^3 + sin(x)", "x", "3*x^2 + cos(x)", "cubed_sin_deriv").unwrap();
    let res_deriv = verify_lean4_code(&deriv_code);
    if res_deriv.available {
        assert!(
            res_deriv.verified,
            "Lean rejected derivative:\n{deriv_code}\n{}",
            res_deriv.raw_output
        );
    }
}

#[test]
fn approximate_or_undefined_claims_are_rejected() {
    for s in ["sqrt(2)", "0/0", "x/x", "sqrt(-1)"] {
        assert!(rustmath_lean::verify_exact_value(s, "claim").is_err(), "{s}");
    }
}

#[test]
#[ignore = "requires local Lean 4 + Mathlib project"]
fn certify_exact_value_end_to_end() {
    let (code,result) = rustmath_lean::verify_exact_value("1/3+1/6","sum_half").unwrap();
    assert!(result.available && result.verified,"{code}\n{}",result.raw_output);
    let false_claim = lean4_value_theorem("1+1",&rustmath_core::Number::integer(3),"bad_sum").unwrap();
    let rejected = verify_lean4_code(&false_claim);
    assert!(rejected.available && !rejected.verified);
}

/// Lean exits with status 0 for all of these, yet none proves its claim.
#[test]
fn accepted_code_without_a_proof_never_verifies() {
    let sources = [
        "",
        "def x := 1\n",
        "axiom cheat : False\ntheorem t : 1 = 2 := cheat.elim\n",
        "set_option warn.sorry false\ntheorem t : 1 = 2 := by sorry\n",
    ];
    std::thread::scope(|scope| {
        for source in sources {
            scope.spawn(move || {
                let result = verify_lean4_code(source);
                assert!(!result.verified, "{source}\n{}", result.raw_output);
                assert!(!result.messages.is_empty(), "no reason given: {source}");
            });
        }
    });
}

#[test]
fn finished_proofs_verify_without_mathlib() {
    let source = "namespace A\ntheorem em' (p : Prop) : p ∨ ¬p := Classical.em p\nend A\ntheorem t : 1 + 1 = 2 := rfl";
    let result = verify_lean4_code(source);
    assert!(!result.available || result.verified, "{:?}", result.messages);
    // The audit's own queries stay out of the report.
    assert!(!result.raw_output.contains("axioms"), "{}", result.raw_output);
}
