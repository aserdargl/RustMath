use rustmath_core::{SymbolicOperation::*, SymbolicProof, ode_proof};
use rustmath_lean::verify_lean4_code;

const GENERAL: &[&str] = &[
    "y' + 2y = 0",
    "y' + y = x",
    "y' + y = exp(x)",
    "y' + 0.1*y = 0",
    "y'' + y = 0",
    "y'' - 3y' + 2y = 0",
    "y'' + 4y' + 4y = 0",
    "y'' + 2y' + 5y = 0",
    "y'' + y = sin(x)",
    "y''' - y' = 0",
    "y'' - 2y = 0",
    "y' = x*y",
    "y' = cos(x)*y",
    "y' = y^2",
    "y' = 1 + y^2",
    "y' = y*(1-y)",
    "y' = x/y",
    "y' + y/x = 1",
    "x^2*y'' - 2y = 0",
];
const INITIAL: &[(&str, &[&str])] = &[
    ("y' + 2y = 0", &["y(0)=3"]),
    ("y' + y = x", &["y(0)=1/3"]),
    ("y'' + y = 0", &["y(0)=1", "y'(0)=0"]),
    ("y'' - 3y' + 2y = 0", &["y(0)=0", "y'(0)=1"]),
    ("y' = y^2", &["y(0)=1"]),
];

/// Join theorems into one file, so Mathlib is loaded once.
fn join(proofs: &[SymbolicProof]) -> String {
    let mut imports = std::collections::BTreeSet::new();
    let mut body = String::new();
    for (i, p) in proofs.iter().enumerate() {
        let (head, tail) = p.theorem.split_once("open Real").unwrap();
        imports.extend(head.lines().filter(|l| l.starts_with("import")).map(str::to_owned));
        body.push_str(&tail.replace("theorem rustmath_", &format!("theorem t{i}_")));
    }
    format!("{}\nopen Real\n{body}", imports.into_iter().collect::<Vec<_>>().join("\n"))
}
fn accept(proofs: &[SymbolicProof]) {
    let code = join(proofs);
    let r = verify_lean4_code(&code);
    assert!(r.available && r.verified, "{code}\n{}", r.raw_output);
}

#[test]
fn theorem_states_the_whole_problem() {
    let p = ode_proof("y'' + y = 0", None, &["y(0)=1", "y'(0)=1/3"]).unwrap();
    assert_eq!(p.theorem.matches("HasDerivAt (fun").count(), 2, "{}", p.theorem);
    assert!(p.theorem.contains("(0 : ℝ) = (1 : ℝ)"), "{}", p.theorem);
    assert!(p.theorem.contains("(0 : ℝ) = ((1 : ℝ) / (3 : ℝ))"), "{}", p.theorem);
    assert!(p.hypotheses.is_empty() && !p.theorem.contains("sorry"));
    let p = ode_proof("y' = y^2", None, &[]).unwrap();
    assert_eq!(p.hypotheses.len(), 1, "{:?}", p.hypotheses);
}

#[test]
fn unsupported_problems_are_refused() {
    // Airy functions have no Mathlib derivative here; the last input is not an ODE.
    for s in ["y'' = x*y", "y = x"] {
        assert!(ode_proof(s, None, &[]).is_err(), "{s}");
    }
    assert!(ode_proof("y' = y", None, &["z(0)=1", "y(0)=1"]).is_err());
}

#[test]
fn provable_conditions_are_not_hypotheses() {
    let p = rustmath_core::symbolic_proof("1/(1+x^2)", "x", Integral).unwrap();
    assert!(p.hypotheses.is_empty());
    let p = rustmath_core::conditional_symbolic_proof("tan(x)", "x", Derivative).unwrap();
    assert_eq!(p.hypotheses, ["(Real.cos x) ≠ 0"]);
    assert!(rustmath_core::symbolic_proof("tan(x)", "x", Derivative).is_err());
    assert!(rustmath_core::symbolic_proof("1/(x^2-1)", "x", Simplify).is_err());
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn general_solutions_verify() {
    let proofs: Vec<_> = GENERAL
        .iter()
        .map(|s| ode_proof(s, None, &[]).unwrap_or_else(|e| panic!("{s}: {e}")))
        .collect();
    accept(&proofs);
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn initial_value_problems_verify() {
    let proofs: Vec<_> = INITIAL
        .iter()
        .map(|(s, ics)| ode_proof(s, None, ics).unwrap_or_else(|e| panic!("{s}: {e}")))
        .collect();
    accept(&proofs);
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn exponential_tangent_and_positive_denominators_verify() {
    use rustmath_core::{conditional_symbolic_proof as conditional, symbolic_proof as total};
    accept(&[
        total("x*exp(x)", "x", Integral).unwrap(),
        total("e^(2x)", "x", Derivative).unwrap(),
        total("1/(1+x^2)", "x", Integral).unwrap(),
        total("sqrt(1+x^2)", "x", Derivative).unwrap(),
        conditional("tan(x)", "x", Derivative).unwrap(),
        conditional("x^-2", "x", Derivative).unwrap(),
        rustmath_core::symbolic_proof::definite_integral("1/(1+x^2)", "x", 0, 1).unwrap(),
    ]);
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn wrong_solution_or_initial_value_is_rejected() {
    let p = ode_proof("y' + 2y = 0", None, &["y(0)=3"]).unwrap();
    let wrong_value = p.theorem.replace("(0 : ℝ) = (3 : ℝ)", "(0 : ℝ) = (4 : ℝ)");
    assert_ne!(wrong_value, p.theorem);
    let q = ode_proof("y' + 2y = 0", None, &[]).unwrap();
    let wrong_equation = q.theorem.replace("((2 : ℝ) * (C1", "((3 : ℝ) * (C1");
    assert_ne!(wrong_equation, q.theorem, "{}", q.theorem);
    for code in [wrong_value, wrong_equation] {
        let r = verify_lean4_code(&code);
        assert!(r.available && !r.verified, "{code}");
        assert!(r.raw_output.contains("goal not proved"), "{}", r.raw_output);
    }
}

#[test]
fn implicit_theorem_includes_partials_and_level() {
    let p = ode_proof("y'=x/(1+y^2)", None, &["y(0)=1"]).unwrap();
    assert_eq!(p.theorem.matches("HasDerivAt (fun").count(), 2);
    assert!(p.theorem.contains("rustmath_implicit") && !p.theorem.contains("sorry"));
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn regular_implicit_branch_verifies() {
    accept(&[ode_proof("y'=x/(1+y^2)", None, &["y(0)=1"]).unwrap()]);
}

#[test]
fn singular_level_rejects_ambiguous_branches() {
    assert!(rustmath_core::singular_branch_proof("x", "x", 2).is_err());
    assert!(rustmath_core::singular_branch_proof("1/x", "x", 3).is_err());
    assert!(rustmath_core::singular_branch_proof("x^2-1", "x", 3).unwrap().theorem.contains("∃!"));
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn singular_level_verifies() {
    accept(&[rustmath_core::singular_branch_proof("x^2-1", "x", 3).unwrap()]);
}
