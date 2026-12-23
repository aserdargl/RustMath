use rustmath_core::{SymbolicOperation::*, symbolic_proof};
use rustmath_lean::verify_lean4_code;

#[test]
fn domain_and_input_guards() {
    for s in ["x/x", "1/0", "sqrt(x)", "ln(x)", "x+(", "x^-2"] {
        assert!(symbolic_proof(s, "x", Simplify).is_err(), "{s}");
    }
    assert!(symbolic_proof("x", "x : False", Derivative).is_err());
}

fn examples() -> String {
    let mut out = String::new();
    for (i, (op, s)) in [
        (Simplify, "x+x"),
        (Expand, "(x+1)^3"),
        (Factor, "x^2-1"),
        (Derivative, "x^3+sin(x)"),
        (Integral, "x^2"),
        (Simplify, r"\sin^2(x)+\cos^2(x)"),
    ]
    .into_iter()
    .enumerate()
    {
        let proof = symbolic_proof(s, "x", op).unwrap();
        let (imports, body) = proof.theorem.split_once("theorem ").unwrap();
        if i == 0 {
            out.push_str(imports);
        }
        out.push_str("theorem ");
        out.push_str(&body.replace("rustmath_symbolic", &format!("example_{i}")));
    }
    out
}
#[test]
fn proofs_are_constructive() {
    let text = examples();
    assert!(!text.contains("sorry"));
    assert_eq!(text.matches("HasDerivAt (fun").count(), 2);
}
#[test]
#[ignore = "requires Lean and Mathlib"]
fn verify_all_symbolic_operations() {
    let code = examples();
    let r = verify_lean4_code(&code);
    assert!(r.available && r.verified, "{code}\n{}", r.raw_output);
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn modified_result_is_rejected() {
    let p = symbolic_proof("x+x", "x", Simplify).unwrap();
    let (claim, _) = p.theorem.split_once(" = ").unwrap();
    let r = verify_lean4_code(&format!("{claim} = (3:ℝ)*x := by ring\n"));
    assert!(
        r.available && !r.verified && r.raw_output.contains("unsolved goals"),
        "{}",
        r.raw_output
    );
}

#[test]
fn reject_impossible_conditions() {
    for s in ["1/(x-x)", "ln(-2)", "sqrt(-1)", "1/0"] {
        assert!(
            rustmath_core::conditional_symbolic_proof(s, "x", Simplify).is_err(),
            "{s}"
        );
    }
    let p = rustmath_core::conditional_symbolic_proof("x/x", "x", Simplify).unwrap();
    assert_eq!(p.hypotheses, ["x ≠ 0"]);
    assert_eq!(p.result_latex, "1");
}

#[test]
#[ignore = "requires Lean and Mathlib"]
fn verify_conditional_operations() {
    let mut out = String::new();
    for (i, (op, s)) in [
        (Simplify, "x/x"),
        (Simplify, "(x^2-1)/(x-1)"),
        (Simplify, "exp(ln(x))"),
        (Derivative, "ln(x)"),
        (Derivative, "sqrt(x)"),
        (Derivative, "arctan(x)"),
        (Derivative, "1/x"),
    ]
    .into_iter()
    .enumerate()
    {
        let p = rustmath_core::conditional_symbolic_proof(s, "x", op).unwrap();
        let (imports, body) = p.theorem.split_once("theorem ").unwrap();
        if i == 0 {
            out.push_str(imports);
        }
        out.push_str("theorem ");
        out.push_str(&body.replace("rustmath_symbolic", &format!("conditional_{i}")));
    }
    let r = verify_lean4_code(&out);
    assert!(r.available && r.verified, "{out}\n{}", r.raw_output);
}

fn extended() -> Vec<rustmath_core::SymbolicProof> {
    use rustmath_core::symbolic_proof::*;
    vec![
        symbolic_proof("speed^2", "speed", Derivative).unwrap(),
        symbolic_proof("α^2", "α", Derivative).unwrap(),
        symbolic_proof("sinh(x)", "x", Integral).unwrap(),
        symbolic_proof(r"\begin{cases}x & x>0 \\ -x \end{cases}", "x", Simplify).unwrap(),
        continuous_limit("x^2+1", "x", 2).unwrap(),
        definite_integral("x^2", "x", 0, 2).unwrap(),
    ]
}
#[test]
fn extended_translation() {
    assert!(extended()[0].theorem.contains("speed ^ 2"));
}
#[test]
#[ignore = "requires Lean and Mathlib"]
fn extended_mathlib() {
    let mut imports = std::collections::BTreeSet::new();
    let mut body = String::new();
    for (i, p) in extended().iter().enumerate() {
        let (head, tail) = p.theorem.split_once("open Real").unwrap();
        imports.extend(
            head.lines()
                .filter(|s| s.starts_with("import"))
                .map(str::to_owned),
        );
        body.push_str(&tail.replace("rustmath_symbolic", &format!("extra_{i}")));
    }
    let code = format!(
        "{}\nopen Real\n{body}",
        imports.into_iter().collect::<Vec<_>>().join("\n")
    );
    let r = verify_lean4_code(&code);
    assert!(r.verified, "{code}\n{}", r.raw_output)
}
