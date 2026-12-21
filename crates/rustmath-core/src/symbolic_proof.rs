//! Translate a computed result into a theorem without parsing the printed answer.
use crate::{
    Expr, differentiate, expand, expr_to_latex, factor_expr, simplify, symbolic_integrate,
};
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SymbolicOperation {
    Simplify,
    Expand,
    Factor,
    Derivative,
    Integral,
}

#[derive(Debug, Clone)]
pub struct SymbolicProof {
    pub result_latex: String,
    pub theorem: String,
    pub hypotheses: Vec<String>,
}

pub(crate) fn variable(name: &str) -> bool {
    let letter = |c: char| c.is_ascii_alphabetic() || matches!(c,'α'..='ω'|'Α'..='Ω');
    name.starts_with(letter)
        && name
            .chars()
            .all(|c| letter(c) || c.is_ascii_digit() || c == '_')
        && !matches!(
            name,
            "e" | "pi"
                | "π"
                | "if"
                | "then"
                | "else"
                | "fun"
                | "by"
                | "let"
                | "in"
                | "match"
                | "theorem"
                | "def"
                | "where"
                | "Real"
                | "end"
                | "open"
                | "import"
                | "sorry"
        )
        && !name
            .strip_prefix('h')
            .is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
}

#[derive(Default)]
struct Domain {
    names: BTreeSet<String>,
    conditions: BTreeSet<String>,
    conditional: bool,
    differentiating: bool,
}
impl Domain {
    fn require(&mut self, predicate: String) -> Result<(), String> {
        if !self.conditional {
            return Err(format!("Ek tanım koşulu gerekli: {predicate}"));
        }
        self.conditions.insert(predicate);
        Ok(())
    }
}
fn real(e: &Expr, domain: &mut Domain) -> Result<String, String> {
    use Expr::*;
    Ok(match e {
        Num(n) if n.is_finite() => format!("({n} : ℝ)"),
        ExactInt(n) if n.bytes().all(|c| c.is_ascii_digit()) => format!("({n} : ℝ)"),
        Var(v) if variable(v) => {
            domain.names.insert(v.clone());
            v.clone()
        }
        Var(v) if v == "pi" || v == "π" => "Real.pi".into(),
        Piecewise(branches) => {
            let Some(((fallback, crate::cas::Condition::Always), rest)) = branches.split_last()
            else {
                return Err("Default branch required".into());
            };
            let mut out = real(fallback, domain)?;
            for (value, cond) in rest.iter().rev() {
                let crate::cas::Condition::Compare(a, op, b) = cond else {
                    return Err("Expected comparison".into());
                };
                use crate::cas::CmpOp::*;
                let sign = match op {
                    Lt => "<",
                    Le => "≤",
                    Gt => ">",
                    Ge => "≥",
                    Eq => "=",
                    Ne => "≠",
                };
                out = format!(
                    "(if {} {sign} {} then {} else {out})",
                    real(a, domain)?,
                    real(b, domain)?,
                    real(value, domain)?
                );
            }
            out
        }
        Neg(a) => format!("(-{})", real(a, domain)?),
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
            let op = match e {
                Add(..) => "+",
                Sub(..) => "-",
                Mul(..) => "*",
                _ => {
                    let den = real(b, domain)?;
                    match crate::eval_exact_big_rational(&simplify(b), &Default::default()) {
                        Some(r) if r.is_zero() => return Err("Sıfır payda".into()),
                        Some(_) => (),
                        None => domain.require(format!("{den} ≠ 0"))?,
                    }
                    return Ok(format!("({} / {den})", real(a, domain)?));
                }
            };
            format!("({} {op} {})", real(a, domain)?, real(b, domain)?)
        }
        Pow(a, b) if matches!(&**b,Num(n) if n.fract()==0.0 && (0.0..=64.0).contains(n)) => {
            let Num(n) = **b else { unreachable!() };
            format!("({} ^ {})", real(a, domain)?, n as u32)
        }
        Call(f, a) if f == "ln" || f == "sqrt" => {
            let arg = real(a, domain)?;
            let strict = f == "ln" || domain.differentiating;
            if let Some(v) = crate::eval_exact_big_rational(&simplify(a), &Default::default()) {
                if v.num.is_negative() || (strict && v.is_zero()) {
                    return Err("Tanım kümesi dışında".into());
                }
            } else {
                domain.require(format!("0 {} {arg}", if strict { "<" } else { "≤" }))?;
            }
            let function = if f == "ln" { "log" } else { "sqrt" };
            format!("(Real.{function} {arg})")
        }
        Call(f, a)
            if matches!(
                f.as_str(),
                "sin" | "cos" | "exp" | "arctan" | "sinh" | "cosh" | "tanh"
            ) =>
        {
            format!("(Real.{f} {})", real(a, domain)?)
        }
        _ => {
            return Err(
                "İfadenin tüm gerçel sayılarda geçerli Lean çevirisi desteklenmiyor".into(),
            );
        }
    })
}

/// Generate a theorem for a CAS operation. A generated theorem is not a verification.
pub fn symbolic_proof(
    source: &str,
    var: &str,
    op: SymbolicOperation,
) -> Result<SymbolicProof, String> {
    build(source, var, op, false)
}

/// Preserve domain restrictions as explicit hypotheses in the returned theorem.
pub fn conditional_symbolic_proof(
    source: &str,
    var: &str,
    op: SymbolicOperation,
) -> Result<SymbolicProof, String> {
    build(source, var, op, true)
}

fn build(
    source: &str,
    var: &str,
    op: SymbolicOperation,
    conditional: bool,
) -> Result<SymbolicProof, String> {
    use SymbolicOperation::*;
    if !variable(var) {
        return Err("Geçersiz gerçel değişken adı".into());
    }
    let input = crate::precision::exact_expression(source)?;
    let mut domain = Domain {
        conditional,
        differentiating: matches!(op, Derivative | Integral),
        ..Default::default()
    };
    let lhs = real(&input, &mut domain)?;
    let output = match op {
        Simplify if conditional => crate::simplify_algebraic(&input),
        Simplify => simplify(&input),
        Expand => expand(&input),
        Factor => factor_expr(&input),
        Derivative => differentiate(&input, var)?,
        Integral => symbolic_integrate(&input, var)?,
    };
    let rhs = real(&output, &mut domain)?;
    let (claim, proof) = if matches!(op, Derivative | Integral) {
        domain.names.insert(var.into());
        let (f, value, tree) = if op == Integral {
            (&rhs, &lhs, &output)
        } else {
            (&lhs, &rhs, &input)
        };
        let term = crate::lean4::build_has_deriv_at_proof(tree, var)
            .ok_or("Türev ispatı desteklenmiyor")?;
        (
            format!("HasDerivAt (fun {var} : ℝ => {f}) {value} {var}"),
            format!("convert {term} using 1 <;> ring"),
        )
    } else {
        (
            format!("{lhs} = {rhs}"),
            "first | rfl | exact Real.sin_sq_add_cos_sq _ | exact Real.exp_log (by assumption) | exact Real.log_exp _ | ring1 | field_simp <;> ring".into(),
        )
    };
    let hypotheses: Vec<_> = domain.conditions.into_iter().collect();
    let assumptions = hypotheses
        .iter()
        .enumerate()
        .map(|(i, h)| format!(" (h{i} : {h})"))
        .collect::<String>();
    let binders = domain
        .names
        .iter()
        .map(|x| format!(" ({x} : ℝ)"))
        .collect::<String>();
    let theorem = format!(
        "import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp\nimport Mathlib.Analysis.SpecialFunctions.Log.Deriv\nimport Mathlib.Analysis.SpecialFunctions.Sqrt\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv\nimport Mathlib.Tactic.Positivity\nimport Mathlib.Tactic.FieldSimp\nimport Mathlib.Tactic.Convert\nimport Mathlib.Tactic.Ring\n\nopen Real\n\ntheorem rustmath_symbolic{binders}{assumptions} :\n    {claim} := by\n  {proof}\n"
    );
    Ok(SymbolicProof {
        result_latex: expr_to_latex(&output),
        theorem,
        hypotheses,
    })
}

pub(crate) fn constant_term(e: &Expr) -> Option<String> {
    real(
        e,
        &mut Domain {
            conditional: true,
            ..Default::default()
        },
    )
    .ok()
}

/// Limit by continuity at a finite integer point. Reject non-total functions.
pub fn continuous_limit(source: &str, var: &str, at: i32) -> Result<SymbolicProof, String> {
    calculus_claim(source, var, at, None)
}
/// Fundamental theorem on integer endpoints for a continuous integrand.
pub fn definite_integral(source: &str, var: &str, a: i32, b: i32) -> Result<SymbolicProof, String> {
    calculus_claim(source, var, a, Some(b))
}
fn calculus_claim(
    source: &str,
    var: &str,
    a: i32,
    b: Option<i32>,
) -> Result<SymbolicProof, String> {
    if !variable(var) {
        return Err("Invalid variable".into());
    }
    let input = crate::precision::exact_expression(source)?;
    let mut domain = Domain::default();
    let f = real(&input, &mut domain)?;
    if domain.names.iter().any(|x| x != var) || matches!(input, Expr::Piecewise(_)) {
        return Err("Expected a continuous univariate formula".into());
    }
    let at = |e: &Expr, n: i32| crate::calculus::substitute(e, var, &Expr::Num(n as f64));
    let (result, claim) = if let Some(b) = b {
        let primitive = symbolic_integrate(&input, var)?;
        let p = real(&primitive, &mut domain)?;
        let deriv = crate::lean4::build_has_deriv_at_proof(&primitive, var)
            .ok_or("Unsupported primitive")?;
        let result = Expr::Sub(Box::new(at(&primitive, b)), Box::new(at(&primitive, a)));
        let rhs = real(&result, &mut domain)?;
        (
            result,
            format!(
                "(∫ {var} in ({a}:ℝ)..({b}:ℝ), {f}) = {rhs} := by\n  apply intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun {var} : ℝ => {p}) (f' := fun {var} : ℝ => {f})\n  · intro {var} _\n    convert {deriv} using 1 <;> ring\n  · exact (show Continuous (fun {var} : ℝ => {f}) by fun_prop).intervalIntegrable _ _"
            ),
        )
    } else {
        let result = at(&input, a);
        let rhs = real(&result, &mut domain)?;
        (
            result,
            format!(
                "Filter.Tendsto (fun {var} : ℝ => {f}) (nhds ({a}:ℝ)) (nhds {rhs}) := by\n  exact (show Continuous (fun {var} : ℝ => {f}) by fun_prop).continuousAt"
            ),
        )
    };
    Ok(SymbolicProof {
        theorem: format!(
            "import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv\nimport Mathlib.Tactic.Convert\nimport Mathlib.Tactic.Ring\nopen Real\n\ntheorem rustmath_symbolic : {claim}\n"
        ),
        result_latex: expr_to_latex(&result),
        hypotheses: vec![],
    })
}
