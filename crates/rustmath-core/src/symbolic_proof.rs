//! Translate a computed result into a theorem without parsing the printed answer.
use crate::{
    Expr, differentiate, expand, expr_to_latex, factor_expr, simplify, symbolic_integrate,
};
use std::collections::{BTreeMap, BTreeSet};

mod notation;
mod ode;
use notation::{canonical, nonnegative, positive};
pub use ode::{ode_proof, singular_branch_proof};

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
    /// Side conditions Lean can prove itself; they become `have` lines, not hypotheses.
    /// Maps each statement to its proof.
    facts: BTreeMap<String, String>,
    /// The same conditions in evaluable form.
    checks: Vec<(Expr, Relation)>,
    conditional: bool,
    differentiating: bool,
}
#[derive(Clone, Copy)]
enum Relation {
    NonZero,
    Positive,
    NonNegative,
}
impl Domain {
    fn haves(&self) -> String {
        self.facts
            .iter()
            .enumerate()
            .map(|(i, (fact, proof))| format!("  have p{i} : {fact} := by {proof}\n"))
            .collect()
    }
    fn nonzero(&mut self, e: &Expr) -> Result<(), String> {
        match e {
            Expr::Pow(base, n) if matches!(&**n, Expr::Num(n) if *n >= 1.0) => {
                return self.nonzero(base);
            }
            Expr::Mul(a, b) => {
                self.nonzero(a)?;
                return self.nonzero(b);
            }
            _ => {}
        }
        match crate::eval_exact_big_rational(&simplify(e), &Default::default()) {
            Some(r) if r.is_zero() => return Err("Sıfır payda".into()),
            Some(_) => return Ok(()),
            None => {}
        }
        let predicate = format!("{} ≠ 0", real(e, self)?);
        if positive(e) {
            self.facts.insert(predicate, "positivity".into());
            return Ok(());
        }
        // Differentiation expands `(x - c)^2` in denominators. That needs no new hypothesis.
        let root = self.checks.iter().find_map(|(base, relation)| {
            let square = Expr::Pow(Box::new(base.clone()), Box::new(Expr::Num(2.0)));
            let gap = expand(&Expr::Sub(Box::new(e.clone()), Box::new(square)));
            (matches!(relation, Relation::NonZero) && matches!(simplify(&gap), Expr::Num(0.0)))
                .then(|| base.clone())
        });
        if let Some(root) = root {
            let (whole, root) = (real(e, self)?, real(&root, self)?);
            let proof = format!(
                "rw [show {whole} = {root} ^ 2 by ring]; exact pow_ne_zero 2 (by assumption)"
            );
            self.facts.insert(predicate, proof);
            return Ok(());
        }
        self.checks.push((e.clone(), Relation::NonZero));
        self.require(predicate)
    }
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
        Var(v) if v == "e" => "(Real.exp 1)".into(),
        Call(f, a) if f == "tan" => {
            let arg = real(a, domain)?;
            domain.nonzero(&Call("cos".into(), a.clone()))?;
            format!("(Real.tan {arg})")
        }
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
                    domain.nonzero(b)?;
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
                let predicate = format!("0 {} {arg}", if strict { "<" } else { "≤" });
                if positive(a) || (!strict && nonnegative(a)) {
                    domain.facts.insert(predicate, "positivity".into());
                } else {
                    let relation = if strict { Relation::Positive } else { Relation::NonNegative };
                    domain.checks.push(((**a).clone(), relation));
                    domain.require(predicate)?;
                }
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
    let input = canonical(&crate::precision::exact_expression(source)?);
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
    let displayed = expr_to_latex(&output);
    let output = canonical(&output);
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
            derivative_step(f, &term, var),
        )
    } else {
        (
            format!("{lhs} = {rhs}"),
            "first | rfl | exact Real.sin_sq_add_cos_sq _ | exact Real.exp_log (by assumption) | exact Real.log_exp _ | ring1 | field_simp <;> ring".into(),
        )
    };
    let hypotheses: Vec<_> = domain.conditions.iter().cloned().collect();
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
        "{IMPORTS}\nopen Real\n\ntheorem rustmath_symbolic{binders}{assumptions} :\n    {claim} := by\n{}  {proof}\n",
        domain.haves()
    );
    Ok(SymbolicProof {
        result_latex: displayed,
        theorem,
        hypotheses,
    })
}

const IMPORTS: &str = "import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp\nimport Mathlib.Analysis.SpecialFunctions.Log.Deriv\nimport Mathlib.Analysis.SpecialFunctions.Sqrt\nimport Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv\nimport Mathlib.Tactic.Positivity\nimport Mathlib.Tactic.FieldSimp\nimport Mathlib.Tactic.Convert\nimport Mathlib.Tactic.Ring\nimport Mathlib.Analysis.Real.Pi.Bounds\n";

/// Closes the algebraic goal left after the derivative rules or the substitution into an equation.
const CLOSE: &str = "first\n      | ring1\n      | (field_simp; done)\n      | (field_simp; ring1)\n      | (ring_nf; done)\n      | (ring_nf; simp only [Real.sin_sq]; ring1)\n      | (ring_nf; norm_num [Real.sq_sqrt]; done)\n      | (ring_nf; norm_num [Real.sq_sqrt]; ring1)\n      | (field_simp; ring_nf; norm_num [Real.sq_sqrt]; done)\n      | (simp only [Real.tan_eq_sin_div_cos]; field_simp; done)\n      | (simp only [Real.tan_eq_sin_div_cos]; field_simp; ring_nf; simp only [Real.sin_sq]; ring1)\n      | (simp only [Real.tan_eq_sin_div_cos]; field_simp; ring_nf; norm_num [Real.sin_sq]; done)\n      | fail \"RustMath: goal not proved\"";

const CONTINUOUS: &str = "first | fun_prop | fun_prop (disch := intros; positivity)";

fn derivative_step(f: &str, term: &str, var: &str) -> String {
    format!(
        "refine HasDerivAt.congr_deriv (f := fun {var} : ℝ => {f}) ({term}) ?_\n    try simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.div_apply, Pi.neg_apply, Pi.pow_apply]\n    all_goals {CLOSE}"
    )
    .replace("\n    ", "\n  ")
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
    let input = canonical(&crate::precision::exact_expression(source)?);
    let mut domain = Domain::default();
    let f = real(&input, &mut domain)?;
    if domain.names.iter().any(|x| x != var) || matches!(input, Expr::Piecewise(_)) {
        return Err("Expected a continuous univariate formula".into());
    }
    let at = |e: &Expr, n: i32| crate::calculus::substitute(e, var, &Expr::Num(n as f64));
    let (result, claim) = if let Some(b) = b {
        let primitive = canonical(&symbolic_integrate(&input, var)?);
        let p = real(&primitive, &mut domain)?;
        let deriv = crate::lean4::build_has_deriv_at_proof(&primitive, var)
            .ok_or("Unsupported primitive")?;
        let result = Expr::Sub(Box::new(at(&primitive, b)), Box::new(at(&primitive, a)));
        let rhs = real(&result, &mut domain)?;
        (
            result,
            format!(
                "(∫ {var} in ({a}:ℝ)..({b}:ℝ), {f}) = {rhs} := by\n  apply intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun {var} : ℝ => {p}) (f' := fun {var} : ℝ => {f})\n  · intro {var} _\n    convert {deriv} using 1 <;> ring\n  · exact (show Continuous (fun {var} : ℝ => {f}) by {CONTINUOUS}).intervalIntegrable _ _"
            ),
        )
    } else {
        let result = at(&input, a);
        let rhs = real(&result, &mut domain)?;
        (
            result,
            format!(
                "Filter.Tendsto (fun {var} : ℝ => {f}) (nhds ({a}:ℝ)) (nhds {rhs}) := by\n  exact (show Continuous (fun {var} : ℝ => {f}) by {CONTINUOUS}).continuousAt"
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
