//! Theorems stating that a solution found by `dsolve` satisfies its equation.
use super::{CLOSE, Domain, Relation, SymbolicProof, canonical, derivative_step, real, variable};
use crate::calculus::{products, substitute_many};
use crate::cas::canonical_deriv_var;
use crate::ode::{canonicalize_derivs, max_deriv_order};
use crate::{Expr, differentiate, dsolve, eval, expr_to_latex, infer_ode_func_and_var, simplify};
use std::collections::HashMap;

const INITIAL: &str = "first\n      | (norm_num; done)\n      | (norm_num; ring1)\n      | (norm_num [Real.exp_ne_zero, Real.tan_eq_sin_div_cos]; done)\n      | (norm_num [← Real.exp_add]; done)\n      | (field_simp; done)\n      | (field_simp; ring1)\n      | (ring_nf; norm_num [← Real.exp_add]; done)\n      | (ring_nf; norm_num [Real.sq_sqrt]; done)\n      | fail \"RustMath: goal not proved\"";

/// Solve a scalar ODE and state in Lean that the answer satisfies it.
///
/// The theorem gives each derivative of the solution, the equation with those derivatives
/// substituted, and every initial condition. Domain restrictions are returned as `hypotheses`.
/// It does not claim that the solution is unique or that the family contains every solution.
pub fn ode_proof(source: &str, var: Option<&str>, ics: &[&str]) -> Result<SymbolicProof, String> {
    let (list, equation) = crate::precision::exact_equation(source)?;
    let (mut func, inferred) = infer_ode_func_and_var(&list, &equation);
    let var = var.unwrap_or(&inferred);
    if !variable(var) {
        return Err("Geçersiz gerçel değişken adı".into());
    }

    let mut numeric = Vec::new();
    let mut exact = Vec::new();
    for raw in ics {
        let (name, x0, order, value) = crate::parse_ic(raw, None)?;
        if numeric.is_empty() && func == "y" {
            func = name.clone();
        }
        if name != func {
            return Err(format!("Başlangıç koşulu '{func}' fonksiyonuna ait değil: {raw}"));
        }
        numeric.push((x0, order, value));
        // `parse_ic` rounds to f64; the theorem has to state the numbers as written.
        let (left, right) = raw.split_once('=').ok_or("Geçersiz başlangıç koşulu")?;
        let left = left.trim();
        let open = left.rfind('(').ok_or("Geçersiz başlangıç koşulu")?;
        let number = |s: &str| crate::precision::exact_equation(s).map(|(_, e)| canonical(&e));
        exact.push((number(&left[open + 1..left.len() - 1])?, order, number(right)?));
    }

    let solution = dsolve(&equation, &func, var, &numeric)?;
    if solution.is_implicit {
        return implicit(&solution,&equation,&func,var,&exact);
    }
    let y = solution
        .rhs()
        .ok_or("Örtük çözümler için Lean ispatı desteklenmiyor")?;
    let equation = canonicalize_derivs(&products(&equation, &[var]), &func);
    let order = ics_order(&exact).max(max_deriv_order(&equation, &func));

    let mut domain = Domain {
        conditional: true,
        differentiating: true,
        ..Default::default()
    };
    domain.names.insert(var.into());
    let mut derivatives = vec![canonical(y)];
    let mut texts = vec![real(&derivatives[0], &mut domain)?];
    for _ in 0..order {
        let next = canonical(&simplify(&differentiate(&derivatives[derivatives.len() - 1], var)?));
        texts.push(real(&next, &mut domain)?);
        derivatives.push(next);
    }

    let mut claims = Vec::new();
    let mut proofs = Vec::new();
    for (k, pair) in texts.windows(2).enumerate() {
        let term = crate::lean4::build_has_deriv_at_proof(&derivatives[k], var)
            .ok_or("Çözümün türevi için Lean ispatı desteklenmiyor")?;
        claims.push(format!("HasDerivAt (fun {var} : ℝ => {}) {} {var}", pair[0], pair[1]));
        proofs.push(derivative_step(&pair[0], &term, var));
    }

    let names: Vec<_> = (0..=order).map(|k| canonical_deriv_var(&func, k)).collect();
    let bindings: Vec<_> = names.iter().map(String::as_str).zip(&derivatives).collect();
    let zero = Expr::Num(0.0);
    let (left, right) = match &equation {
        Expr::Equation(a, b) => (&**a, &**b),
        other => (other, &zero),
    };
    let mut side = |e: &Expr| real(&canonical(&substitute_many(e, &bindings)), &mut domain);
    claims.push(format!("{} = {}", side(left)?, side(right)?));
    proofs.push(CLOSE.into());

    for (x0, k, value) in &exact {
        let mut constant = Domain { conditional: false, ..Default::default() };
        let (x0, value) = (real(x0, &mut constant)?, real(value, &mut constant)?);
        if !constant.names.is_empty() {
            return Err("Başlangıç koşulları sabit sayı olmalı".into());
        }
        claims.push(format!("(fun {var} : ℝ => {}) {x0} = {value}", texts[*k]));
        proofs.push(INITIAL.into());
    }

    let points: Vec<f64> = numeric.iter().map(|ic| ic.0).collect();
    satisfiable(&domain, var, &points)?;

    let hypotheses: Vec<_> = domain.conditions.iter().cloned().collect();
    let binders: String = domain
        .names
        .iter()
        .map(|x| format!(" ({x} : ℝ)"))
        .chain(hypotheses.iter().enumerate().map(|(i, h)| format!(" (h{i} : {h})")))
        .collect();
    let bullets: String = proofs.iter().map(|p| format!("  · {}\n", p.replace("\n  ", "\n    "))).collect();
    let theorem = format!(
        "{}\nopen Real\n\ntheorem rustmath_ode{binders} :\n    {} := by\n{}  refine ⟨{}⟩\n{bullets}",
        super::IMPORTS,
        claims.join(" ∧\n    "),
        domain.haves(),
        vec!["?_"; claims.len()].join(", "),
    );
    Ok(SymbolicProof {
        result_latex: expr_to_latex(&solution.solution),
        theorem,
        hypotheses,
    })
}

fn ics_order(ics: &[(Expr, usize, Expr)]) -> usize {
    ics.iter().map(|ic| ic.1).max().unwrap_or(0)
}

/// Contradictory hypotheses would make any theorem true. Require a point that meets them all,
/// and require every initial point to lie where the solution is differentiable.
fn satisfiable(domain: &Domain, var: &str, initial: &[f64]) -> Result<(), String> {
    let holds = |x: f64, seed: f64| {
        let env: HashMap<String, f64> = domain
            .names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), if name == var { x } else { seed + 0.37 * i as f64 }))
            .collect();
        domain.checks.iter().all(|(e, relation)| {
            eval(e, &env).is_ok_and(|v| {
                v.is_finite()
                    && match relation {
                        Relation::NonZero => v.abs() > 1e-9,
                        Relation::Positive => v > 1e-9,
                        Relation::NonNegative => v >= 0.0,
                    }
            })
        })
    };
    let seeds = [0.61, 2.3, 7.9, -0.83, -3.1, -9.7];
    if let Some(x) = initial.iter().find(|x| !seeds.iter().any(|s| holds(**x, *s))) {
        return Err(format!("Çözüm {var} = {x} başlangıç noktasında türevlenebilir değil"));
    }
    let points = [0.31, 1.27, 3.7, 11.3, -0.43, -1.9, -4.1, -12.7];
    if points.iter().any(|x| seeds.iter().any(|s| holds(*x, *s))) {
        Ok(())
    } else {
        Err("Tanım koşullarını sağlayan bir nokta bulunamadı".into())
    }
}

// A regular branch has slope -F_x/F_y. State both partial derivatives,
// the ODE evaluated at this slope, and the initial level, without assuming
// a global inverse or claiming existence at a singular point.
fn implicit(
    sol: &crate::ode::OdeSolution,
    eq: &Expr,
    y: &str,
    x: &str,
    ics: &[(Expr, usize, Expr)],
) -> Result<SymbolicProof, String> {
    let bad = "Örtük Lean denetimi düzenli, birinci mertebeden polinom bağıntısı gerektirir";
    let Expr::Equation(lhs, rhs) = &sol.solution else {
        return Err(bad.into());
    };
    let eq = canonicalize_derivs(&products(eq, &[x]), y);
    if !variable(y) || x == y || max_deriv_order(&eq, y) != 1 || ics.iter().any(|(_, n, _)| *n != 0) {
        return Err(bad.into());
    }
    let f = canonical(&Expr::Sub(lhs.clone(), rhs.clone()));
    crate::poly::MultiPoly::from_expr(&f).ok_or(bad)?;
    let mut domain = Domain {
        conditional: true,
        differentiating: true,
        ..Default::default()
    };
    domain.names.extend([x.to_string(), y.to_string()]);
    let mut claims = vec![];
    let mut proofs = vec![];
    let text = real(&f, &mut domain)?;
    let partial = |v| differentiate(&f, v).map(|d| canonical(&simplify(&d)));
    let (dx, dy) = (partial(x)?, partial(y)?);
    for (v, d) in [(x, &dx), (y, &dy)] {
        let term = crate::lean4::build_has_deriv_at_proof(&f, v).ok_or(bad)?;
        claims.push(format!(
            "HasDerivAt (fun {v} : ℝ => {text}) {} {v}",
            real(d, &mut domain)?
        ));
        proofs.push(derivative_step(&text, &term, v));
    }
    let slope = Expr::Div(Box::new(Expr::Neg(Box::new(dx))), Box::new(dy));
    let Expr::Equation(l, r) = &eq else {
        return Err(bad.into());
    };
    let mut side = |e: &Expr| {
        real(
            &canonical(&crate::calculus::substitute(e, &canonical_deriv_var(y, 1), &slope)),
            &mut domain,
        )
    };
    claims.push(format!("{} = {}", side(l)?, side(r)?));
    proofs.push(CLOSE.into());
    for (at, _, value) in ics {
        let initial = substitute_many(&f, &[(x, at), (y, value)]);
        let mut d = Domain::default();
        claims.push(format!("{} = 0", real(&initial, &mut d)?));
        if !d.names.is_empty() {
            return Err(bad.into());
        }
        proofs.push(INITIAL.into());
    }
    let hypotheses: Vec<_> = domain.conditions.iter().cloned().collect();
    let binders: String = domain
        .names
        .iter()
        .map(|n| format!(" ({n} : ℝ)"))
        .chain(hypotheses.iter().enumerate().map(|(i, h)| format!(" (h{i} : {h})")))
        .collect();
    let bullets: String = proofs
        .iter()
        .map(|p| format!("  · {}\n", p.replace("\n  ", "\n    ")))
        .collect();
    let theorem = format!(
        "{}\nopen Real\n\ntheorem rustmath_implicit{binders} :\n    {} := by\n{}  refine ⟨{}⟩\n{bullets}",
        super::IMPORTS,
        claims.join(" ∧\n    "),
        domain.haves(),
        vec!["?_"; claims.len()].join(", ")
    );
    Ok(SymbolicProof {
        theorem,
        hypotheses,
        result_latex: expr_to_latex(&sol.solution),
    })
}

/// Prove existence and uniqueness for (y^n - g(x)^n)' = 0, y(a) = g(a), including
/// zeros of g where implicit division by n*y^(n-1) is invalid.
/// This is uniqueness on the specified level, not for an arbitrary ODE.
pub fn singular_branch_proof(profile: &str, x: &str, n: u32) -> Result<SymbolicProof, String> {
    if !(3..=63).contains(&n) || n.is_multiple_of(2) || !variable(x) {
        return Err("3 ile 63 arasında tek üs ve geçerli değişken gerekli".into());
    }
    let g = crate::precision::exact_expression(profile)?;
    crate::poly::UniPoly::from_expr(&g, x).ok_or("Tek değişkenli polinom gerekli")?;
    let mut domain = Domain::default();
    let text = real(&g, &mut domain)?;
    if !domain.conditions.is_empty() || domain.names.iter().any(|v| v != x) {
        return Err("Koşulsuz polinom gerekli".into());
    }
    let theorem = format!(
        r#"{}
import Mathlib.Analysis.Calculus.MeanValue
open Real

theorem rustmath_singular (a : ℝ) :
    let g : ℝ → ℝ := fun {x} => {text}
    ∃! f : ℝ → ℝ, f a = g a ∧
      ∀ t : ℝ, HasDerivAt (fun z => (f z) ^ {n} - (g z) ^ {n}) 0 t := by
  intro g
  refine ⟨g, ⟨rfl, ?_⟩, ?_⟩
  · intro t
    simp only [sub_self]
    exact hasDerivAt_const t (0 : ℝ)
  · rintro f ⟨ha, hd⟩
    funext t
    have ho : Odd ({n} : ℕ) := ⟨{}, by norm_num⟩
    have h := is_const_of_deriv_eq_zero
      (f := fun z : ℝ => (f z) ^ {n} - (g z) ^ {n})
      (fun z => (hd z).differentiableAt) (fun z => (hd z).deriv) t a
    apply (ho.strictMono_pow (R := ℝ)).injective
    exact sub_eq_zero.mp (by simpa only [ha, sub_self] using h)
"#,
        super::IMPORTS, n / 2
    );
    Ok(SymbolicProof { theorem, hypotheses: vec![], result_latex: expr_to_latex(&g) })
}
