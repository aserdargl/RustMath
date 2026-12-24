//! Shared solver adapter for the active editor cell.
use super::*;
pub(super) fn solve(
    eng: &RustMathEngine,
    target_var: &str,
    assumption_mode: i32,
) -> rustmath_universal::Answer {
    let idx = eng.sheet().active_cell;
    let cell = &eng.sheet().cells[idx];
    let scope = eng.sheet().scope_with_digits(idx, eng.result_digits);
    let num_vars = scope.numeric.clone();
    use rustmath_universal::{Request, run, solve_equation};
    let assumption = match assumption_mode {
        1 => Some(Assumption::Positive),
        2 => Some(Assumption::NonNegative),
        3 => Some(Assumption::Real),
        4 => Some(Assumption::Integer),
        _ => None,
    };
    let raw = scope
        .editor_expression(&cell.editor.root)
        .ok()
        .map(|e| apply_sym_map(&e, &scope.symbolic));
    let mut vars = std::collections::BTreeSet::new();
    if let Some(e) = &raw {
        rustmath_core::cas::collect_vars(e, &mut vars);
    }
    let unknowns: Vec<_> = vars
        .iter()
        .filter(|k| !num_vars.contains_key(*k) && !matches!(k.as_str(), "e" | "pi" | "π"))
        .collect();
    let var = if unknowns.len() == 1 {
        unknowns[0].as_str()
    } else {
        target_var
    };
    if let Some(e @ Expr::Equation(..)) = &raw {
        let resolved = num_vars
            .iter()
            .filter(|(name, _)| name.as_str() != var)
            .fold(e.clone(), |tree, (name, &x)| {
                rustmath_core::substitute(&tree, name, &Expr::Num(x))
            });
        solve_equation(&resolved, var, assumption.as_slice())
    } else {
        let mut req = Request {
            input: cell.source(),
            digits: if eng.result_digits == 0 {
                16
            } else {
                eng.result_digits
            },
            ..Default::default()
        };
        req.bindings = num_vars
            .into_iter()
            .filter(|(k, _)| vars.contains(k))
            .collect();
        if let Some(prop) = assumption {
            req.assumptions.insert(var.into(), vec![prop]);
        }
        run(req)
    }
}
