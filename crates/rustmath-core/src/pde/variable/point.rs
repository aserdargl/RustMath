//! Values at a point: a verified exact solution first, then the checked mesh.
use super::*;

/// Value of the solution at a point that gives each coordinate exactly once,
/// e.g. `&[("x", 0.3), ("t", 0.1)]`.
///
/// A verified closed form or eigenfunction series is evaluated inside its
/// stated domain. Otherwise a regular interval problem with homogeneous
/// Dirichlet, Neumann or Robin ends is solved by the method of lines, whose
/// `method` text starts with `SAYISAL`.
pub fn pdsolve_at(equation: &str, conditions: &[&str], point: &[(&str, f64)]) -> Result<PdeEstimate, String> {
    let mut reason = None;
    if let Ok(s) = pdsolve(equation, conditions)
        && let Some((text, domain)) = s.method.rsplit_once("; ")
        && (text.starts_with("Doğrulanmış çözüm") || carried(text))
    {
        match contains(domain, point) {
            Some(true) => {
                if let Some(result) = exact(&s, point) {
                    // series with boundary data are not checked when built: compare with the mesh
                    if carried(text)
                        && let Ok(mesh) = numeric::estimate(equation, conditions, point)
                        && (mesh.value - result.value).abs() > 20. * mesh.error_estimate + 1e-3 * (1. + result.value.abs())
                    {
                        return Err("Seri çözüm ile sayısal çözüm uyuşmuyor; değer verilmedi.".into());
                    }
                    return Ok(result);
                }
                reason = Some("Kesin çözüm bulundu, ancak bu noktada güvenilir biçimde hesaplanamadı (yavaş yakınsayan seri).".into());
            }
            Some(false) => reason = Some(format!("Nokta çözüm bölgesinin dışında: {domain}.")),
            None => {}
        }
    }
    numeric::estimate(equation, conditions, point).map_err(|e| reason.unwrap_or(e))
}

/// Solutions made of a lifting function and an eigenfunction series.
fn carried(text: &str) -> bool {
    text.contains("verisini taşıyan fonksiyon")
}

fn exact(s: &PdeSolution, point: &[(&str, f64)]) -> Option<PdeEstimate> {
    fn approximate(e: &Expr) -> bool {
        let mut found = matches!(e, Expr::Sum { .. } | Expr::Integral { .. });
        e.map_children(&mut |c| {
            found |= approximate(c);
            c.clone()
        });
        found
    }
    let series = approximate(s.rhs());
    // A series converges slowly to its data; the mesh returns them directly.
    if series && point.iter().any(|(v, x)| *v == "t" && *x == 0.) {
        return None;
    }
    let env = point.iter().map(|(v, x)| (v.to_string(), *x)).collect();
    let value = crate::calculus::big_stack(|| eval(s.rhs(), &env)).ok().filter(|v| v.is_finite())?;
    // Allowance for double-precision quadrature and summation, not a bound.
    let scale = if series { 1e-8 } else { 1e-12 };
    Some(PdeEstimate { value, error_estimate: scale * (1. + value.abs()), method: s.method.clone() })
}

/// Read the domain stated with a solution. `None` means that some clause or
/// coordinate is not understood, so the exact value must not be used.
fn contains(domain: &str, point: &[(&str, f64)]) -> Option<bool> {
    let number = |t: &str| value(&mathlist_to_expr(&crate::parse_auto(t.trim())).ok()?);
    let mut seen = BTreeSet::new();
    let mut inside = true;
    for clause in domain.replace(" (merkezde sınırlı)", "").split(", ") {
        if clause == "merkezde sınırlı" {
            continue;
        }
        let (name, tests) = if let Some(v) = clause.strip_suffix(" ∈ ℝ").or_else(|| clause.strip_suffix(" mod 2π")) {
            (v, vec![])
        } else {
            let mut parts = vec![];
            let mut ops = vec![];
            let mut rest = clause;
            while let Some((i, c)) = rest.char_indices().find(|(_, c)| "<>≤≥".contains(*c)) {
                parts.push(rest[..i].trim());
                ops.push(c);
                rest = &rest[i + c.len_utf8()..];
            }
            parts.push(rest.trim());
            match (&parts[..], &ops[..]) {
                ([v, a], [op]) => (*v, vec![(*op, number(a)?)]),
                ([a, v, b], [low @ ('<' | '≤'), high]) => {
                    (*v, vec![(if *low == '<' { '>' } else { '≥' }, number(a)?), (*high, number(b)?)])
                }
                _ => return None,
            }
        };
        let mut values = point.iter().filter(|p| p.0 == name);
        let (x, true) = (values.next()?.1, values.next().is_none()) else { return None };
        if !x.is_finite() || !seen.insert(name.to_string()) {
            return None;
        }
        inside &= tests.iter().all(|(op, a)| match op {
            '<' => x < *a,
            '≤' => x <= *a,
            '>' => x > *a,
            _ => x >= *a,
        });
    }
    (seen.len() == point.len()).then_some(inside)
}
