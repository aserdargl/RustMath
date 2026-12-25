use super::*;
// Render only checked AST tokens. Never interpolate the input or an
// unchecked identifier into executable Lean source.
fn render(e: &Expr, v: &str) -> Run<String> {
    use Expr::*;
    let f = |x: &Expr| render(x, v);
    match e {
        Num(n) if n.fract() == 0. && n.abs() < 1e15 => Ok(format!("({n:.0} : ℝ)")),
        Var(x) if x == v => Ok("x".into()),
        Neg(x) => Ok(format!("(-{})", f(x)?)),
        Add(x, y) | Sub(x, y) | Mul(x, y) | Div(x, y) => {
            let op = match e {
                Add(..) => "+",
                Sub(..) => "-",
                Mul(..) => "*",
                Div(..) if names(y).is_empty() => "/",
                _ => return Err(unsupported()),
            };
            Ok(format!("({} {op} {})", f(x)?, f(y)?))
        }
        Pow(x, n) => {
            let Num(k) = **n else {
                return Err(unsupported());
            };
            Ok(format!("({} ^ {k:.0})", f(x)?))
        }
        _ => Err(unsupported()),
    }
}
pub(super) fn theorem(e: &Expr, v: &str, p: &P, xs: &[R]) -> Run<String> {
    let Expr::Equation(l, r) = e else {
        return Err(syntax());
    };
    let (l, r) = (render(l, v)?, render(r, v)?);
    let mut q = p.clone();
    let mut terms = vec![];
    for x in xs {
        let mut repeated = vec![];
        while q.degree() > 0 {
            let (next, rem) = q.div_rem(&factor(*x)).ok_or_else(limit)?;
            if !rem.is_zero() {
                break;
            }
            q = next;
            repeated.push(format!("(x - ({x} : ℝ))"));
        }
        terms.push(format!("({})", repeated.join(" * ")));
    }
    if q.degree() != 0 || terms.is_empty() {
        return Err(unsupported());
    }
    let den = equation(e, v)?.q;
    if den.degree() != 0 {
        return Err(unsupported());
    }
    let scale = (coeff(&q, 0) / coeff(&den, 0)).ok_or_else(limit)?;
    let product = format!("({scale} : ℝ) * {}", terms.join(" * "));
    let rhs = xs
        .iter()
        .map(|x| format!("x = ({x} : ℝ)"))
        .reduce(|l, r| format!("({l} ∨ {r})"))
        .ok_or_else(unsupported)?;
    Ok(format!(
        "import Mathlib\n\ntheorem rustmath_roots (x : ℝ) : {l} = {r} ↔ {rhs} := by\n  have h : {l} - {r} = {product} := by ring\n  rw [← sub_eq_zero, h]\n  simp only [mul_eq_zero, sub_eq_zero]\n  norm_num\n"
    ))
}
