//! Rewrite equivalent spellings to the few forms the Lean translation knows.
use crate::{Expr, simplify};

fn boxed(e: Expr) -> Box<Expr> {
    Box::new(e)
}

/// `e^u` becomes `exp(u)`, `u^(1/2)` becomes `sqrt(u)`, `u^(-n)` becomes `1/u^n` and
/// reciprocal functions become quotients. Each pair has the same domain and value.
pub(super) fn canonical(e: &Expr) -> Expr {
    let e = e.map_children(&mut canonical);
    let one = || boxed(Expr::Num(1.0));
    let call = |f: &str, a: &Expr| boxed(Expr::Call(f.into(), boxed(a.clone())));
    match &e {
        Expr::Pow(base, exponent) if matches!(&**base, Expr::Var(v) if v == "e") => {
            Expr::Call("exp".into(), exponent.clone())
        }
        Expr::Pow(base, exponent) => {
            let value = crate::eval_exact_big_rational(&simplify(exponent), &Default::default())
                .and_then(|r| r.to_rational());
            let Some(value) = value else { return e };
            match (value.num, value.den) {
                (n @ 0..=64, 1) => Expr::Pow(base.clone(), boxed(Expr::Num(n as f64))),
                (-1, 1) => Expr::Div(one(), base.clone()),
                (n @ -64..=-2, 1) => Expr::Div(
                    one(),
                    boxed(Expr::Pow(base.clone(), boxed(Expr::Num(-n as f64)))),
                ),
                (1, 2) => Expr::Call("sqrt".into(), base.clone()),
                (-1, 2) => Expr::Div(one(), call("sqrt", base)),
                _ => e,
            }
        }
        Expr::Call(f, a) => match f.as_str() {
            "sec" => Expr::Div(one(), call("cos", a)),
            "csc" => Expr::Div(one(), call("sin", a)),
            "cot" => Expr::Div(call("cos", a), call("sin", a)),
            _ => e,
        },
        _ => e,
    }
}

/// Positive for every real value of the variables, by rules Lean's `positivity` also applies.
pub(super) fn positive(e: &Expr) -> bool {
    match e {
        Expr::Num(n) => *n > 0.0,
        Expr::ExactInt(n) => n.bytes().all(|b| b.is_ascii_digit()) && n.bytes().any(|b| b != b'0'),
        Expr::Var(v) => matches!(v.as_str(), "pi" | "π" | "e"),
        Expr::Call(f, a) => f == "exp" || (f == "sqrt" && positive(a)),
        Expr::Add(a, b) => (positive(a) && nonnegative(b)) || (nonnegative(a) && positive(b)),
        Expr::Mul(a, b) | Expr::Div(a, b) => positive(a) && positive(b),
        Expr::Pow(a, _) => positive(a),
        _ => false,
    }
}

pub(super) fn nonnegative(e: &Expr) -> bool {
    positive(e)
        || match e {
            Expr::Num(n) => *n >= 0.0,
            Expr::Call(f, _) => f == "sqrt",
            Expr::Add(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => nonnegative(a) && nonnegative(b),
            Expr::Pow(a, n) => {
                nonnegative(a) || matches!(&**n, Expr::Num(n) if *n >= 0.0 && n % 2.0 == 0.0)
            }
            _ => false,
        }
}
