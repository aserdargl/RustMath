//! Short constructors for expression trees.
use crate::cas::Expr;

pub(crate) fn n(value: f64) -> Expr {
    Expr::Num(value)
}
pub(crate) fn v(name: &str) -> Expr {
    Expr::Var(name.into())
}
pub(crate) fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}
pub(crate) fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}
pub(crate) fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}
pub(crate) fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
pub(crate) fn pow(a: Expr, b: Expr) -> Expr {
    Expr::Pow(Box::new(a), Box::new(b))
}
pub(crate) fn neg(a: Expr) -> Expr {
    Expr::Neg(Box::new(a))
}
pub(crate) fn call(name: &str, a: Expr) -> Expr {
    Expr::Call(name.into(), Box::new(a))
}
/// Visit every node.
pub(crate) fn walk(e: &Expr, visit: &mut dyn FnMut(&Expr)) {
    visit(e);
    e.map_children(&mut |c| {
        walk(c, visit);
        Expr::Num(0.0)
    });
}
/// Free variables without the constants `e`, `π`.
pub(crate) fn free_vars(e: &Expr) -> std::collections::BTreeSet<String> {
    let mut out = std::collections::BTreeSet::new();
    crate::cas::collect_vars(e, &mut out);
    for c in ["e", "pi", "π"] {
        out.remove(c);
    }
    out
}
/// Parse user input as an expression.
pub(crate) fn parse(source: &str) -> Result<Expr, String> {
    crate::cas::mathlist_to_expr(&crate::parser::parse_auto(source))
}
