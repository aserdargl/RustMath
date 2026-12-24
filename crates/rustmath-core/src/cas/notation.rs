//! Build editable notation directly from CAS expressions.
use super::{CmpOp, Condition, Expr};
use crate::ast::{BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node};

fn symbols(text: &str) -> MathList {
    MathList::from_nodes(text.chars().map(Node::char_symbol).collect())
}

fn join(mut left: MathList, op: Option<char>, right: MathList) -> MathList {
    if let Some(c) = op {
        left.push(Node::char_symbol(c));
    }
    left.nodes.extend(right.nodes);
    left
}

fn group(kind: DelimiterKind, body: MathList) -> MathList {
    MathList::single(Node::Delimiter { kind, body })
}

fn comparison(op: CmpOp) -> char {
    match op {
        CmpOp::Eq => '=',
        CmpOp::Ne => '≠',
        CmpOp::Lt => '<',
        CmpOp::Gt => '>',
        CmpOp::Le => '≤',
        CmpOp::Ge => '≥',
    }
}

fn condition(c: &Condition) -> MathList {
    match c {
        Condition::Always => MathList::single(Node::function("otherwise")),
        Condition::Compare(a, op, b) => join(build(a, 0), Some(comparison(*op)), build(b, 0)),
        Condition::And(a, b) | Condition::Or(a, b) => join(
            condition(a),
            Some(if matches!(c, Condition::And(..)) {
                '∧'
            } else {
                '∨'
            }),
            condition(b),
        ),
    }
}

fn arguments(args: &[Expr]) -> MathList {
    args.iter()
        .map(|x| build(x, 0))
        .reduce(|a, b| join(a, Some(','), b))
        .unwrap_or_default()
}

pub(super) fn build(expr: &Expr, parent: u8) -> MathList {
    use Expr::*;
    let (body, prec) = match expr {
        Num(v) => (symbols(&v.to_string()), if *v < 0. { 3 } else { 5 }),
        ExactInt(v) => (symbols(v), if v.starts_with('-') { 3 } else { 5 }),
        Var(v) => {
            if v == "pi" {
                return symbols("π");
            }
            if let Some(unit) = crate::units::boxed_unit(v) {
                return MathList::single(crate::units::unit_node(unit));
            }
            if let Some((base, index)) = v
                .split_once('_')
                .filter(|(a, b)| !a.is_empty() && !b.is_empty())
            {
                return MathList::single(Node::Script {
                    base: symbols(base),
                    sub: Some(symbols(index)),
                    sup: None,
                });
            }
            return symbols(v);
        }
        Neg(a) => (
            join(
                symbols("-"),
                None,
                build(a, if matches!(**a, Mul(..)) { 2 } else { 3 }),
            ),
            3,
        ),
        Add(a, b) => {
            let mut right = build(b, 1);
            let op = if matches!(right.nodes.first(),Some(Node::Symbol{display,..}) if display=="−")
            {
                right.nodes.remove(0);
                '-'
            } else {
                '+'
            };
            (join(build(a, 1), Some(op), right), 1)
        }
        Sub(a, b) => (join(build(a, 1), Some('-'), build(b, 2)), 1),
        Mul(a, b) => {
            let implicit = crate::units::measured_pair(a, b) || matches!(
                (&**a, &**b),
                (Var(_), Call(..)) | (Num(_), Var(_) | Call(..) | Pow(..))
            );
            (
                join(build(a, 2), (!implicit).then_some('*'), build(b, 2)),
                2,
            )
        }
        Div(a, b) => {
            return MathList::single(Node::Fraction {
                num: build(a, 0),
                den: build(b, 0),
                kind: FractionKind::Standard,
            });
        }
        Pow(a, b) if let Some(unit) = crate::units::unit_power(a, b) => {
            return MathList::single(crate::units::unit_node(&unit));
        }
        Pow(a, b) => (
            MathList::single(Node::Script {
                base: build(a, 5),
                sup: Some(build(b, 0)),
                sub: None,
            }),
            4,
        ),
        Call(name, arg) if name == "sqrt" => {
            return MathList::single(Node::Radical {
                radicand: build(arg, 0),
                index: None,
            });
        }
        Call(name, arg) => {
            return join(
                MathList::single(Node::function(name)),
                None,
                group(DelimiterKind::Paren, build(arg, 0)),
            );
        }
        CallMulti(name, args) => {
            return join(
                MathList::single(Node::function(name)),
                None,
                group(DelimiterKind::Paren, arguments(args)),
            );
        }
        Index(a, args) => {
            return join(
                build(a, 5),
                None,
                group(DelimiterKind::Bracket, arguments(args)),
            );
        }
        Abs(a) => return group(DelimiterKind::Abs, build(a, 0)),
        Factorial(a) => return join(build(a, 5), None, symbols("!")),
        Equation(a, b) => (join(build(a, 1), Some('='), build(b, 1)), 0),
        Compare(a, op, b) => (join(build(a, 1), Some(comparison(*op)), build(b, 1)), 0),
        Piecewise(branches) => {
            return MathList::single(Node::Matrix {
                kind: MatrixKind::Cases,
                rows: branches
                    .iter()
                    .map(|(value, c)| vec![build(value, 0), condition(c)])
                    .collect(),
            });
        }
        Sum {
            var,
            start,
            end,
            body,
        }
        | Prod {
            var,
            start,
            end,
            body,
        }
        | Integral {
            var,
            lower: start,
            upper: end,
            body,
        } => {
            let kind = match expr {
                Sum { .. } => BigOpKind::Sum,
                Prod { .. } => BigOpKind::Prod,
                _ => BigOpKind::Integral,
            };
            let lower = if kind == BigOpKind::Integral {
                build(start, 0)
            } else {
                join(symbols(var), Some('='), build(start, 0))
            };
            let head = MathList::single(Node::BigOp {
                kind,
                lower: Some(lower),
                upper: Some(build(end, 0)),
            });
            let mut result = join(head, None, build(body, 2));
            if kind == BigOpKind::Integral {
                result.nodes.extend(symbols(&format!("d{var}")).nodes);
            }
            (result, 2)
        }
    };
    if prec < parent {
        group(DelimiterKind::Paren, body)
    } else {
        body
    }
}
