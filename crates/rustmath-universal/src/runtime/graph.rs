//! Bottom-up equality saturation for a deliberately small, IEEE-safe language.
//! Each e-node refers to child e-classes. Equivalent forms are interned into
//! the same class before parents are built, so congruence is maintained
//! without a global rebuild. No reassociation, x/x, 0*x or x-x rewrites.
use super::{Budget, Error};
use rustmath_core::Expr;
use std::collections::HashMap;

#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub(super) enum Op {
    X,
    Lit(u64),
    Add,
    Sub,
    Mul,
    Div,
    Neg,
    Square,
    Sin,
    Cos,
    Exp,
    Sqrt,
    Ln,
}
use Op::*;
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub(super) struct Node(pub Op, pub usize, pub usize);
impl Node {
    pub fn arity(self) -> usize {
        match self.0 {
            X | Lit(_) => 0,
            Add | Sub | Mul | Div => 2,
            _ => 1,
        }
    }
    pub fn cost(self) -> usize {
        match self.0 {
            X | Lit(_) => 0,
            Sin | Cos | Exp | Ln => 24,
            Div | Sqrt => 6,
            Mul => 2,
            _ => 1,
        }
    }
}
#[derive(Default)]
struct Graph {
    classes: Vec<Vec<Node>>,
    index: HashMap<Node, usize>,
    visits: usize,
}
impl Graph {
    fn build(&mut self, e: &Expr, var: &str, b: Budget, depth: usize) -> Result<usize, Error> {
        self.visits += 1;
        if depth > 128
            || self.visits > b.max_nodes
            || self.visits > b.max_ops
            || self.visits > b.max_bytes / 768
        {
            return Err(Error::Budget);
        }
        let binary = match e {
            Expr::Add(..) => Add,
            Expr::Sub(..) => Sub,
            Expr::Mul(..) => Mul,
            Expr::Div(..) => Div,
            Expr::Neg(_) => Neg,
            Expr::Num(v) if v.is_finite() => Lit(v.to_bits()),
            Expr::Var(s) if s == var => X,
            Expr::Pow(_, p) if matches!(p.as_ref(),Expr::Num(x) if *x==2.) => Square,
            Expr::Call(f, _) => match f.as_str() {
                "sin" => Sin,
                "cos" => Cos,
                "exp" => Exp,
                "sqrt" => Sqrt,
                "ln" => Ln,
                _ => return Err(Error::Unsupported),
            },
            _ => return Err(Error::Unsupported),
        };
        let child = |g: &mut Self, x: &Expr| g.build(x, var, b, depth + 1);
        let (left, right) = match e {
            Expr::Add(x, y) | Expr::Sub(x, y) | Expr::Mul(x, y) | Expr::Div(x, y) => {
                (child(self, x)?, child(self, y)?)
            }
            Expr::Neg(x) | Expr::Call(_, x) | Expr::Pow(x, _) => (child(self, x)?, 0),
            _ => (0, 0),
        };
        let key = Node(binary, left, right);
        if let Some(&id) = self.index.get(&key) {
            return Ok(id);
        }
        let lit = |i: usize, x: f64| self.classes[i].contains(&Node(Lit(x.to_bits()), 0, 0));
        let equivalent = match binary {
            Mul | Div if lit(right, 1.) => Some(left),
            Mul if lit(left, 1.) => Some(right),
            Sub if lit(right, 0.) => Some(left),
            Neg => self.classes[left]
                .iter()
                .find_map(|n| (n.0 == Neg).then_some(n.1)),
            _ => None,
        };
        let id = equivalent.unwrap_or_else(|| {
            self.classes.push(Vec::new());
            self.classes.len() - 1
        });
        let mut insert = |n| {
            if self.index.insert(n, id).is_none() {
                self.classes[id].push(n);
            }
        };
        insert(key);
        match binary {
            Mul | Add => insert(Node(binary, right, left)),
            Square => insert(Node(Mul, left, left)),
            _ => {}
        }
        if binary == Mul && left == right {
            insert(Node(Square, left, 0));
        }
        Ok(id)
    }
}

pub(super) fn extract(e: &Expr, var: &str, b: Budget) -> Result<(Vec<Node>, usize, usize), Error> {
    let mut g = Graph::default();
    let root = g.build(e, var, b, 0)?;
    // Positive-cost identity expansions form cycles. Every class also
    // has an acyclic representative referencing only earlier classes.
    let mut best = Vec::<Node>::new();
    for (id, class) in g.classes.iter().enumerate() {
        let choice = class
            .iter()
            .copied()
            .filter(|n| (n.arity() == 0 || n.1 < id) && (n.arity() < 2 || n.2 < id))
            .min_by_key(|n| n.cost())
            .ok_or(Error::Unsupported)?;
        best.push(choice);
    }
    let mut keep = vec![false; best.len()];
    keep[root] = true;
    for (i, &n) in best.iter().enumerate().rev() {
        if keep[i] {
            if n.arity() > 0 {
                keep[n.1] = true;
            }
            if n.arity() > 1 {
                keep[n.2] = true;
            }
        }
    }
    let mut slots = vec![0; best.len()];
    let mut ops = Vec::new();
    for (i, &Node(op, l, r)) in best.iter().enumerate() {
        if keep[i] {
            slots[i] = ops.len();
            ops.push(Node(op, slots[l], slots[r]));
        }
    }
    Ok((ops, g.visits, g.index.len()))
}
