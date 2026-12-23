//! Real interval-set algebra: `[0,1] \cup (2,3)`, `\bigcup_{k=1}^{3} [k, k+\frac12]`,
//! `\bigcap_{n=1}^{5} (-\frac1n, \frac1n)`, `\mathbb{R} \setminus \{0\}`.
//!
//! A set is a finite union of disjoint intervals (points are degenerate closed intervals).
//! `( )` gives an open interval, `[ ]` a closed one, `\{a, b\}` a finite set.

use std::collections::HashMap;

use crate::ast::{BigOpKind, DelimiterKind, MathList, Node};
use crate::cas::{eval, mathlist_to_expr};

/// One interval `lo..hi` with closed/open ends; infinite ends are always open.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    pub lo: f64,
    pub lo_closed: bool,
    pub hi: f64,
    pub hi_closed: bool,
}

/// Sorted, disjoint, non-adjacent intervals.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct IntervalSet {
    pub parts: Vec<Interval>,
}

impl Interval {
    fn is_empty(&self) -> bool {
        self.lo > self.hi || (self.lo == self.hi && !(self.lo_closed && self.hi_closed))
    }
}

impl IntervalSet {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn reals() -> Self {
        Self::from_parts(vec![Interval {
            lo: f64::NEG_INFINITY,
            lo_closed: false,
            hi: f64::INFINITY,
            hi_closed: false,
        }])
    }

    pub fn from_parts(parts: Vec<Interval>) -> Self {
        let mut parts: Vec<Interval> = parts
            .into_iter()
            .map(|mut p| {
                p.lo_closed &= p.lo.is_finite();
                p.hi_closed &= p.hi.is_finite();
                p
            })
            .filter(|p| !p.is_empty())
            .collect();
        parts.sort_by(|a, b| a.lo.total_cmp(&b.lo).then(b.lo_closed.cmp(&a.lo_closed)));
        let mut out: Vec<Interval> = Vec::new();
        for p in parts {
            if let Some(last) = out.last_mut() {
                let touches = p.lo < last.hi || (p.lo == last.hi && (p.lo_closed || last.hi_closed));
                if touches {
                    if p.hi > last.hi {
                        last.hi = p.hi;
                        last.hi_closed = p.hi_closed;
                    } else if p.hi == last.hi {
                        last.hi_closed |= p.hi_closed;
                    }
                    continue;
                }
            }
            out.push(p);
        }
        Self { parts: out }
    }

    pub fn union(&self, o: &Self) -> Self {
        let mut parts = self.parts.clone();
        parts.extend(o.parts.iter().copied());
        Self::from_parts(parts)
    }

    pub fn complement(&self) -> Self {
        let mut out = Vec::new();
        let mut lo = f64::NEG_INFINITY;
        let mut lo_closed = false;
        for p in &self.parts {
            out.push(Interval { lo, lo_closed, hi: p.lo, hi_closed: !p.lo_closed });
            lo = p.hi;
            lo_closed = !p.hi_closed;
        }
        out.push(Interval { lo, lo_closed, hi: f64::INFINITY, hi_closed: false });
        Self::from_parts(out)
    }

    pub fn intersection(&self, o: &Self) -> Self {
        self.complement().union(&o.complement()).complement()
    }

    pub fn difference(&self, o: &Self) -> Self {
        self.intersection(&o.complement())
    }

    pub fn contains(&self, x: f64) -> bool {
        self.parts.iter().any(|p| {
            (p.lo < x || (p.lo == x && p.lo_closed)) && (x < p.hi || (x == p.hi && p.hi_closed))
        })
    }

    pub fn to_latex(&self) -> String {
        if self.parts.is_empty() {
            return "\\emptyset".into();
        }
        let num = |v: f64| -> String {
            if v == f64::INFINITY {
                "\\infty".into()
            } else if v == f64::NEG_INFINITY {
                "-\\infty".into()
            } else {
                // Exact fractions when the endpoint is a small-denominator rational.
                (1..=1000i64)
                    .find_map(|d| {
                        let n = (v * d as f64).round();
                        ((v * d as f64 - n).abs() < 1e-9 * (1.0 + v.abs()) && n.abs() < 1e12)
                            .then(|| crate::rational::Rational::new(n as i128, d as i128).map(|r| r.to_latex()))
                            .flatten()
                    })
                    .unwrap_or_else(|| crate::complex::format_real_precise(v))
            }
        };
        let (points, intervals): (Vec<&Interval>, Vec<&Interval>) =
            self.parts.iter().partition(|p| p.lo == p.hi);
        let mut pieces: Vec<String> = intervals
            .iter()
            .map(|p| {
                if p.lo == f64::NEG_INFINITY && p.hi == f64::INFINITY {
                    return "\\mathbb{R}".into();
                }
                format!(
                    "{}{}, {}{}",
                    if p.lo_closed { "\\left[" } else { "\\left(" },
                    num(p.lo),
                    num(p.hi),
                    if p.hi_closed { "\\right]" } else { "\\right)" }
                )
            })
            .collect();
        if !points.is_empty() {
            let list: Vec<String> = points.iter().map(|p| num(p.lo)).collect();
            pieces.push(format!("\\left\\{{ {} \\right\\}}", list.join(",\\; ")));
        }
        pieces.join(" \\cup ")
    }
}

#[derive(Clone, Copy)]
enum SetOp {
    Union,
    Intersection,
    Difference,
}

fn set_op(node: &Node) -> Option<SetOp> {
    let Node::Symbol { display, .. } = node else { return None };
    match display.as_str() {
        "∪" => Some(SetOp::Union),
        "∩" => Some(SetOp::Intersection),
        "∖" | "\\" => Some(SetOp::Difference),
        _ => None,
    }
}

fn value(list: &MathList, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let text = crate::export::to_unicode_plain(list);
    match text.trim() {
        "∞" | "+∞" => return Ok(f64::INFINITY),
        "-∞" | "−∞" => return Ok(f64::NEG_INFINITY),
        _ => {}
    }
    let expr = mathlist_to_expr(list)?;
    // An integer just above 2^53 can round back to the last safe endpoint.
    if let Some(q) = crate::eval_exact_rational(&expr, &HashMap::new())
        && q.is_integer()
        && q.num.unsigned_abs() > 1 << 53
    {
        return Err("Tam sayı uç noktası güvenli aralığın dışında".into());
    }
    eval(&expr, vars)
}

/// Split a list at top-level commas.
fn split_commas(list: &MathList) -> Vec<MathList> {
    let mut out = vec![Vec::new()];
    for node in &list.nodes {
        match node {
            Node::Symbol { display, .. } if display == "," => out.push(Vec::new()),
            other => out.last_mut().expect("non-empty").push(other.clone()),
        }
    }
    out.into_iter().map(MathList::from_nodes).collect()
}

/// An operand: an interval set, or ℕ / ℤ (only usable intersected with a bounded set).
enum Operand {
    Set(IntervalSet),
    Integers { min: Option<f64> },
}

// All integers in this closed range have an exact binary64 representation.
fn index_range(
    start: f64,
    end: f64,
    budget: usize,
) -> Result<std::ops::RangeInclusive<i64>, String> {
    const MAX: f64 = (1_u64 << 53) as f64;
    if start.abs() > MAX || end.abs() > MAX || !start.is_finite() || !end.is_finite() {
        return Err("Tam sayı indisi güvenli aralığın dışında".into());
    }
    let (lo, hi) = (start as i64, end as i64);
    if hi - lo >= budget as i64 {
        return Err("Tam sayı yineleme sınırı aşıldı".into());
    }
    Ok(lo..=hi)
}

fn integers_in(min: Option<f64>, s: &IntervalSet) -> Result<IntervalSet, String> {
    let mut parts = Vec::new();
    for p in &s.parts {
        let lo = p.lo.max(min.unwrap_or(f64::NEG_INFINITY));
        if !lo.is_finite() || !p.hi.is_finite() {
            return Err("ℕ/ℤ ile sınırsız bir kümenin kesişimi sonsuz bir tam sayı kümesidir; sınırlı bir aralıkla kesiştirin".into());
        }
        if lo > p.hi {
            continue;
        }
        for index in index_range(lo.ceil(), p.hi.floor(), 100_000 - parts.len())? {
            let k = index as f64;
            let probe = IntervalSet::from_parts(vec![*p]);
            if probe.contains(k) && min.is_none_or(|m| k >= m) {
                parts.push(Interval { lo: k, lo_closed: true, hi: k, hi_closed: true });
            }
        }
    }
    Ok(IntervalSet::from_parts(parts))
}

fn operand(nodes: &[Node], i: &mut usize, vars: &HashMap<String, f64>) -> Result<IntervalSet, String> {
    match operand_any(nodes, i, vars)? {
        Operand::Set(s) => Ok(s),
        Operand::Integers { .. } => Err("ℕ/ℤ yalnızca sınırlı bir kümeyle kesişim (∩) içinde kullanılabilir".into()),
    }
}

fn operand_any(nodes: &[Node], i: &mut usize, vars: &HashMap<String, f64>) -> Result<Operand, String> {
    if let Some(Node::Styled { body, .. }) = nodes.get(*i) {
        match crate::export::to_unicode_plain(body).trim() {
            "Z" => {
                *i += 1;
                return Ok(Operand::Integers { min: None });
            }
            "N" => {
                *i += 1;
                return Ok(Operand::Integers { min: Some(0.0) });
            }
            _ => {}
        }
    }
    if let Some(Node::Script { base, sup: Some(sup), sub: None }) = nodes.get(*i)
        && matches!(crate::export::to_unicode_plain(sup).trim(), "c" | "C" | "∁")
    {
        *i += 1;
        let mut j = 0;
        let inner = operand(&base.nodes, &mut j, vars)?;
        return Ok(Operand::Set(inner.complement()));
    }
    operand_set(nodes, i, vars).map(Operand::Set)
}

fn brace_set(body: &MathList, vars: &HashMap<String, f64>) -> Result<IntervalSet, String> {
    use crate::cas::Expr;
    let mut parts = Vec::new();
    if let Some(i) = body.nodes.iter().position(
        |n| matches!(n,Node::Symbol{display,..} if matches!(display.as_str(),"∣"|"|"|":")),
    ) {
        let Expr::Var(var) = mathlist_to_expr(&MathList::from_nodes(body.nodes[..i].to_vec()))?
        else {
            return Err("Küme koşulundan önce tek değişken bekleniyor".into());
        };
        let Expr::Compare(l, op, r) =
            mathlist_to_expr(&MathList::from_nodes(body.nodes[i + 1..].to_vec()))?
        else {
            return Err("Küme koşulu bir eşitsizlik olmalı".into());
        };
        crate::solve_exact::inequality_chart(&l, op, &r, &var, Some(&mut parts))?;
    } else {
        for item in split_commas(body).iter().filter(|m| !m.nodes.is_empty()) {
            let v = value(item, vars)?;
            parts.push(Interval {
                lo: v,
                hi: v,
                lo_closed: true,
                hi_closed: true,
            });
        }
    }
    Ok(IntervalSet::from_parts(parts))
}

/// Parse one operand starting at `nodes[*i]`.
fn operand_set(nodes: &[Node], i: &mut usize, vars: &HashMap<String, f64>) -> Result<IntervalSet, String> {
    let node = nodes.get(*i).ok_or("Küme ifadesinde işlenen eksik")?;
    *i += 1;
    match node {
        Node::Delimiter { kind: kind @ (DelimiterKind::Paren | DelimiterKind::Bracket), body } => {
            let parts = split_commas(body);
            if parts.len() == 1 {
                // Parenthesised set expression.
                return expression(&body.nodes, vars);
            }
            let [lo, hi] = parts.as_slice() else {
                return Err("Aralık iki uç noktayla yazılmalı: [a, b] veya (a, b)".into());
            };
            let closed = matches!(kind, DelimiterKind::Bracket);
            Ok(IntervalSet::from_parts(vec![Interval {
                lo: value(lo, vars)?,
                lo_closed: closed,
                hi: value(hi, vars)?,
                hi_closed: closed,
            }]))
        }
        Node::Delimiter {
            kind: DelimiterKind::Brace,
            body,
        } => brace_set(body, vars),
        Node::Symbol { display, .. } if display == "{" => {
            // Flat `\{ a, b \}`: gather up to the matching `\}`.
            let mut depth = 1;
            let start = *i;
            while let Some(n) = nodes.get(*i) {
                if let Node::Symbol { display, .. } = n {
                    match display.as_str() {
                        "{" => depth += 1,
                        "}" => depth -= 1,
                        _ => {}
                    }
                }
                *i += 1;
                if depth == 0 {
                    break;
                }
            }
            if depth != 0 {
                return Err("Kapatılmamış küme parantezi \\{".into());
            }
            let body = MathList::from_nodes(nodes[start..*i - 1].to_vec());
            brace_set(&body, vars)
        }
        Node::Styled { body, .. } if crate::export::to_unicode_plain(body).trim() == "R" => Ok(IntervalSet::reals()),
        Node::Symbol { display, .. } if display == "∅" => Ok(IntervalSet::empty()),
        Node::Symbol { display, .. } if display == "ℝ" => Ok(IntervalSet::reals()),
        Node::BigOp { kind: kind @ (BigOpKind::BigCup | BigOpKind::BigCap), lower, upper } => {
            let lower = lower.as_ref().ok_or("⋃/⋂ için alt sınır gerekli: _{k=1}")?;
            let upper = upper.as_ref().ok_or("⋃/⋂ için üst sınır gerekli: ^{n}")?;
            let lower_text = crate::export::to_unicode_plain(lower);
            let (var, start) = lower_text.split_once('=').ok_or("Alt sınır k=1 biçiminde olmalı")?;
            let var = var.trim().to_string();
            let start = value(&crate::parse_auto(start.trim()), vars)?;
            let end = value(upper, vars)?;
            if start.fract() != 0.0 || end.fract() != 0.0 {
                return Err("⋃/⋂ indisleri tam sayı olmalı".into());
            }
            let body_start = *i;
            let mut acc: Option<IntervalSet> = None;
            let mut body_end = body_start;
            for k in index_range(start, end, 10_000)? {
                let mut local = vars.clone();
                local.insert(var.clone(), k as f64);
                let mut j = body_start;
                let term = operand(nodes, &mut j, &local)?;
                body_end = j;
                acc = Some(match (acc, kind) {
                    (None, _) => term,
                    (Some(a), BigOpKind::BigCup) => a.union(&term),
                    (Some(a), _) => a.intersection(&term),
                });
            }
            if body_end == body_start {
                // Empty index range: skip the body.
                let mut j = body_start;
                operand(nodes, &mut j, vars).ok();
                body_end = j;
            }
            *i = body_end;
            Ok(acc.unwrap_or_else(|| match kind {
                BigOpKind::BigCup => IntervalSet::empty(),
                _ => IntervalSet::reals(),
            }))
        }
        _ => Err(format!(
            "Küme ifadesinde beklenmeyen öğe: {}",
            crate::export::to_unicode_plain(&MathList::from_nodes(vec![node.clone()]))
        )),
    }
}

/// `∩` binds tighter than `∪` and `∖` (left to right).
fn expression(nodes: &[Node], vars: &HashMap<String, f64>) -> Result<IntervalSet, String> {
    let mut i = 0;
    let mut terms: Vec<(SetOp, IntervalSet)> = Vec::new();
    let mut pending = SetOp::Union;
    loop {
        // ℕ/ℤ factors are applied after the bounded factors of the same ∩-chain.
        let mut integer_filters: Vec<Option<f64>> = Vec::new();
        let mut term: Option<IntervalSet> = None;
        loop {
            match operand_any(nodes, &mut i, vars)? {
                Operand::Set(s) => term = Some(match term { None => s, Some(t) => t.intersection(&s) }),
                Operand::Integers { min } => integer_filters.push(min),
            }
            if let Some(SetOp::Intersection) = nodes.get(i).and_then(set_op) {
                i += 1;
            } else {
                break;
            }
        }
        let mut term = term.ok_or("ℕ/ℤ yalnızca sınırlı bir kümeyle kesişim (∩) içinde kullanılabilir")?;
        for min in integer_filters {
            term = integers_in(min, &term)?;
        }
        terms.push((pending, term));
        match nodes.get(i) {
            None => break,
            Some(n) => {
                pending = set_op(n).ok_or_else(|| "Küme işlemi bekleniyordu (∪, ∩, ∖)".to_string())?;
                i += 1;
            }
        }
    }
    let mut acc = IntervalSet::empty();
    for (op, t) in terms {
        acc = match op {
            SetOp::Union => acc.union(&t),
            SetOp::Difference => acc.difference(&t),
            SetOp::Intersection => acc.intersection(&t),
        };
    }
    Ok(acc)
}

/// Evaluate a real interval-set expression written in LaTeX.
pub fn evaluate_set(list: &MathList) -> Result<IntervalSet, String> {
    expression(&list.nodes, &HashMap::new())
}

/// LaTeX in, LaTeX out: `[0,1] \cup [1,2]` → `\left[0, 2\right]`.
/// Half-open intervals `[a,b)` / `(a,b]` are accepted.
pub fn evaluate_set_latex(source: &str) -> Result<String, String> {
    Ok(evaluate_set(&crate::parse_auto(&normalize_half_open(source)))?.to_latex())
}

/// Rewrite `[a,b)` as `([a,b] \setminus \{b\})` and `(a,b]` as `((a,b) \cup \{b\})`, so the
/// LaTeX parser (which pairs brackets of one kind) sees only matched delimiters.
pub fn normalize_half_open(src: &str) -> String {
    let src = src.replace("\\left[", "[").replace("\\left(", "(").replace("\\right]", "]").replace("\\right)", ")");
    let chars: Vec<char> = src.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c == '[' || c == '(' {
            // Find the closer at depth 0 (any bracket kind), tracking braces separately.
            let (mut depth, mut braces, mut j, mut commas) = (0i32, 0i32, i + 1, 0);
            let mut close = None;
            while j < chars.len() {
                match chars[j] {
                    '{' => braces += 1,
                    '}' => braces -= 1,
                    '[' | '(' if braces == 0 => depth += 1,
                    ']' | ')' if braces == 0 => {
                        if depth == 0 {
                            close = Some(j);
                            break;
                        }
                        depth -= 1;
                    }
                    ',' if braces == 0 && depth == 0 => commas += 1,
                    _ => {}
                }
                j += 1;
            }
            if let Some(j) = close {
                let inner: String = chars[i + 1..j].iter().collect();
                let inner = normalize_half_open(&inner);
                let closer = chars[j];
                let mixed = (c == '[') != (closer == ']');
                if mixed && commas == 1 {
                    let (a, b) = inner.split_once(',').map(|(a, b)| (a.trim().to_string(), b.trim().to_string())).unwrap_or_default();
                    if c == '[' {
                        out.push_str(&format!("([{a}, {b}] \\setminus \\{{{b}\\}})"));
                    } else {
                        out.push_str(&format!("(({a}, {b}) \\cup \\{{{b}\\}})"));
                    }
                } else {
                    out.push(c);
                    out.push_str(&inner);
                    out.push(closer);
                }
                i = j + 1;
                continue;
            }
        }
        out.push(c);
        i += 1;
    }
    out
}
