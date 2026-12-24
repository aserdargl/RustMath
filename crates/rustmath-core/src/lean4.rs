use std::collections::BTreeSet;

use crate::ast::{
    BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, StyleKind, SymbolClass,
};
use crate::export::to_unicode_plain;
use crate::parser::parse_latex;
use crate::steps::SolutionStep;

/// Translate a RustMath `MathList` AST into idiomatic **Lean 4 / Mathlib** expression syntax.
///
/// Handles implicit multiplication (`2x` -> `2 * x`), Mathlib `Real.*` functions,
/// `Finset.Icc` big operators (`∑`, `∏`), `MeasureTheory` interval integrals (`∫ x in a..b, ...`),
/// `Matrix.of` notation (`!![1, 2; 3, 4]`), piecewise `if ... then ... else ...`, and quantifiers.
pub fn to_lean4(list: &MathList) -> String {
    let merged = list.merge_number_bases();
    let nodes = &merged.nodes;
    if nodes.is_empty() {
        return String::new();
    }

    let mut out = String::new();
    let mut i = 0usize;

    while i < nodes.len() {
        // Detect BigOp followed by its integrand / summand
        if let Node::BigOp { kind, lower, upper } = &nodes[i] {
            match kind {
                BigOpKind::Sum | BigOpKind::Prod => {
                    let sym = if *kind == BigOpKind::Sum { "∑" } else { "∏" };
                    let (var, lo_expr) = split_index_assignment(lower.as_ref());
                    let hi_expr = upper
                        .as_ref()
                        .map(to_lean4)
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| "n".to_string());
                    let rest = MathList::from_nodes(nodes[i + 1..].to_vec());
                    let body = to_lean4(&rest);
                    let body_str = if body.is_empty() { "0".to_string() } else { body };
                    if !out.is_empty() && !out.ends_with(' ') {
                        out.push(' ');
                    }
                    out.push_str(&format!(
                        "{} {} ∈ Finset.Icc ({}) ({}), {}",
                        sym, var, lo_expr, hi_expr, body_str
                    ));
                    break;
                }
                BigOpKind::Integral => {
                    let lo = lower
                        .as_ref()
                        .map(to_lean4)
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| "a".to_string());
                    let hi = upper
                        .as_ref()
                        .map(to_lean4)
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| "b".to_string());
                    let (integrand_nodes, var) = extract_differential(&nodes[i + 1..]);
                    let integrand = to_lean4(&MathList::from_nodes(integrand_nodes));
                    if !out.is_empty() && !out.ends_with(' ') {
                        out.push(' ');
                    }
                    out.push_str(&format!("∫ {} in ({})..({}), {}", var, lo, hi, integrand));
                    break;
                }
                BigOpKind::Limit => {
                    let (var, target) = split_limit_arrow(lower.as_ref());
                    let rest = MathList::from_nodes(nodes[i + 1..].to_vec());
                    let body = to_lean4(&rest);
                    if !out.is_empty() && !out.ends_with(' ') {
                        out.push(' ');
                    }
                    out.push_str(&format!(
                        "Filter.limUnder (nhds ({})) (fun {} => {})",
                        target, var, body
                    ));
                    break;
                }
                _ => {}
            }
        }

        // Insert implicit multiplication `*` between adjacent value atoms (e.g. `2x`, `x y`, `2(x+1)`, `x sin(y)`)
        if i > 0 && needs_implicit_mul(&nodes[i - 1], &nodes[i]) {
            out.push_str(" * ");
        } else if i > 0 && needs_space(&nodes[i - 1], &nodes[i]) && !out.ends_with(' ') {
            out.push(' ');
        }

        // The exponent belongs to the application in both common LaTeX forms.
        if let Some(next) = nodes.get(i + 1) {
            let powered = match (&nodes[i], next) {
                (Node::Script { base, sup: Some(power), sub: None }, arg)
                    if matches!(base.nodes.as_slice(), [Node::Function { .. }]) =>
                    Some((to_lean4(base), node_to_lean4(arg), power)),
                (Node::Function { name }, Node::Script { base, sup: Some(power), sub: None })
                    if matches!(base.nodes.as_slice(), [Node::Delimiter { kind: DelimiterKind::Paren, .. }]) =>
                    Some((map_lean_function(name).to_owned(), to_lean4(base), power)),
                _ => None,
            };
            if let Some((function,arg,power)) = powered {
                out.push_str(&format!("({function} ({arg})) ^ ({})", to_lean4(power)));
                i += 2;
                continue;
            }
        }

        // Named function applied to next delimiter/atom: `\sin(x)` -> `Real.sin (x)`
        if let Node::Function { name } = &nodes[i] {
            let lean_fn = map_lean_function(name);
            if i + 1 < nodes.len() {
                let arg = node_to_lean4(&nodes[i + 1]);
                let grouped = lean_group(arg);
                let wrapped = if grouped.starts_with('(') {
                    grouped
                } else {
                    format!("({grouped})")
                };
                out.push_str(&format!("{} {}", lean_fn, wrapped));
                i += 2;
                continue;
            } else {
                out.push_str(lean_fn);
                i += 1;
                continue;
            }
        }

        out.push_str(&node_to_lean4(&nodes[i]));
        i += 1;
    }

    // Collapse any double spaces produced around operators
    let mut cleaned = out.trim().to_string();
    while cleaned.contains("  ") {
        cleaned = cleaned.replace("  ", " ");
    }
    cleaned.replace("( ", "(").replace(" )", ")")
}

/// Generate a complete, copy-paste-ready **Lean 4 / Mathlib theorem skeleton** from a `MathList`.
///
/// Automatically extracts free variables as `(x y : ℝ)` parameters and chooses an appropriate
/// Mathlib tactic (`ring`, `linarith`, `nlinarith`, `field_simp`, or `sorry`).
pub fn generate_lean4_theorem(list: &MathList, theorem_name: &str) -> String {
    generate_lean4_theorem_with_assumptions(list, theorem_name, &crate::assumptions::AssumptionContext::new())
}

/// Generate a Lean 4 theorem with explicit variable domain/sign hypotheses derived from an [`AssumptionContext`](crate::assumptions::AssumptionContext).
///
/// Emits `(x : ℝ) (hx_pos : 0 < x)` for positive reals, `(n : ℤ)` for integers, `(hx_ne : x ≠ 0)` for non-zero, etc.
pub fn generate_lean4_theorem_with_assumptions(
    list: &MathList,
    theorem_name: &str,
    ctx: &crate::assumptions::AssumptionContext,
) -> String {
    let lean_expr = to_lean4(list);
    let mut vars = BTreeSet::new();
    collect_free_vars(list, &mut vars);

    let safe_name: String = theorem_name
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
        .collect();
    let thm_name = if safe_name.is_empty() {
        "rustmath_thm".to_string()
    } else {
        safe_name
    };

    let mut real_vars = Vec::new();
    let mut int_vars = Vec::new();
    let mut hyp_binders = Vec::new();

    for v in &vars {
        if ctx.has(v, crate::assumptions::Assumption::Integer) {
            int_vars.push(v.clone());
        } else {
            real_vars.push(v.clone());
        }
        if ctx.has(v, crate::assumptions::Assumption::Positive) {
            hyp_binders.push(format!("(h{}_pos : 0 < {})", v, v));
        } else if ctx.has(v, crate::assumptions::Assumption::NonNegative) {
            hyp_binders.push(format!("(h{}_nonneg : 0 ≤ {})", v, v));
        } else if ctx.has(v, crate::assumptions::Assumption::Negative) {
            hyp_binders.push(format!("(h{}_neg : {} < 0)", v, v));
        } else if ctx.has(v, crate::assumptions::Assumption::NonZero) {
            hyp_binders.push(format!("(h{}_ne : {} ≠ 0)", v, v));
        }
        if ctx.has(v, crate::assumptions::Assumption::Even) {
            hyp_binders.push(format!("(h{}_even : Even {})", v, v));
        } else if ctx.has(v, crate::assumptions::Assumption::Odd) {
            hyp_binders.push(format!("(h{}_odd : Odd {})", v, v));
        }
    }

    let mut binder_parts = Vec::new();
    if !real_vars.is_empty() {
        binder_parts.push(format!("({} : ℝ)", real_vars.join(" ")));
    }
    if !int_vars.is_empty() {
        binder_parts.push(format!("({} : ℤ)", int_vars.join(" ")));
    }
    binder_parts.extend(hyp_binders);

    let binders = if binder_parts.is_empty() {
        String::new()
    } else {
        format!(" {}", binder_parts.join(" "))
    };

    let tactic = suggest_lean4_tactic(&lean_expr);
    let (imports, namespaces) = if tactic == "ring" && elementary(&lean_expr) {
        (RING_IMPORTS, "Real")
    } else {
        ("import Mathlib", "Real BigOperators")
    };

    format!(
        "{imports}\n\nopen {namespaces}\n\ntheorem {}{} :\n    {} := by\n  {}\n",
        thm_name, binders, lean_expr, tactic
    )
}

/// Parse a **Lean 4 / Mathlib** mathematical expression back into a RustMath 2D `MathList` AST
/// so Lean 4 goals, theorems, and expressions can be rendered as publication-grade TeX math.
pub fn parse_lean4(input: &str) -> MathList {
    let mut s = input.trim().to_string();

    // Strip optional `theorem name ... :` header and `:= by ...` proof tail if pasted as a full theorem
    if let Some(idx) = s.find(":= by") {
        s.truncate(idx);
    } else if let Some(idx) = s.find(":=") {
        s.truncate(idx);
    }
    if (s.starts_with("theorem ") || s.starts_with("lemma ") || s.starts_with("example "))
        && let Some(colon) = s.rfind(':') {
            s = s[colon + 1..].trim().to_string();
        }

    // Translate Lean 4 / Mathlib notation to LaTeX for rich 2D AST parsing
    // 1. Mathlib `!![1, 2; 3, 4]` matrix literal -> `\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}`
    s = convert_lean_matrices(&s);

    // 2. Mathlib `∑ i ∈ Finset.Icc a b, body` -> `\sum_{i=a}^{b} body`
    s = convert_lean_bigops(&s, "∑", "\\sum");
    s = convert_lean_bigops(&s, "∏", "\\prod");

    // 3. Mathlib `∫ x in a..b, body` -> `\int_{a}^{b} body \, dx`
    s = convert_lean_integrals(&s);

    // 4. Mathlib Real.* functions & constants
    let replacements: &[(&str, &str)] = &[
        ("Real.pi", "\\pi"),
        ("Real.sqrt", "\\sqrt"),
        ("Real.sin", "\\sin"),
        ("Real.cos", "\\cos"),
        ("Real.tan", "\\tan"),
        ("Real.exp", "\\exp"),
        ("Real.log", "\\ln"),
        ("Real.arcsin", "\\arcsin"),
        ("Real.arccos", "\\arccos"),
        ("Real.arctan", "\\arctan"),
        ("Real.sinh", "\\sinh"),
        ("Real.cosh", "\\cosh"),
        ("Real.tanh", "\\tanh"),
        ("Matrix.det", "\\det"),
        ("ℝ", "\\mathbb{R}"),
        ("ℕ", "\\mathbb{N}"),
        ("ℤ", "\\mathbb{Z}"),
        ("ℚ", "\\mathbb{Q}"),
        ("ℂ", "\\mathbb{C}"),
        ("∀", "\\forall "),
        ("∃", "\\exists "),
        ("≤", "\\leq "),
        ("≥", "\\geq "),
        ("≠", "\\neq "),
        ("∈", "\\in "),
        ("∉", "\\notin "),
        ("↔", "\\iff "),
        ("→", "\\to "),
        ("∧", "\\land "),
        ("∨", "\\lor "),
        ("¬", "\\neg "),
        (" * ", " \\cdot "),
    ];
    for (from, to) in replacements {
        s = s.replace(from, to);
    }

    // Convert `\sqrt (expr)` -> `\sqrt{expr}` for clean radical rendering
    s = convert_sqrt_parens(&s);

    parse_latex(&s)
}

fn node_to_lean4(node: &Node) -> String {
    match node {
        Node::Symbol { display, latex, .. } => match display.as_str() {
            "π" => "Real.pi".to_string(),
            "∞" => "⊤".to_string(),
            "−" | "-" => " - ".to_string(),
            "+" => " + ".to_string(),
            "×" | "·" => " * ".to_string(),
            "÷" => " / ".to_string(),
            "=" => " = ".to_string(),
            "≠" => " ≠ ".to_string(),
            "<" => " < ".to_string(),
            ">" => " > ".to_string(),
            "≤" => " ≤ ".to_string(),
            "≥" => " ≥ ".to_string(),
            "∈" => " ∈ ".to_string(),
            "∉" => " ∉ ".to_string(),
            "⊂" => " ⊂ ".to_string(),
            "⊆" => " ⊆ ".to_string(),
            "∪" => " ∪ ".to_string(),
            "∩" => " ∩ ".to_string(),
            "∀" => "∀ ".to_string(),
            "∃" => "∃ ".to_string(),
            "⇒" | "→" => " → ".to_string(),
            "⇔" | "↔" => " ↔ ".to_string(),
            "∧" => " ∧ ".to_string(),
            "∨" => " ∨ ".to_string(),
            "¬" => "¬".to_string(),
            "," => ", ".to_string(),
            _ if latex == "\\cdot" => " * ".to_string(),
            _ => display.clone(),
        },
        Node::Function { name } => map_lean_function(name).to_string(),
        Node::Fraction { num, den, kind } => {
            let n = to_lean4(num);
            let d = to_lean4(den);
            if *kind == FractionKind::Binomial {
                format!("Nat.choose ({}) ({})", n, d)
            } else {
                format!("({}) / ({})", n, d)
            }
        }
        Node::Radical { radicand, index } => {
            let r = to_lean4(radicand);
            match index {
                None => format!("Real.sqrt ({})", r),
                Some(idx) => format!("({}) ^ ((1 : ℝ) / ({}))", r, to_lean4(idx)),
            }
        }
        Node::Script { base, sup, sub } => {
            let mut b = to_lean4(base);
            if let Some(lo) = sub {
                let s = to_unicode_plain(lo);
                if !s.is_empty() {
                    b = format!("{}_{}", b, s.replace(' ', ""));
                }
            }
            if let Some(hi) = sup {
                let e = to_lean4(hi);
                let base_wrapped = lean_group(b);
                let exp_wrapped = lean_group(e);
                format!("{} ^ {}", base_wrapped, exp_wrapped)
            } else {
                b
            }
        }
        Node::BigOp { kind, .. } => kind.symbol().to_string(),
        Node::Delimiter { kind, body } => {
            let inner = to_lean4(body);
            match kind {
                DelimiterKind::Abs => format!("|{}|", inner),
                DelimiterKind::Norm => format!("‖{}‖", inner),
                DelimiterKind::Floor => format!("⌊{}⌋", inner),
                DelimiterKind::Ceil => format!("⌈{}⌉", inner),
                _ => format!("({})", inner),
            }
        }
        Node::Matrix { kind, rows } => {
            if *kind == MatrixKind::Cases {
                let mut expr = String::from("0");
                for row in rows.iter().rev() {
                    if row.len() >= 2 {
                        let val = to_lean4(&row[0]);
                        let cond = to_lean4(&row[1]);
                        if cond.trim().is_empty() || cond.contains("otherwise") || cond.contains("else") {
                            expr = val;
                        } else {
                            expr = format!("if {} then {} else {}", cond, val, expr);
                        }
                    } else if let Some(first) = row.first() {
                        expr = to_lean4(first);
                    }
                }
                expr
            } else {
                let row_strs: Vec<String> = rows
                    .iter()
                    .map(|r| r.iter().map(to_lean4).collect::<Vec<_>>().join(", "))
                    .collect();
                let mat = format!("!![{}]", row_strs.join("; "));
                if *kind == MatrixKind::Pipe {
                    format!("Matrix.det {}", mat)
                } else {
                    mat
                }
            }
        }
        Node::Accent { body, .. } => to_lean4(body),
        Node::Styled { style, body } => match style {
            StyleKind::Blackboard => {
                let raw = to_unicode_plain(body);
                match raw.trim() {
                    "R" => "ℝ".to_string(),
                    "N" => "ℕ".to_string(),
                    "Z" => "ℤ".to_string(),
                    "Q" => "ℚ".to_string(),
                    "C" => "ℂ".to_string(),
                    other => other.to_string(),
                }
            }
            // Quantities have no Lean translation here; `sorry` keeps the proof from being accepted.
            StyleKind::Unit => format!("(sorry /- birim: {} -/)", crate::units::unit_text(body)),
            StyleKind::Space(_) | StyleKind::Phantom | StyleKind::NoTag | StyleKind::EquationTag => {
                String::new()
            }
            StyleKind::CustomDelim(l, r) => {
                let inner = to_lean4(body);
                if *l == '.' || *r == '.' {
                    inner
                } else {
                    format!("({})", inner)
                }
            }
            _ => to_lean4(body),
        },
        Node::Placeholder => "_".to_string(),
    }
}

/// Parenthesize `text` unless it is a single token or one pair already encloses all of it.
/// `(a) / (b)` starts and ends with parentheses but still needs its own pair.
fn lean_group(text: String) -> String {
    let mut depth = 0i32;
    let enclosed = text.starts_with('(')
        && text.ends_with(')')
        && text.char_indices().all(|(i, c)| {
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                _ => {}
            }
            depth > 0 || i + c.len_utf8() == text.len()
        });
    if enclosed || !text.contains(' ') { text } else { format!("({text})") }
}

fn map_lean_function(name: &str) -> &str {
    match name {
        "sin" => "Real.sin",
        "cos" => "Real.cos",
        "tan" => "Real.tan",
        "exp" => "Real.exp",
        "ln" => "Real.log",
        "log" => "Real.log",
        "arcsin" => "Real.arcsin",
        "arccos" => "Real.arccos",
        "arctan" => "Real.arctan",
        "sinh" => "Real.sinh",
        "cosh" => "Real.cosh",
        "tanh" => "Real.tanh",
        "det" => "Matrix.det",
        "min" => "min",
        "max" => "max",
        other => other,
    }
}

fn is_value_node(node: &Node) -> bool {
    match node {
        Node::Symbol { class, .. } => matches!(class, SymbolClass::Ordinary | SymbolClass::Number),
        Node::Fraction { .. }
        | Node::Radical { .. }
        | Node::Script { .. }
        | Node::Delimiter { .. } => true,
        Node::Styled { style, .. } => !matches!(
            style,
            StyleKind::Space(_) | StyleKind::NoTag | StyleKind::EquationTag | StyleKind::MiddleDelim(_)
        ),
        _ => false,
    }
}

fn needs_implicit_mul(prev: &Node, next: &Node) -> bool {
    // Do not insert `*` between consecutive digits (`123`) or after quantifiers (`∀ x`)
    if let (
        Node::Symbol { class: SymbolClass::Number, .. },
        Node::Symbol { class: SymbolClass::Number, .. },
    ) = (prev, next)
    {
        return false;
    }
    if let Node::Symbol { display, .. } = prev
        && matches!(display.as_str(), "∀" | "∃" | "¬") {
            return false;
        }
    is_value_node(prev) && (is_value_node(next) || matches!(next, Node::Function { .. }))
}

fn needs_space(prev: &Node, next: &Node) -> bool {
    matches!(prev, Node::Symbol { class: SymbolClass::Relation | SymbolClass::Binary, .. })
        || matches!(next, Node::Symbol { class: SymbolClass::Relation | SymbolClass::Binary, .. })
}

fn split_index_assignment(lower: Option<&MathList>) -> (String, String) {
    let Some(lo) = lower else {
        return ("i".to_string(), "1".to_string());
    };
    let text = to_lean4(lo);
    if let Some((lhs, rhs)) = text.split_once('=') {
        (lhs.trim().to_string(), rhs.trim().to_string())
    } else {
        ("i".to_string(), if text.is_empty() { "1".to_string() } else { text })
    }
}

fn split_limit_arrow(lower: Option<&MathList>) -> (String, String) {
    let Some(lo) = lower else {
        return ("x".to_string(), "0".to_string());
    };
    let text = to_lean4(lo);
    if let Some((lhs, rhs)) = text.split_once('→') {
        (lhs.trim().to_string(), rhs.trim().to_string())
    } else {
        ("x".to_string(), "0".to_string())
    }
}

fn extract_differential(nodes: &[Node]) -> (Vec<Node>, String) {
    // Look for trailing `d x` pattern at the end of the integrand
    let mut trimmed: Vec<Node> = nodes
        .iter()
        .filter(|n| !matches!(n, Node::Styled { style: StyleKind::Space(_), .. }))
        .cloned()
        .collect();
    if trimmed.len() >= 2 {
        let last = trimmed.last().cloned();
        let prev = trimmed.get(trimmed.len() - 2).cloned();
        if let (
            Some(Node::Symbol { display: d, .. }),
            Some(Node::Symbol { display: var, class: SymbolClass::Ordinary, .. }),
        ) = (prev, last)
            && d == "d" && var.len() == 1 {
                trimmed.truncate(trimmed.len() - 2);
                return (trimmed, var);
            }
    }
    (trimmed, "x".to_string())
}

fn collect_free_vars(list: &MathList, vars: &mut BTreeSet<String>) {
    for node in &list.nodes {
        match node {
            Node::Symbol { display, class: SymbolClass::Ordinary, .. } => {
                if crate::symbolic_proof::variable(display)
                    && !matches!(display.as_str(), "d" | "e" | "i")
                {
                    vars.insert(display.clone());
                }
            }
            Node::Fraction { num, den, .. } => {
                collect_free_vars(num, vars);
                collect_free_vars(den, vars);
            }
            Node::Radical { radicand, index } => {
                collect_free_vars(radicand, vars);
                if let Some(i) = index {
                    collect_free_vars(i, vars);
                }
            }
            Node::Script { base, sup, sub } => {
                collect_free_vars(base, vars);
                if let Some(s) = sup {
                    collect_free_vars(s, vars);
                }
                if let Some(s) = sub {
                    collect_free_vars(s, vars);
                }
            }
            Node::Styled { style: StyleKind::Unit, .. } => {}
            Node::Delimiter { body, .. } | Node::Accent { body, .. } | Node::Styled { body, .. } => {
                collect_free_vars(body, vars);
            }
            _ => {}
        }
    }
}

fn suggest_lean4_tactic(lean_expr: &str) -> &'static str {
    if lean_expr.contains("Real.sin")
        || lean_expr.contains("Real.cos")
        || lean_expr.contains("Real.sqrt")
        || lean_expr.contains('∫')
        || lean_expr.contains('∑')
        || lean_expr.contains("Filter.")
    {
        "sorry"
    } else if lean_expr.contains('≤') || lean_expr.contains('≥') || lean_expr.contains('<') || lean_expr.contains('>') {
        if lean_expr.contains('^') {
            "nlinarith"
        } else {
            "linarith"
        }
    } else if lean_expr.contains('/') {
        "field_simp; ring"
    } else if lean_expr.contains('=') {
        "ring"
    } else {
        "sorry"
    }
}

fn convert_lean_matrices(s: &str) -> String {
    let mut out = s.to_string();
    while let Some(start) = out.find("!![") {
        if let Some(end_rel) = out[start + 3..].find(']') {
            let end = start + 3 + end_rel;
            let inner = &out[start + 3..end];
            let rows: Vec<String> = inner
                .split(';')
                .map(|r| {
                    r.split(',')
                        .map(|c| c.trim())
                        .collect::<Vec<_>>()
                        .join(" & ")
                })
                .collect();
            let latex_mat = format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "));
            out.replace_range(start..=end, &latex_mat);
        } else {
            break;
        }
    }
    out
}

fn convert_lean_bigops(s: &str, lean_sym: &str, latex_cmd: &str) -> String {
    let mut out = s.to_string();
    while let Some(pos) = out.find(lean_sym) {
        let after = &out[pos + lean_sym.len()..];
        if let Some(comma) = after.find(',') {
            let header = after[..comma].trim();
            if let Some(icc) = header.find("Finset.Icc") {
                let var = header[..icc]
                    .replace('∈', "")
                    .trim()
                    .to_string();
                let bounds: Vec<&str> = header[icc + "Finset.Icc".len()..]
                    .split_whitespace()
                    .collect();
                if bounds.len() >= 2 {
                    let lo = bounds[0].trim_matches(|c| c == '(' || c == ')');
                    let hi = bounds[1].trim_matches(|c| c == '(' || c == ')');
                    let repl = format!("{}_{{{}={}}}^{{{}}} ", latex_cmd, var, lo, hi);
                    out.replace_range(pos..pos + lean_sym.len() + comma + 1, &repl);
                    continue;
                }
            }
        }
        break;
    }
    out
}

fn convert_lean_integrals(s: &str) -> String {
    let mut out = s.to_string();
    let mut search_from = 0usize;
    while let Some(rel_pos) = out[search_from..].find('∫') {
        let pos = search_from + rel_pos;
        let after_start = pos + '∫'.len_utf8();
        let after = &out[after_start..];
        if let Some(comma) = after.find(',') {
            let header = after[..comma].trim();
            if let Some(in_idx) = header.find(" in ") {
                let var = header[..in_idx].trim();
                let range = header[in_idx + 4..].trim();
                if let Some((a, b)) = range.split_once("..") {
                    let a_clean = a.trim().trim_matches(|c| c == '(' || c == ')');
                    let b_clean = b.trim().trim_matches(|c| c == '(' || c == ')');
                    let body_start = after_start + comma + 1;
                    let mut depth = 0i32;
                    let mut end_rel = out[body_start..].len();
                    for (idx, ch) in out[body_start..].char_indices() {
                        match ch {
                            '(' | '[' | '{' => depth += 1,
                            ')' | ']' | '}' => {
                                if depth == 0 {
                                    end_rel = idx;
                                    break;
                                }
                                depth -= 1;
                            }
                            _ => {}
                        }
                    }
                    let body_end = body_start + end_rel;
                    let body = out[body_start..body_end].trim();
                    let repl = format!("\\int_{{{}}}^{{{}}} {} \\, d{}", a_clean, b_clean, body, var);
                    let repl_len = repl.len();
                    out.replace_range(pos..body_end, &repl);
                    search_from = pos + repl_len;
                    continue;
                }
            }
        }
        search_from = after_start;
    }
    out
}

fn convert_sqrt_parens(s: &str) -> String {
    let mut out = s.to_string();
    while let Some(pos) = out.find("\\sqrt (") {
        let start_paren = pos + "\\sqrt ".len();
        let bytes = out.as_bytes();
        let mut depth = 0usize;
        let mut end = None;
        for (idx, &b) in bytes[start_paren..].iter().enumerate() {
            if b == b'(' {
                depth += 1;
            } else if b == b')' {
                depth -= 1;
                if depth == 0 {
                    end = Some(start_paren + idx);
                    break;
                }
            }
        }
        if let Some(e) = end {
            let inner = out[start_paren + 1..e].to_string();
            out.replace_range(pos..=e, &format!("\\sqrt{{{}}}", inner));
        } else {
            break;
        }
    }
    out
}

/// Convert a RustMath step-by-step CAS solution trace (`&[SolutionStep]`) into a
/// **Lean 4 / Mathlib `calc` proof chain** connecting the initial expression to the final result.
pub fn steps_to_lean4_calc(steps: &[SolutionStep], theorem_name: &str) -> String {
    let nodes: Vec<_> = steps.iter().map(|s| parse_latex(&s.latex)).collect();
    mathlists_to_lean4_calc(&nodes, theorem_name)
}

pub fn mathlists_to_lean4_calc(steps: &[MathList], theorem_name: &str) -> String {
    let exprs: Vec<String> = steps
        .iter()
        .map(to_lean4)
        .filter(|e| !e.is_empty())
        .collect();

    if exprs.is_empty() {
        return String::new();
    }

    let mut vars = BTreeSet::new();
    for s in steps {
        collect_free_vars(s, &mut vars);
    }

    let safe_name: String = theorem_name
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
        .collect();
    let thm_name = if safe_name.is_empty() {
        "rustmath_calc".to_string()
    } else {
        safe_name
    };
    let binders = if vars.is_empty() {
        String::new()
    } else {
        let v: Vec<String> = vars.into_iter().collect();
        format!(" ({} : ℝ)", v.join(" "))
    };

    let first = &exprs[0];
    let last = exprs.last().unwrap();
    let mut out = format!(
        "import Mathlib\n\nopen Real\n\ntheorem {}{} :\n    {} = {} := by\n  calc\n    {}",
        thm_name, binders, first, last, first
    );

    if exprs.len() == 1 {
        out.push_str("\n      = ");
        out.push_str(last);
        out.push_str(" := rfl\n");
    } else {
        for next in &exprs[1..] {
            let tactic = if next.contains('/') || first.contains('/') {
                "field_simp; ring"
            } else {
                "ring"
            };
            out.push_str(&format!("\n    _ = {} := by {}", next, tactic));
        }
        out.push('\n');
    }
    out
}

/// Why a value theorem could not be written for Lean.
#[derive(Debug, Clone, PartialEq)]
pub enum LeanExportError {
    /// The value is a floating-point approximation; Lean can only prove exact claims.
    Approximate {
        /// The approximate value that was refused.
        value: f64,
    },
    /// The formula still has free variables, so it has no single value.
    FreeVariables(Vec<String>),
    /// The formula translated to an empty Lean expression.
    Empty,
}

impl std::fmt::Display for LeanExportError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            LeanExportError::Approximate { value } => write!(
                f,
                "≈ {value} is an approximate result; Lean can only prove exact values"
            ),
            LeanExportError::FreeVariables(vars) => {
                write!(f, "formula has free variables: {}", vars.join(", "))
            }
            LeanExportError::Empty => write!(f, "formula is empty"),
        }
    }
}

impl std::error::Error for LeanExportError {}

/// Write a Lean 4 / Mathlib theorem stating that a formula equals a computed value.
///
/// Only exact values are accepted. An approximate value returns
/// [`LeanExportError::Approximate`] instead of a theorem Lean would reject or,
/// worse, a claim about a rounded number.
///
/// ```
/// use std::collections::HashMap;
/// use rustmath_core::{evaluate_latex, lean4_value_theorem};
///
/// let src = r"\frac{1}{3}+\frac{1}{6}";
/// let value = evaluate_latex(src, &HashMap::new()).unwrap();
/// let lean = lean4_value_theorem(src, &value, "sum_halves").unwrap();
/// assert!(lean.contains("theorem sum_halves"));
/// assert!(lean.contains("(1 / 2 : ℝ)"));
///
/// let root = evaluate_latex(r"\sqrt{2}", &HashMap::new()).unwrap();
/// assert!(lean4_value_theorem(r"\sqrt{2}", &root, "root").is_err());
/// ```
pub fn lean4_value_theorem(
    source: &str,
    value: &crate::value::Number,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    let Some(lean_value) = value.to_lean4() else {
        return Err(LeanExportError::Approximate {
            value: value.to_f64(),
        });
    };
    format_value_theorem(source, &lean_value, theorem_name)
}

/// Write a Lean 4 / Mathlib theorem for an arbitrary-precision [`BigNumber`](crate::value::BigNumber) result.
pub fn lean4_big_value_theorem(
    source: &str,
    value: &crate::value::BigNumber,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    let Some(lean_value) = value.to_lean4() else {
        return Err(LeanExportError::Approximate {
            value: value.to_f64(),
        });
    };
    format_value_theorem(source, &lean_value, theorem_name)
}

/// Write a Lean 4 / Mathlib theorem for a [`SymbolicValue`](crate::value::SymbolicValue)
/// (supporting exact rationals as well as simplified radicals / exact trig constants).
pub fn lean4_symbolic_value_theorem(
    source: &str,
    value: &crate::value::SymbolicValue,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    match value {
        crate::value::SymbolicValue::Rational(r) => {
            let lean_val = if r.is_integer() {
                format!("({} : ℝ)", r.num)
            } else {
                format!("({} / {} : ℝ)", r.num, r.den)
            };
            format_value_theorem(source, &lean_val, theorem_name)
        }
        crate::value::SymbolicValue::Symbolic { latex, .. } => {
            lean4_identity_theorem(source, latex, theorem_name)
        }
        crate::value::SymbolicValue::Approx(v) => Err(LeanExportError::Approximate { value: *v }),
    }
}

const RING_IMPORTS:&str="import Mathlib.Basic.Real.Basic\nimport Mathlib.Tactic.Ring";
fn elementary(term:&str)->bool{
    term.chars().all(|c|c.is_alphanumeric() || "+-*/^= ():ℝ".contains(c))
}

fn format_value_theorem(
    source: &str,
    lean_value: &str,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    let list = crate::parser::parse_auto(source);
    let mut vars = BTreeSet::new();
    collect_free_vars(&list, &mut vars);
    if !vars.is_empty() {
        return Err(LeanExportError::FreeVariables(vars.into_iter().collect()));
    }
    let lean_expr = to_lean4(&list);
    if lean_expr.trim().is_empty() {
        return Err(LeanExportError::Empty);
    }
    let safe_name: String = theorem_name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let thm_name = if safe_name.is_empty() {
        "rustmath_value".to_string()
    } else {
        safe_name
    };
    let imports=if elementary(&lean_expr) && elementary(lean_value) {
        "import Mathlib.Basic.Real.Basic\nimport Mathlib.Tactic.NormNum"
    }else{"import Mathlib"};
    Ok(format!(
        "{imports}\n\nopen Real\n\ntheorem {} :\n    ({} : ℝ) = {} := by\n  norm_num\n",
        thm_name, lean_expr, lean_value
    ))
}

/// Generate a Lean 4 / Mathlib theorem proving a symbolic algebraic identity `lhs = rhs`
/// with universally quantified real variables using `ring` (or `field_simp; ring` when divisions appear).
pub fn lean4_identity_theorem(
    lhs_source: &str,
    rhs_source: &str,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    let lhs_list = crate::parser::parse_auto(lhs_source);
    let rhs_list = crate::parser::parse_auto(rhs_source);
    let lhs_lean = to_lean4(&lhs_list);
    let rhs_lean = to_lean4(&rhs_list);
    if lhs_lean.trim().is_empty() || rhs_lean.trim().is_empty() {
        return Err(LeanExportError::Empty);
    }
    let mut vars = BTreeSet::new();
    collect_free_vars(&lhs_list, &mut vars);
    collect_free_vars(&rhs_list, &mut vars);

    let binders = if vars.is_empty() {
        String::new()
    } else {
        let bs: Vec<String> = vars.iter().map(|v| format!("({v} : ℝ)")).collect();
        format!(" {}", bs.join(" "))
    };
    let tactic = if lhs_lean.contains('/') || rhs_lean.contains('/') {
        "field_simp; ring"
    } else {
        "ring"
    };
    let safe_name = sanitize_theorem_name(theorem_name, "rustmath_identity");
    let imports=if tactic=="ring" && elementary(&lhs_lean) && elementary(&rhs_lean) {RING_IMPORTS}else{"import Mathlib"};
    Ok(format!(
        "{imports}\n\nopen Real\n\ntheorem {safe_name}{binders} :\n    ({lhs_lean} : ℝ) = ({rhs_lean} : ℝ) := by\n  {tactic}\n"
    ))
}

/// Generate a Lean 4 / Mathlib `HasDerivAt` theorem stating `d/d(var) [source] = deriv_source`
/// using constructive `HasDerivAt` combinators (`hasDerivAt_id'`, `.pow`, `.sin`, `.cos`, `.exp`, etc.).
pub fn lean4_derivative_theorem(
    source: &str,
    var: &str,
    deriv_source: &str,
    theorem_name: &str,
) -> Result<String, LeanExportError> {
    let f_list = crate::parser::parse_auto(source);
    let df_list = crate::parser::parse_auto(deriv_source);
    let f_lean = to_lean4(&f_list);
    let df_lean = to_lean4(&df_list);
    if f_lean.trim().is_empty() || df_lean.trim().is_empty() {
        return Err(LeanExportError::Empty);
    }
    let mut vars = BTreeSet::new();
    collect_free_vars(&f_list, &mut vars);
    collect_free_vars(&df_list, &mut vars);
    vars.insert(var.to_string());
    let binders: Vec<String> = vars.iter().map(|v| format!("({v} : ℝ)")).collect();
    let safe_name = sanitize_theorem_name(theorem_name, "rustmath_deriv");

    let proof_body = if let Ok(expr) = crate::cas::mathlist_to_expr(&f_list) {
        if let Some(term) = build_has_deriv_at_proof(&expr, var) {
            format!("  convert {term} using 1\n  ring")
        } else {
            "  fun_prop".to_string()
        }
    } else {
        "  fun_prop".to_string()
    };

    let imports=if [&f_lean,&df_lean].iter().all(|term| elementary(&term.replace("Real.sin","sin").replace("Real.cos","cos"))) {
        "import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv\nimport Mathlib.Tactic.Convert\nimport Mathlib.Tactic.Ring"
    } else {"import Mathlib"};
    Ok(format!(
        "{imports}\n\nopen Real\n\ntheorem {safe_name} {} :\n    HasDerivAt (fun {var} : ℝ => {f_lean}) ({df_lean}) {var} := by\n{proof_body}\n",
        binders.join(" ")
    ))
}

fn expr_contains_var(expr: &crate::cas::Expr, var: &str) -> bool {
    use crate::cas::Expr;
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => false,
        Expr::Var(v) => v == var,
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            expr_contains_var(a, var)
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => expr_contains_var(a, var) || expr_contains_var(b, var),
        Expr::CallMulti(_, args) => args.iter().any(|a| expr_contains_var(a, var)),
        _ => true,
    }
}

fn expr_to_lean_inline(expr: &crate::cas::Expr) -> String {
    to_lean4(&crate::cas::expr_to_mathlist(expr))
}

/// A side condition, spelled out so that Lean does not see an unreduced function application.
fn side_goal(term: &Option<String>, relation: &str) -> String {
    let tactic = "first | assumption | positivity";
    match term {
        Some(term) => format!("(show {term} {relation} by {tactic})"),
        None => format!("(by {tactic})"),
    }
}

pub(crate) fn build_has_deriv_at_proof(expr: &crate::cas::Expr, var: &str) -> Option<String> {
    use crate::cas::Expr;
    if !expr_contains_var(expr, var) {
        let c = crate::symbolic_proof::constant_term(expr).unwrap_or_else(||expr_to_lean_inline(expr));
        return Some(format!("(hasDerivAt_const {var} ({c} : ℝ))"));
    }
    match expr {
        Expr::Var(v) if v == var => Some(format!("(hasDerivAt_id' {var})")),
        Expr::Neg(a) => Some(format!("({}).neg", build_has_deriv_at_proof(a, var)?)),
        Expr::Add(a, b) => Some(format!(
            "({}).add ({})",
            build_has_deriv_at_proof(a, var)?,
            build_has_deriv_at_proof(b, var)?
        )),
        Expr::Sub(a, b) => Some(format!(
            "({}).sub ({})",
            build_has_deriv_at_proof(a, var)?,
            build_has_deriv_at_proof(b, var)?
        )),
        Expr::Mul(a, b) => Some(format!(
            "({}).mul ({})",
            build_has_deriv_at_proof(a, var)?,
            build_has_deriv_at_proof(b, var)?
        )),
        Expr::Div(a, b) if !expr_contains_var(b, var) => {
            let c = crate::symbolic_proof::constant_term(b).unwrap_or_else(|| expr_to_lean_inline(b));
            Some(format!(
                "({}).div_const ({c} : ℝ)",
                build_has_deriv_at_proof(a, var)?
            ))
        }
        Expr::Div(a, b) => {
            let side = side_goal(&crate::symbolic_proof::constant_term(b), "≠ 0");
            Some(format!("({}).div ({}) {side}", build_has_deriv_at_proof(a, var)?, build_has_deriv_at_proof(b, var)?))
        }
        Expr::Pow(base, exp) => {
            if let Expr::Num(n) = exp.as_ref()
                && *n >= 1.0 && (n - n.round()).abs() < 1e-12 && *n <= 32.0 {
                    let k = n.round() as u32;
                    return Some(format!("({}).pow {k}", build_has_deriv_at_proof(base, var)?));
                }
            None
        }
        Expr::Call(name, u) => {
            let pu = build_has_deriv_at_proof(u, var)?;
            match name.as_str() {
                "sin" => Some(format!("({pu}).sin")),
                "cos" => Some(format!("({pu}).cos")),
                "exp" => Some(format!("({pu}).exp")),
                "sinh" | "cosh" => Some(format!("({pu}).{name}")),
                "arctan" => Some(format!("({pu}).arctan")),
                "sqrt" | "ln" => {
                    let rule = if name == "ln" { "log" } else { "sqrt" };
                    let side = side_goal(&crate::symbolic_proof::constant_term(u), "≠ 0");
                    Some(format!("({pu}).{rule} {side}"))
                }
                "tan" => {
                    let cos = Expr::Call("cos".into(), u.clone());
                    let side = side_goal(&crate::symbolic_proof::constant_term(&cos), "≠ 0");
                    let inner = crate::symbolic_proof::constant_term(u)?;
                    Some(format!("(HasDerivAt.comp (h₂ := Real.tan) (h := fun {var} : ℝ => {inner}) {var} (Real.hasDerivAt_tan {side}) ({pu}))"))
                }
                _ => None,
            }
        }
        _ => None,
    }
}

/// Generate a Lean 4 theorem for an exact number-theory statement (e.g. `Nat.gcd 48 18 = 6`)
/// verified by `decide` / `norm_num`.
pub fn lean4_number_theory_theorem(statement: &str, theorem_name: &str) -> String {
    let safe_name = sanitize_theorem_name(theorem_name, "rustmath_nt");
    format!(
        "import Mathlib\n\ntheorem {safe_name} :\n    {statement} := by\n  norm_num\n"
    )
}

fn sanitize_theorem_name(name: &str, fallback: &str) -> String {
    let safe: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if safe.is_empty() {
        fallback.to_string()
    } else {
        safe
    }
}
