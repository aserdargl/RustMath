use std::collections::BTreeSet;
use std::io::Write;
use std::process::{Command, Stdio};

use serde::{Deserialize, Serialize};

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
    let nodes = &list.nodes;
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

        // Named function applied to next delimiter/atom: `\sin(x)` -> `Real.sin (x)`
        if let Node::Function { name } = &nodes[i] {
            let lean_fn = map_lean_function(name);
            if i + 1 < nodes.len() {
                let arg = node_to_lean4(&nodes[i + 1]);
                let wrapped = if arg.starts_with('(') && arg.ends_with(')') {
                    arg
                } else {
                    format!("({})", arg)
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

    let binders = if vars.is_empty() {
        String::new()
    } else {
        let var_list: Vec<String> = vars.into_iter().collect();
        format!(" ({} : ℝ)", var_list.join(" "))
    };

    let tactic = suggest_lean4_tactic(&lean_expr);

    format!(
        "import Mathlib\n\nopen Real BigOperators\n\ntheorem {}{} :\n    {} := by\n  {}\n",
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
    if s.starts_with("theorem ") || s.starts_with("lemma ") || s.starts_with("example ") {
        if let Some(colon) = s.rfind(':') {
            s = s[colon + 1..].trim().to_string();
        }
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
                let base_wrapped = if b.contains(' ') && !(b.starts_with('(') && b.ends_with(')')) {
                    format!("({})", b)
                } else {
                    b
                };
                let exp_wrapped = if e.contains(' ') && !(e.starts_with('(') && e.ends_with(')')) {
                    format!("({})", e)
                } else {
                    e
                };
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
    if let Node::Symbol { display, .. } = prev {
        if matches!(display.as_str(), "∀" | "∃" | "¬") {
            return false;
        }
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
        {
            if d == "d" && var.len() == 1 {
                trimmed.truncate(trimmed.len() - 2);
                return (trimmed, var);
            }
        }
    }
    (trimmed, "x".to_string())
}

fn collect_free_vars(list: &MathList, vars: &mut BTreeSet<String>) {
    for node in &list.nodes {
        match node {
            Node::Symbol { display, class: SymbolClass::Ordinary, .. } => {
                if display.len() == 1
                    && display.chars().all(|c| c.is_ascii_alphabetic())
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
                    .trim()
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
    while let Some(pos) = out.find('∫') {
        let after = &out[pos + '∫'.len_utf8()..];
        if let Some(comma) = after.find(',') {
            let header = after[..comma].trim();
            if let Some(in_idx) = header.find(" in ") {
                let var = header[..in_idx].trim();
                let range = header[in_idx + 4..].trim();
                if let Some((a, b)) = range.split_once("..") {
                    let a_clean = a.trim().trim_matches(|c| c == '(' || c == ')');
                    let b_clean = b.trim().trim_matches(|c| c == '(' || c == ')');
                    let body = after[comma + 1..].trim();
                    let repl = format!("\\int_{{{}}}^{{{}}} {} \\, d{}", a_clean, b_clean, body, var);
                    out.replace_range(pos.., &repl);
                    break;
                }
            }
        }
        break;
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

/// Result of running a live Lean 4 compiler check (`lean --stdin`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Lean4VerifyResult {
    /// Whether a `lean` binary was found on `PATH`.
    pub available: bool,
    /// `true` if Lean 4 exited with status 0 and zero errors (and no `sorry` warnings).
    pub verified: bool,
    /// Parsed compiler messages / goal states / errors.
    pub messages: Vec<String>,
    /// Combined raw stdout + stderr from Lean 4.
    pub raw_output: String,
}

/// Verify a Lean 4 snippet by piping it into `lean --stdin` if Lean 4 is installed on the system.
/// Never panics if Lean 4 is missing — returns `available: false` with a clear hint.
pub fn verify_lean4_code(lean_code: &str) -> Lean4VerifyResult {
    let child_res = Command::new("lean")
        .arg("--stdin")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn();

    let mut child = match child_res {
        Ok(c) => c,
        Err(_) => {
            return Lean4VerifyResult {
                available: false,
                verified: false,
                messages: vec![
                    "Sistemde `lean` derleyicisi bulunamadı. Lean 4 kurmak için: https://lean-lang.org/lean4/doc/setup.html (elan)".into(),
                ],
                raw_output: String::new(),
            };
        }
    };

    if let Some(mut stdin) = child.stdin.take() {
        let _ = stdin.write_all(lean_code.as_bytes());
    }

    match child.wait_with_output() {
        Ok(output) => {
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            let raw = format!("{}{}", stdout, stderr).trim().to_string();
            let messages: Vec<String> = raw
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .map(str::to_string)
                .collect();
            let has_sorry_warn = raw.contains("declaration uses 'sorry'");
            Lean4VerifyResult {
                available: true,
                verified: output.status.success() && !has_sorry_warn,
                messages,
                raw_output: raw,
            }
        }
        Err(e) => Lean4VerifyResult {
            available: true,
            verified: false,
            messages: vec![format!("Lean 4 çalıştırma hatası: {}", e)],
            raw_output: String::new(),
        },
    }
}

/// Convert a RustMath step-by-step CAS solution trace (`&[SolutionStep]`) into a
/// **Lean 4 / Mathlib `calc` proof chain** connecting the initial expression to the final result.
pub fn steps_to_lean4_calc(steps: &[SolutionStep], theorem_name: &str) -> String {
    let exprs: Vec<String> = steps
        .iter()
        .map(|s| to_lean4(&parse_latex(&s.latex)))
        .filter(|e| !e.is_empty())
        .collect();

    if exprs.is_empty() {
        return String::new();
    }

    let mut vars = BTreeSet::new();
    for s in steps {
        collect_free_vars(&parse_latex(&s.latex), &mut vars);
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
