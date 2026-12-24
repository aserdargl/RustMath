use crate::ast::{MathList, MatrixKind, Node};
use crate::cas::{mathlist_to_expr, Expr};
use crate::export::{to_asciimath, to_latex, to_mathml, to_omml, to_typst, to_unicode_plain};
use crate::lean4::to_lean4;

/// Supported target languages / interchange formats for translating mathematical expressions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TargetLang {
    Datenburg,
    Rust,
    PythonNumpy,
    PythonSympy,
    Cpp,
    Matlab,
    JavaScript,
    Excel,
    Wolfram,
    Lean4,
    Latex,
    WordMathMl,
    WordOmml,
    Typst,
    AsciiMath,
}

impl TargetLang {
    pub fn all_code_langs() -> &'static [TargetLang] {
        &[
            TargetLang::Datenburg,
            TargetLang::Rust,
            TargetLang::PythonNumpy,
            TargetLang::PythonSympy,
            TargetLang::Cpp,
            TargetLang::Matlab,
            TargetLang::JavaScript,
            TargetLang::Excel,
            TargetLang::Wolfram,
            TargetLang::Lean4,
        ]
    }

    pub fn all_export_targets() -> &'static [TargetLang] {
        &[
            TargetLang::Datenburg,
            TargetLang::WordMathMl,
            TargetLang::WordOmml,
            TargetLang::Latex,
            TargetLang::Lean4,
            TargetLang::Rust,
            TargetLang::PythonNumpy,
            TargetLang::PythonSympy,
            TargetLang::Cpp,
            TargetLang::Matlab,
            TargetLang::JavaScript,
            TargetLang::Excel,
            TargetLang::Wolfram,
            TargetLang::Typst,
            TargetLang::AsciiMath,
        ]
    }

    pub fn display_name(&self) -> &'static str {
        match self {
            TargetLang::Datenburg => "Datenburg (FormulaEngine)",
            TargetLang::Rust => "Rust (f64)",
            TargetLang::PythonNumpy => "Python (NumPy / SciPy)",
            TargetLang::PythonSympy => "Python (SymPy)",
            TargetLang::Cpp => "C / C++ (<cmath>)",
            TargetLang::Matlab => "MATLAB / Octave",
            TargetLang::JavaScript => "JavaScript / TypeScript",
            TargetLang::Excel => "Excel Formülü",
            TargetLang::Wolfram => "Wolfram / Mathematica",
            TargetLang::Lean4 => "Lean 4 (Mathlib)",
            TargetLang::Latex => "LaTeX",
            TargetLang::WordMathMl => "Word (MathML)",
            TargetLang::WordOmml => "Word (Native OMML)",
            TargetLang::Typst => "Typst",
            TargetLang::AsciiMath => "AsciiMath",
        }
    }

    pub fn cli_name(&self) -> &'static str {
        match self {
            TargetLang::Datenburg => "datenburg",
            TargetLang::Rust => "rust",
            TargetLang::PythonNumpy => "python",
            TargetLang::PythonSympy => "sympy",
            TargetLang::Cpp => "cpp",
            TargetLang::Matlab => "matlab",
            TargetLang::JavaScript => "js",
            TargetLang::Excel => "excel",
            TargetLang::Wolfram => "wolfram",
            TargetLang::Lean4 => "lean4",
            TargetLang::Latex => "latex",
            TargetLang::WordMathMl => "mathml",
            TargetLang::WordOmml => "omml",
            TargetLang::Typst => "typst",
            TargetLang::AsciiMath => "asciimath",
        }
    }

    pub fn from_cli_name(s: &str) -> Option<Self> {
        match s.trim().to_lowercase().as_str() {
            "datenburg" | "db" | "formula" => Some(TargetLang::Datenburg),
            "rust" | "rs" => Some(TargetLang::Rust),
            "python" | "py" | "numpy" => Some(TargetLang::PythonNumpy),
            "sympy" => Some(TargetLang::PythonSympy),
            "cpp" | "c++" | "c" => Some(TargetLang::Cpp),
            "matlab" | "octave" => Some(TargetLang::Matlab),
            "js" | "javascript" | "ts" | "typescript" => Some(TargetLang::JavaScript),
            "excel" | "xlsx" => Some(TargetLang::Excel),
            "wolfram" | "mathematica" | "mma" => Some(TargetLang::Wolfram),
            "lean" | "lean4" | "mathlib" => Some(TargetLang::Lean4),
            "latex" | "tex" => Some(TargetLang::Latex),
            "mathml" | "word" => Some(TargetLang::WordMathMl),
            "omml" | "word-omml" => Some(TargetLang::WordOmml),
            "typst" => Some(TargetLang::Typst),
            "ascii" | "asciimath" => Some(TargetLang::AsciiMath),
            _ => None,
        }
    }
}

/// Translate any editable `MathList` (expressions, equations, integrals, sums, matrices, cases)
/// into clean, runnable code in `lang`.
pub fn generate_code(list: &MathList, lang: TargetLang) -> String {
    match lang {
        TargetLang::Latex => return to_latex(list),
        TargetLang::WordMathMl => return to_mathml(list),
        TargetLang::WordOmml => return to_omml(list),
        TargetLang::Typst => return to_typst(list),
        TargetLang::AsciiMath => return to_asciimath(list),
        TargetLang::Lean4 => return to_lean4(list),
        _ => {}
    }

    if list.is_empty() {
        return String::new();
    }

    // 1. Direct matrix / piecewise cases translation
    if list.nodes.len() == 1
        && let Node::Matrix { kind, rows } = &list.nodes[0] {
            return matrix_to_code(*kind, rows, lang);
        }

    // 2. Check for `LHS = Matrix / Cases` (e.g. `f(x) = \begin{cases} ... \end{cases}` or `A = \begin{pmatrix} ...`)
    if let Some(eq_pos) = list
        .nodes
        .iter()
        .position(|n| matches!(n, Node::Symbol { display, .. } if display == "="))
    {
        let lhs_list = MathList::from_nodes(list.nodes[..eq_pos].to_vec());
        let rhs_list = MathList::from_nodes(list.nodes[eq_pos + 1..].to_vec());
        if rhs_list.nodes.len() == 1
            && let Node::Matrix { kind, rows } = &rhs_list.nodes[0] {
                let lhs_str = sanitize_lhs(&lhs_list, lang);
                let rhs_str = matrix_to_code(*kind, rows, lang);
                return match lang {
                    TargetLang::Rust => format!("let {} = {};", lhs_str, rhs_str),
                    TargetLang::Cpp => format!("auto {} = {};", lhs_str, rhs_str),
                    TargetLang::JavaScript => format!("const {} = {};", lhs_str, rhs_str),
                    TargetLang::Excel => format!("={}", rhs_str),
                    TargetLang::Wolfram => format!("{} = {}", lhs_str, rhs_str),
                    _ => format!("{} = {}", lhs_str, rhs_str),
                };
            }
    }

    // 3. Standard algebraic / calculus expression translation
    if lang == TargetLang::Datenburg && contains_unsupported_datenburg_op(list) {
        // Datenburg host formula language has no `//` or `%` operators; preserve raw text
        // so downstream validators reject it cleanly instead of mutating its meaning.
        return to_unicode_plain(list);
    }
    match mathlist_to_expr(list).and_then(|expr| units_for_lang(expr, lang)) {
        Ok(expr) => {
            let code = expr_to_code(&expr, lang, 0);
            if lang == TargetLang::Excel && !code.starts_with('=') {
                format!("={}", code)
            } else {
                code
            }
        }
        Err(_) => {
            if lang == TargetLang::Datenburg {
                // Preserve invalid/raw text (e.g. `x // 2`) rather than mutating it into a
                // plausible-looking wrong formula so downstream validators reject it cleanly.
                to_unicode_plain(list)
            } else {
                // Graceful fallback for non-numeric symbolic relations (e.g. `∀x ∈ ℝ`)
                format!("/* {} */", to_unicode_plain(list))
            }
        }
    }
}

/// Fallible code generation that returns `Err` instead of a fallback comment/string when
/// the formula contains invalid or unsupported syntax (e.g. `x // 2`).
pub fn try_generate_code(list: &MathList, lang: TargetLang) -> Result<String, String> {
    match lang {
        TargetLang::Latex => return Ok(to_latex(list)),
        TargetLang::WordMathMl => return Ok(to_mathml(list)),
        TargetLang::WordOmml => return Ok(to_omml(list)),
        TargetLang::Typst => return Ok(to_typst(list)),
        TargetLang::AsciiMath => return Ok(to_asciimath(list)),
        TargetLang::Lean4 => return Ok(to_lean4(list)),
        _ => {}
    }
    if list.is_empty() {
        return Err("Boş formül".into());
    }
    if list.nodes.len() == 1 && matches!(list.nodes[0], Node::Matrix { .. }) {
        return Ok(generate_code(list, lang));
    }
    if lang == TargetLang::Datenburg && contains_unsupported_datenburg_op(list) {
        return Err("Datenburg formüllerinde '//' ve '%' operatörleri desteklenmiyor".into());
    }
    let expr = units_for_lang(mathlist_to_expr(list)?, lang)?;
    let code = expr_to_code(&expr, lang, 0);
    if lang == TargetLang::Excel && !code.starts_with('=') {
        Ok(format!("={}", code))
    } else {
        Ok(code)
    }
}

/// Programs compute in SI numbers. Only Datenburg text is read back by this library.
fn units_for_lang(expr: Expr, lang: TargetLang) -> Result<Expr, String> {
    if lang == TargetLang::Datenburg { Ok(expr) } else { crate::units::to_si(&expr) }
}

fn contains_unsupported_datenburg_op(list: &MathList) -> bool {
    list.nodes.iter().any(|node| match node {
        Node::Symbol { display, latex, .. } => {
            matches!(latex.as_str(), "//" | "%") || matches!(display.trim(), "//" | "%")
        }
        Node::Fraction { num, den, .. } => {
            contains_unsupported_datenburg_op(num) || contains_unsupported_datenburg_op(den)
        }
        Node::Radical { radicand, index } => {
            contains_unsupported_datenburg_op(radicand)
                || index.as_ref().is_some_and(contains_unsupported_datenburg_op)
        }
        Node::Script { base, sup, sub } => {
            contains_unsupported_datenburg_op(base)
                || sup.as_ref().is_some_and(contains_unsupported_datenburg_op)
                || sub.as_ref().is_some_and(contains_unsupported_datenburg_op)
        }
        // A percent sign in a unit box is a unit.
        Node::Styled { style: crate::ast::StyleKind::Unit, .. } => false,
        Node::Delimiter { body, .. }
        | Node::Accent { body, .. }
        | Node::Styled { body, .. } => contains_unsupported_datenburg_op(body),
        Node::BigOp { lower, upper, .. } => {
            lower.as_ref().is_some_and(contains_unsupported_datenburg_op)
                || upper.as_ref().is_some_and(contains_unsupported_datenburg_op)
        }
        Node::Matrix { rows, .. } => rows
            .iter()
            .any(|row| row.iter().any(contains_unsupported_datenburg_op)),
        Node::Function { .. } | Node::Placeholder => false,
    })
}

fn sanitize_lhs(list: &MathList, lang: TargetLang) -> String {
    let raw = to_unicode_plain(list);
    let cleaned = normalize_ident(&raw);
    if cleaned.is_empty() {
        match lang {
            TargetLang::Rust => "result".into(),
            _ => "M".into(),
        }
    } else {
        cleaned
    }
}

/// Convert Greek/Unicode variable identifiers into valid ASCII programming identifiers.
pub fn normalize_ident(name: &str) -> String {
    let mut out = String::new();
    for c in name.chars() {
        let mapped = match c {
            'α' => "alpha",
            'β' => "beta",
            'γ' => "gamma",
            'δ' => "delta",
            'ε' => "epsilon",
            'ζ' => "zeta",
            'η' => "eta",
            'θ' | 'ϑ' => "theta",
            'ι' => "iota",
            'κ' => "kappa",
            'λ' => "lambda",
            'μ' => "mu",
            'ν' => "nu",
            'ξ' => "xi",
            'π' => "pi",
            'ρ' => "rho",
            'σ' => "sigma",
            'τ' => "tau",
            'υ' => "upsilon",
            'φ' | 'ϕ' => "phi",
            'χ' => "chi",
            'ψ' => "psi",
            'ω' => "omega",
            'Γ' => "Gamma",
            'Δ' => "Delta",
            'Θ' => "Theta",
            'Λ' => "Lambda",
            'Ξ' => "Xi",
            'Π' => "Pi",
            'Σ' => "Sigma",
            'Φ' => "Phi",
            'Ψ' => "Psi",
            'Ω' => "Omega",
            'a'..='z' | 'A'..='Z' | '0'..='9' | '_' => {
                out.push(c);
                continue;
            }
            _ => continue,
        };
        if !out.is_empty() && !out.ends_with('_') {
            out.push('_');
        }
        out.push_str(mapped);
    }
    if out.is_empty() {
        "x".into()
    } else {
        out
    }
}

fn matrix_to_code(kind: MatrixKind, rows: &[Vec<MathList>], lang: TargetLang) -> String {
    if kind == MatrixKind::Cases {
        return cases_to_code(rows, lang);
    }

    let rendered_rows: Vec<Vec<String>> = rows
        .iter()
        .map(|row| {
            row.iter()
                .map(|cell| {
                    if cell.is_empty() {
                        format_num_for_lang(0.0, lang)
                    } else {
                        let s = generate_code(cell, lang);
                        s.strip_prefix('=').unwrap_or(&s).to_string()
                    }
                })
                .collect()
        })
        .collect();

    match lang {
        TargetLang::Datenburg => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("[{}]", r.join(", ")))
                .collect();
            let arr = format!("array([{}])", body.join(", "));
            match kind {
                MatrixKind::Pipe => format!("det({})", arr),
                MatrixKind::DoublePipe => format!("norm({})", arr),
                _ => arr,
            }
        }
        TargetLang::Rust => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("[{}]", r.join(", ")))
                .collect();
            format!("[{}]", body.join(", "))
        }
        TargetLang::PythonNumpy => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("[{}]", r.join(", ")))
                .collect();
            format!("np.array([{}])", body.join(", "))
        }
        TargetLang::PythonSympy => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("[{}]", r.join(", ")))
                .collect();
            format!("sp.Matrix([{}])", body.join(", "))
        }
        TargetLang::Cpp => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("{{{}}}", r.join(", ")))
                .collect();
            format!("{{{}}}", body.join(", "))
        }
        TargetLang::Matlab => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| r.join(", "))
                .collect();
            format!("[{}]", body.join("; "))
        }
        TargetLang::JavaScript => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("[{}]", r.join(", ")))
                .collect();
            format!("[{}]", body.join(", "))
        }
        TargetLang::Wolfram => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| format!("{{{}}}", r.join(", ")))
                .collect();
            format!("{{{}}}", body.join(", "))
        }
        TargetLang::Excel => {
            let body: Vec<String> = rendered_rows
                .iter()
                .map(|r| r.join(","))
                .collect();
            format!("={{{}}}", body.join(";"))
        }
        _ => String::new(),
    }
}

fn cases_to_code(rows: &[Vec<MathList>], lang: TargetLang) -> String {
    // Parsed conditions get real operators and literals; the text fallback below would
    // hand `x^2 < 4` to JavaScript, where `^` is XOR.
    if lang != TargetLang::Datenburg {
        let list = MathList::from_nodes(vec![Node::Matrix { kind: MatrixKind::Cases, rows: rows.to_vec() }]);
        if let Ok(Expr::Piecewise(branches)) = mathlist_to_expr(&list) {
            let code = piecewise_expr_to_code(&branches, lang);
            return if lang == TargetLang::Excel { format!("={code}") } else { code };
        }
    }
    let branches: Vec<(String, String)> = rows
        .iter()
        .map(|row| {
            let val = row
                .first()
                .map(|c| {
                    let s = generate_code(c, lang);
                    s.strip_prefix('=').unwrap_or(&s).to_string()
                })
                .unwrap_or_else(|| "0".into());
            let cond = row
                .get(1)
                .map(|c| translate_condition(c, lang))
                .unwrap_or_else(|| "true".into());
            (val, cond)
        })
        .collect();

    match lang {
        TargetLang::Datenburg => {
            let mut args = Vec::new();
            for (i, (val, cond)) in branches.iter().enumerate() {
                let c_trim = cond.trim().to_lowercase();
                if i + 1 == branches.len()
                    && (c_trim == "otherwise" || c_trim == "else" || c_trim == "true")
                {
                    args.push(val.clone());
                } else {
                    args.push(cond.clone());
                    args.push(val.clone());
                }
            }
            format!("piecewise({})", args.join(", "))
        }
        TargetLang::Rust => {
            let mut out = String::new();
            for (i, (val, cond)) in branches.iter().enumerate() {
                if i == 0 {
                    out.push_str(&format!("if {} {{ {} }}", cond, val));
                } else if i + 1 == branches.len() {
                    out.push_str(&format!(" else {{ {} }}", val));
                } else {
                    out.push_str(&format!(" else if {} {{ {} }}", cond, val));
                }
            }
            out
        }
        TargetLang::PythonNumpy => {
            let mut cur = branches
                .last()
                .map(|(v, _)| v.clone())
                .unwrap_or_else(|| "0.0".into());
            for (val, cond) in branches.iter().rev().skip(1) {
                cur = format!("np.where({}, {}, {})", cond, val, cur);
            }
            cur
        }
        TargetLang::PythonSympy => {
            let items: Vec<String> = branches
                .iter()
                .map(|(v, c)| format!("({}, {})", v, c))
                .collect();
            format!("sp.Piecewise({})", items.join(", "))
        }
        TargetLang::Cpp | TargetLang::JavaScript => {
            let mut cur = branches
                .last()
                .map(|(v, _)| v.clone())
                .unwrap_or_else(|| "0.0".into());
            for (val, cond) in branches.iter().rev().skip(1) {
                cur = format!("(({}) ? ({}) : ({}))", cond, val, cur);
            }
            cur
        }
        TargetLang::Matlab => {
            matlab_piecewise(&branches)
        }
        TargetLang::Wolfram => {
            let items: Vec<String> = branches
                .iter()
                .map(|(v, c)| format!("{{{}, {}}}", v, c))
                .collect();
            format!("Piecewise[{{{}}}]", items.join(", "))
        }
        TargetLang::Excel => {
            let mut cur = branches
                .last()
                .map(|(v, _)| v.clone())
                .unwrap_or_else(|| "0".into());
            for (val, cond) in branches.iter().rev().skip(1) {
                cur = format!("IF({}, {}, {})", cond, val, cur);
            }
            format!("={}", cur)
        }
        _ => String::new(),
    }
}

fn translate_condition(list: &MathList, _lang: TargetLang) -> String {
    let raw = to_asciimath(list);
    let normalized = raw
        .replace('≤', "<=")
        .replace('≥', ">=")
        .replace('≠', "!=")
        .replace('−', "-");
    normalized.trim().to_string()
}

fn format_num_for_lang(v: f64, lang: TargetLang) -> String {
    if v == f64::NEG_INFINITY && !matches!(lang, TargetLang::Datenburg | TargetLang::Rust) {
        return format!("-{}", format_num_for_lang(f64::INFINITY, lang));
    }
    if v.is_infinite() {
        return match lang {
            TargetLang::Datenburg => {
                if v.is_sign_positive() {
                    "inf".into()
                } else {
                    "-inf".into()
                }
            }
            TargetLang::Rust => {
                if v.is_sign_positive() {
                    "f64::INFINITY".into()
                } else {
                    "f64::NEG_INFINITY".into()
                }
            }
            TargetLang::PythonNumpy => "np.inf".into(),
            TargetLang::PythonSympy => "sp.oo".into(),
            TargetLang::Cpp => "std::numeric_limits<double>::infinity()".into(),
            TargetLang::Matlab => "inf".into(),
            TargetLang::JavaScript => "Infinity".into(),
            TargetLang::Wolfram => "Infinity".into(),
            TargetLang::Excel => "1E+308".into(),
            _ => "inf".into(),
        };
    }

    let is_int = v == 0.0
        || (v.abs() >= 1.0 && v.fract() == 0.0 && v.abs() < 1e12);
    let format_float = |val: f64| -> String {
        if val != 0.0 && (val.abs() < 1e-4 || val.abs() >= 1e9) {
            let text = format!("{:e}", val);
            // Wolfram reads `1e-5` as `1*e - 5`.
            if lang == TargetLang::Wolfram { text.replace('e', "*^") } else { text }
        } else {
            format!("{}", val)
        }
    };
    match lang {
        TargetLang::Rust => {
            if is_int {
                format!("{}.0_f64", v.round() as i64)
            } else {
                format!("{}_f64", format_float(v))
            }
        }
        TargetLang::Cpp => {
            if is_int {
                format!("{}.0", v.round() as i64)
            } else {
                format_float(v)
            }
        }
        _ => {
            if is_int {
                format!("{}", v.round() as i64)
            } else {
                format_float(v)
            }
        }
    }
}

fn constant_for_lang(name: &str, lang: TargetLang) -> Option<&'static str> {
    match name {
        "pi" | "π" => Some(match lang {
            TargetLang::Datenburg => "pi",
            TargetLang::Rust => "std::f64::consts::PI",
            TargetLang::PythonNumpy => "np.pi",
            TargetLang::PythonSympy => "sp.pi",
            TargetLang::Cpp => "M_PI",
            TargetLang::Matlab => "pi",
            TargetLang::JavaScript => "Math.PI",
            TargetLang::Excel => "PI()",
            TargetLang::Wolfram => "Pi",
            _ => "pi",
        }),
        "e" => Some(match lang {
            TargetLang::Datenburg => "e",
            TargetLang::Rust => "std::f64::consts::E",
            TargetLang::PythonNumpy => "np.e",
            TargetLang::PythonSympy => "sp.E",
            TargetLang::Cpp => "M_E",
            TargetLang::Matlab => "exp(1)",
            TargetLang::JavaScript => "Math.E",
            TargetLang::Excel => "EXP(1)",
            TargetLang::Wolfram => "E",
            _ => "e",
        }),
        _ => None,
    }
}

fn expr_to_code(expr: &Expr, lang: TargetLang, parent_prec: u8) -> String {
    match expr {
        Expr::Num(v) => {
            let s = format_num_for_lang(*v, lang);
            // `-2**2` and `-2.0_f64.powi(2)` negate the power, and `--2` decrements.
            if parent_prec > 2 && s.starts_with('-') { format!("({s})") } else { s }
        }
        Expr::ExactInt(raw) => match lang {
            TargetLang::Rust => format!("{}.0_f64", raw),
            TargetLang::Cpp => format!("{}.0", raw),
            _ => raw.clone(),
        },
        Expr::Mul(value, unit)
            if let (Expr::Num(v), Expr::Var(name)) = (value.as_ref(), unit.as_ref())
                && let Some(unit) = crate::units::boxed_unit(name)
                && *v >= 0.0 =>
        {
            format!("({} [{unit}])", format_num_for_lang(*v, lang))
        }
        Expr::Var(name) => {
            if let Some(unit) = crate::units::boxed_unit(name) {
                format!("(1 [{unit}])")
            } else if let Some(c) = constant_for_lang(name, lang) {
                c.to_string()
            } else {
                normalize_ident(name)
            }
        }
        Expr::Neg(a) => {
            // Excel binds a leading minus tighter than `^`: `-x^2` is `(-x)^2`.
            let tight = lang == TargetLang::Excel && matches!(a.as_ref(), Expr::Pow(..));
            let inner = expr_to_code(a, lang, if tight { 5 } else { 3 });
            let s = format!("-{}", inner);
            if parent_prec > 2 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Add(a, b) => {
            let s = format!(
                "{} + {}",
                expr_to_code(a, lang, 1),
                expr_to_code(b, lang, 1)
            );
            if parent_prec > 1 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Sub(a, b) => {
            let s = format!(
                "{} - {}",
                expr_to_code(a, lang, 1),
                expr_to_code(b, lang, 2)
            );
            if parent_prec > 1 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Mul(a, b) => {
            let s = format!(
                "{} * {}",
                expr_to_code(a, lang, 2),
                expr_to_code(b, lang, 2)
            );
            if parent_prec > 2 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Div(a, b) => {
            let s = format!(
                "{} / {}",
                expr_to_code(a, lang, 2),
                expr_to_code(b, lang, 3)
            );
            if parent_prec > 2 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Pow(base, exp) => {
            if let Some(root) = odd_root_to_code(base, exp, lang) {
                return root;
            }
            // Exponentiation is right-associative: `(a**b)**c` must parenthesize `base`,
            // while `a**b**c` means `a**(b**c)`. Passing prec=5 to base forces parens on
            // both `Neg` (`(-x)**2`) and nested left `Pow` (`(2**3)**2`).
            // Translate each side once: doing both forms doubles the work per nested power.
            let b_prec = if matches!(lang, TargetLang::Cpp | TargetLang::JavaScript) { 0 } else { 5 };
            let b = expr_to_code(base, lang, b_prec);
            // MATLAB and Excel group to the left, so a power in the exponent needs parentheses.
            let left_assoc = matches!(lang, TargetLang::Matlab | TargetLang::Excel);
            let e_prec = match lang {
                TargetLang::Rust | TargetLang::Cpp | TargetLang::JavaScript => 0,
                _ if left_assoc => 5,
                _ => 4,
            };
            let e = expr_to_code(exp, lang, e_prec);
            let s = match lang {
                TargetLang::Rust => {
                    if let Expr::Num(n) = exp.as_ref() {
                        if n.fract() == 0.0 && n.abs() < 1000.0 {
                            format!("{}.powi({})", b, n.round() as i32)
                        } else {
                            format!("{}.powf({})", b, e)
                        }
                    } else {
                        format!("{}.powf({})", b, e)
                    }
                }
                TargetLang::Datenburg | TargetLang::PythonNumpy | TargetLang::PythonSympy => {
                    format!("{}**{}", b, e)
                }
                TargetLang::Cpp => format!("std::pow({}, {})", b, e),
                TargetLang::Matlab => format!("{}.^{}", b, e),
                TargetLang::JavaScript => format!("Math.pow({}, {})", b, e),
                TargetLang::Excel | TargetLang::Wolfram => format!("{}^{}", b, e),
                _ => format!("{}^{}", b, e),
            };
            if parent_prec >= 5 {
                format!("({})", s)
            } else {
                s
            }
        }
        Expr::Abs(a) => {
            let inner = expr_to_code(a, lang, 0);
            match lang {
                TargetLang::Datenburg => format!("abs({})", inner),
                TargetLang::Rust => format!("({}).abs()", inner),
                TargetLang::PythonNumpy => format!("np.abs({})", inner),
                TargetLang::PythonSympy => format!("sp.Abs({})", inner),
                TargetLang::Cpp => format!("std::abs({})", inner),
                TargetLang::Matlab => format!("abs({})", inner),
                TargetLang::JavaScript => format!("Math.abs({})", inner),
                TargetLang::Excel => format!("ABS({})", inner),
                TargetLang::Wolfram => format!("Abs[{}]", inner),
                _ => format!("abs({})", inner),
            }
        }
        Expr::Factorial(a) => {
            let inner = expr_to_code(a, lang, 0);
            match lang {
                TargetLang::Datenburg => format!("factorial({})", inner),
                TargetLang::Rust => format!("(1..=(({}) as u64)).map(|k| k as f64).product::<f64>()", inner),
                TargetLang::PythonNumpy => format!("math.factorial(int({}))", inner),
                TargetLang::PythonSympy => format!("sp.factorial({})", inner),
                TargetLang::Cpp => format!("std::tgamma(({}) + 1.0)", inner),
                TargetLang::Matlab => format!("factorial({})", inner),
                TargetLang::JavaScript => format!(
                    "((n) => {{ let r = 1; for (let k = 2; k <= n; k++) r *= k; return r; }})({})",
                    inner
                ),
                TargetLang::Excel => format!("FACT({})", inner),
                TargetLang::Wolfram => format!("Factorial[{}]", inner),
                _ => format!("({})!", inner),
            }
        }
        Expr::Call(name, arg) => call_to_code(name, arg, lang),
        Expr::CallMulti(name, args) => match name.as_str() {
            "max" | "min" | "clamp" | "pow" | "log" | "atan2" | "hypot" => {
                multi_call_to_code(name, args, lang)
            }
            _ => call_multi_to_code(name, args, lang, parent_prec),
        },
        Expr::Index(base, indices) => {
            let b = expr_to_code(base, lang, 4);
            let idxs: Vec<String> = indices.iter().map(|e| expr_to_code(e, lang, 0)).collect();
            match lang {
                TargetLang::Cpp => {
                    let brackets: String =
                        idxs.iter().map(|i| format!("[static_cast<int>({})]", i)).collect();
                    format!("{}{}", b, brackets)
                }
                TargetLang::Rust | TargetLang::JavaScript => {
                    let brackets: String = idxs.iter().map(|i| format!("[{}]", i)).collect();
                    format!("{}{}", b, brackets)
                }
                TargetLang::Matlab => format!("{}({})", b, idxs.join(", ")),
                TargetLang::Wolfram => format!("{}[[{}]]", b, idxs.join(", ")),
                _ => format!("{}[{}]", b, idxs.join(", ")),
            }
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let v = normalize_ident(var);
            let s = expr_to_code(start, lang, 0);
            let e = expr_to_code(end, lang, 0);
            let b = expr_to_code(body, lang, 0);
            match lang {
                TargetLang::Datenburg => format!("sum({b}, {v}, {s}, {e})"),
                TargetLang::Rust => format!(
                    "(({} as i64)..=({} as i64)).map(|{v}_i| {{ let {v} = {v}_i as f64; {b} }}).sum::<f64>()",
                    s, e
                ),
                TargetLang::PythonNumpy => {
                    format!("sum(({b}) for {v} in range(int({s}), int({e}) + 1))")
                }
                TargetLang::PythonSympy => format!("sp.Sum({b}, ({v}, {s}, {e}))"),
                TargetLang::Cpp => format!(
                    "[&]() {{ double rm_acc = 0.0; for (double {v} = {s}; {v} <= {e}; ++{v}) rm_acc += {b}; return rm_acc; }}()"
                ),
                TargetLang::Matlab => format!("sum(arrayfun(@({v}) {b}, ({s}):({e})))"),
                TargetLang::JavaScript => format!(
                    "(() => {{ let rm_acc = 0; for (let {v} = {s}; {v} <= {e}; {v}++) rm_acc += {b}; return rm_acc; }})()"
                ),
                TargetLang::Wolfram => format!("Sum[{b}, {{{v}, {s}, {e}}}]"),
                TargetLang::Excel => format!("SUM(MAP(SEQUENCE(({e})-({s})+1,1,{s}), LAMBDA({v}, {b})))"),
                _ => format!("sum({v}={s}..{e}, {b})"),
            }
        }
        Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            let v = normalize_ident(var);
            let s = expr_to_code(start, lang, 0);
            let e = expr_to_code(end, lang, 0);
            let b = expr_to_code(body, lang, 0);
            match lang {
                TargetLang::Datenburg => format!("prod({b}, {v}, {s}, {e})"),
                TargetLang::Rust => format!(
                    "(({} as i64)..=({} as i64)).map(|{v}_i| {{ let {v} = {v}_i as f64; {b} }}).product::<f64>()",
                    s, e
                ),
                TargetLang::PythonNumpy => {
                    format!("math.prod(({b}) for {v} in range(int({s}), int({e}) + 1))")
                }
                TargetLang::PythonSympy => format!("sp.Product({b}, ({v}, {s}, {e}))"),
                TargetLang::Cpp => format!(
                    "[&]() {{ double rm_acc = 1.0; for (double {v} = {s}; {v} <= {e}; ++{v}) rm_acc *= {b}; return rm_acc; }}()"
                ),
                TargetLang::Matlab => format!("prod(arrayfun(@({v}) {b}, ({s}):({e})))"),
                TargetLang::JavaScript => format!(
                    "(() => {{ let rm_acc = 1; for (let {v} = {s}; {v} <= {e}; {v}++) rm_acc *= {b}; return rm_acc; }})()"
                ),
                TargetLang::Wolfram => format!("Product[{b}, {{{v}, {s}, {e}}}]"),
                TargetLang::Excel => format!("PRODUCT(MAP(SEQUENCE(({e})-({s})+1,1,{s}), LAMBDA({v}, {b})))"),
                _ => format!("prod({v}={s}..{e}, {b})"),
            }
        }
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            let v = normalize_ident(var);
            let a = expr_to_code(lower, lang, 0);
            let b_hi = expr_to_code(upper, lang, 0);
            let f = expr_to_code(body, lang, 0);
            // Helper names carry a prefix: a plain `a` or `n` would shadow the user's variable.
            match lang {
                TargetLang::Datenburg => format!("integral({f}, {v}, {a}, {b_hi})"),
                TargetLang::Rust => format!(
                    "{{ let (rm_a, rm_b, rm_n) = ({a}, {b_hi}, 400_usize); let rm_h = (rm_b - rm_a) / rm_n as f64; (0..=rm_n).map(|rm_i| {{ let {v} = rm_a + rm_i as f64 * rm_h; let rm_w = if rm_i == 0 || rm_i == rm_n {{ 1.0 }} else if rm_i % 2 == 1 {{ 4.0 }} else {{ 2.0 }}; rm_w * ({f}) }}).sum::<f64>() * rm_h / 3.0 }}"
                ),
                TargetLang::PythonNumpy => format!("scipy.integrate.quad(lambda {v}: {f}, {a}, {b_hi})[0]"),
                TargetLang::PythonSympy => format!("sp.integrate({f}, ({v}, {a}, {b_hi}))"),
                TargetLang::Cpp => format!(
                    "[&]() {{ double rm_a = {a}, rm_b = {b_hi}; int rm_n = 400; double rm_h = (rm_b - rm_a) / rm_n, rm_s = 0.0; for (int rm_i = 0; rm_i <= rm_n; ++rm_i) {{ double {v} = rm_a + rm_i * rm_h; double rm_w = (rm_i == 0 || rm_i == rm_n) ? 1.0 : (rm_i % 2 ? 4.0 : 2.0); rm_s += rm_w * ({f}); }} return rm_s * rm_h / 3.0; }}()"
                ),
                TargetLang::Matlab => format!("integral(@({v}) {f}, {a}, {b_hi})"),
                TargetLang::JavaScript => format!(
                    "(() => {{ const rm_a = {a}, rm_b = {b_hi}, rm_n = 400, rm_h = (rm_b - rm_a) / rm_n; let rm_s = 0; for (let rm_i = 0; rm_i <= rm_n; rm_i++) {{ const {v} = rm_a + rm_i * rm_h; const rm_w = (rm_i === 0 || rm_i === rm_n) ? 1 : (rm_i % 2 ? 4 : 2); rm_s += rm_w * ({f}); }} return rm_s * rm_h / 3; }})()"
                ),
                TargetLang::Wolfram => format!("Integrate[{f}, {{{v}, {a}, {b_hi}}}]"),
                TargetLang::Excel => format!("/* Integral({f}, {v}={a}..{b_hi}) */"),
                _ => format!("int({f}, {v}, {a}, {b_hi})"),
            }
        }
        Expr::Equation(lhs, rhs) => {
            let l = expr_to_code(lhs, lang, 0);
            let r = expr_to_code(rhs, lang, 0);
            match lang {
                TargetLang::Datenburg => format!("{} = {}", l, r),
                TargetLang::Rust => format!("let {} = {};", l, r),
                TargetLang::Cpp => format!("double {} = {};", l, r),
                TargetLang::JavaScript => format!("const {} = {};", l, r),
                TargetLang::PythonSympy => format!("sp.Eq({}, {})", l, r),
                TargetLang::Wolfram => format!("{} == {}", l, r),
                TargetLang::Excel => format!("={}", r),
                _ => format!("{} = {}", l, r),
            }
        }
        Expr::Compare(lhs, op, rhs) => {
            let l = expr_to_code(lhs, lang, 0);
            let r = expr_to_code(rhs, lang, 0);
            let op_str = compare_op(*op, lang);
            format!("{} {} {}", l, op_str, r)
        }
        Expr::Piecewise(branches) => piecewise_expr_to_code(branches, lang),
    }
}

fn compare_op(op: crate::cas::CmpOp, lang: TargetLang) -> &'static str {
    use crate::cas::CmpOp;
    match (lang, op) {
        (TargetLang::Excel, CmpOp::Ne) => "<>",
        (TargetLang::Excel, CmpOp::Eq) => "=",
        (TargetLang::Matlab, CmpOp::Ne) => "~=",
        (TargetLang::JavaScript, CmpOp::Eq) => "===",
        (TargetLang::JavaScript, CmpOp::Ne) => "!==",
        _ => op.code_op(),
    }
}

/// `x^(1/3)` has a real value for negative `x`, but every target's power function returns
/// NaN or a complex number there. Symbolic targets keep the plain power.
fn odd_root_to_code(base: &Expr, exp: &Expr, lang: TargetLang) -> Option<String> {
    let Expr::Div(num, den) = exp else { return None };
    let ratio = crate::eval_exact_rational(&Expr::Div(num.clone(), den.clone()), &Default::default())?;
    if ratio.den == 1 || ratio.den % 2 == 0 {
        return None;
    }
    let x = expr_to_code(base, lang, 0);
    let p = expr_to_code(exp, lang, 0);
    let even = ratio.num % 2 == 0;
    let magnitude = match lang {
        TargetLang::Rust => format!("({x}).abs().powf({p})"),
        TargetLang::PythonNumpy => format!("np.abs({x})**({p})"),
        TargetLang::Cpp => format!("std::pow(std::abs({x}), {p})"),
        TargetLang::JavaScript => format!("Math.pow(Math.abs({x}), {p})"),
        TargetLang::Matlab => format!("abs({x}).^({p})"),
        TargetLang::Excel => format!("ABS({x})^({p})"),
        _ => return None,
    };
    let sign = match lang {
        _ if even => return Some(format!("({magnitude})")),
        TargetLang::Rust => return Some(format!("{magnitude}.copysign({x})")),
        TargetLang::Cpp => return Some(format!("std::copysign({magnitude}, {x})")),
        TargetLang::PythonNumpy => "np.sign",
        TargetLang::JavaScript => "Math.sign",
        TargetLang::Matlab => "sign",
        _ => "SIGN",
    };
    let times = if lang == TargetLang::Matlab { ".*" } else { "*" };
    Some(format!("({sign}({x}) {times} {magnitude})"))
}

fn multi_call_to_code(name: &str, args: &[Expr], lang: TargetLang) -> String {
    use TargetLang::*;
    let a: Vec<String> = args.iter().map(|arg| expr_to_code(arg, lang, 0)).collect();
    let joined = a.join(", ");
    // Nest a two-argument function over all arguments.
    let fold = |f: &str| {
        a.iter().skip(1).fold(a[0].clone(), |acc, next| format!("{f}({acc}, {next})"))
    };
    let known = match (name, a.as_slice()) {
        ("max" | "min", [_, ..]) => match lang {
            Rust => Some(a.iter().skip(1).fold(format!("({})", a[0]), |acc, next| format!("{acc}.{name}({next})"))),
            Cpp => Some(format!("std::{name}({{{joined}}})")),
            JavaScript => Some(format!("Math.{name}({joined})")),
            PythonNumpy => Some(fold(&format!("np.{name}imum"))),
            PythonSympy => Some(format!("sp.{}({joined})", if name == "max" { "Max" } else { "Min" })),
            Matlab => Some(fold(name)),
            Wolfram => Some(format!("{}[{joined}]", if name == "max" { "Max" } else { "Min" })),
            _ => None,
        },
        ("clamp", [x, lo, hi]) => match lang {
            Rust => Some(format!("({x}).max({lo}).min({hi})")),
            Cpp => Some(format!("std::min(std::max({x}, {lo}), {hi})")),
            JavaScript => Some(format!("Math.min(Math.max({x}, {lo}), {hi})")),
            PythonNumpy => Some(format!("np.clip({x}, {lo}, {hi})")),
            PythonSympy => Some(format!("sp.Min(sp.Max({x}, {lo}), {hi})")),
            Matlab => Some(format!("min(max({x}, {lo}), {hi})")),
            Excel => Some(format!("MIN(MAX({x}, {lo}), {hi})")),
            Wolfram => Some(format!("Clip[{x}, {{{lo}, {hi}}}]")),
            _ => None,
        },
        ("pow", [..]) if args.len() == 2 => {
            let power = Expr::Pow(Box::new(args[0].clone()), Box::new(args[1].clone()));
            // Its own precedence is unknown here, so keep it closed.
            (lang != Datenburg).then(|| expr_to_code(&power, lang, 5))
        }
        ("log", [x, base]) => match lang {
            Rust => Some(format!("({x}).log({base})")),
            Cpp => Some(format!("(std::log({x}) / std::log({base}))")),
            JavaScript => Some(format!("(Math.log({x}) / Math.log({base}))")),
            PythonNumpy => Some(format!("(np.log({x}) / np.log({base}))")),
            PythonSympy => Some(format!("sp.log({x}, {base})")),
            Matlab => Some(format!("(log({x}) ./ log({base}))")),
            // Wolfram takes the base first.
            Wolfram => Some(format!("Log[{base}, {x}]")),
            _ => None,
        },
        ("atan2", [y, x]) => match lang {
            Rust => Some(format!("({y}).atan2({x})")),
            Cpp => Some(format!("std::atan2({y}, {x})")),
            JavaScript => Some(format!("Math.atan2({y}, {x})")),
            PythonNumpy => Some(format!("np.arctan2({y}, {x})")),
            PythonSympy => Some(format!("sp.atan2({y}, {x})")),
            // Excel and Wolfram take x first.
            Excel => Some(format!("ATAN2({x}, {y})")),
            Wolfram => Some(format!("ArcTan[{x}, {y}]")),
            _ => None,
        },
        ("hypot", [x, y]) => match lang {
            Rust => Some(format!("({x}).hypot({y})")),
            Cpp => Some(format!("std::hypot({x}, {y})")),
            JavaScript => Some(format!("Math.hypot({x}, {y})")),
            PythonNumpy => Some(format!("np.hypot({x}, {y})")),
            PythonSympy => Some(format!("sp.sqrt(({x})**2 + ({y})**2)")),
            Excel => Some(format!("SQRT(({x})^2 + ({y})^2)")),
            Wolfram => Some(format!("Sqrt[({x})^2 + ({y})^2]")),
            _ => None,
        },
        _ => None,
    };
    known.unwrap_or_else(|| match lang {
        Wolfram => format!("{name}[{joined}]"),
        Excel => format!("{}({joined})", name.to_uppercase()),
        _ => format!("{name}({joined})"),
    })
}

/// MATLAB sum of masked branches. Every mask excludes the branches before it: overlapping
/// conditions would otherwise add their values together.
fn matlab_piecewise(branches: &[(String, String)]) -> String {
    let mut earlier: Vec<String> = Vec::new();
    let mut terms = Vec::new();
    for (value, condition) in branches {
        let own = match condition.trim().to_lowercase().as_str() {
            "otherwise" | "else" | "true" => None,
            _ => Some(format!("({condition})")),
        };
        let mask: Vec<String> = earlier.iter().map(|c| format!("~{c}")).chain(own.clone()).collect();
        terms.push(if mask.is_empty() {
            format!("({value})")
        } else {
            format!("({value}) .* ({})", mask.join(" & "))
        });
        match own {
            Some(condition) => earlier.push(condition),
            None => break,
        }
    }
    terms.join(" + ")
}

fn cond_to_code(cond: &crate::cas::Condition, lang: TargetLang) -> String {
    use crate::cas::Condition;
    match cond {
        Condition::Always => match lang {
            TargetLang::PythonNumpy | TargetLang::PythonSympy | TargetLang::Datenburg => "True".into(),
            TargetLang::Wolfram => "True".into(),
            TargetLang::Excel => "TRUE".into(),
            _ => "true".into(),
        },
        Condition::Compare(l, op, r) => format!(
            "{} {} {}",
            expr_to_code(l, lang, 0),
            compare_op(*op, lang),
            expr_to_code(r, lang, 0)
        ),
        Condition::And(a, b) => {
            let la = cond_to_code(a, lang);
            let lb = cond_to_code(b, lang);
            match lang {
                TargetLang::Datenburg | TargetLang::PythonSympy => format!("({}) & ({})", la, lb),
                TargetLang::PythonNumpy => format!("(({}) & ({}))", la, lb),
                TargetLang::Excel => format!("AND({}, {})", la, lb),
                _ => format!("({}) && ({})", la, lb),
            }
        }
        Condition::Or(a, b) => {
            let la = cond_to_code(a, lang);
            let lb = cond_to_code(b, lang);
            match lang {
                TargetLang::Datenburg | TargetLang::PythonSympy | TargetLang::PythonNumpy => {
                    format!("(({}) | ({}))", la, lb)
                }
                TargetLang::Excel => format!("OR({}, {})", la, lb),
                _ => format!("({}) || ({})", la, lb),
            }
        }
    }
}

fn piecewise_expr_to_code(branches: &[(Expr, crate::cas::Condition)], lang: TargetLang) -> String {
    use crate::cas::Condition;
    if branches.is_empty() {
        return "0".into();
    }
    let pairs: Vec<(String, String, bool)> = branches
        .iter()
        .map(|(v, c)| {
            (
                expr_to_code(v, lang, 0),
                cond_to_code(c, lang),
                matches!(c, Condition::Always),
            )
        })
        .collect();

    match lang {
        TargetLang::Datenburg => {
            let mut args = Vec::new();
            for (i, (val, cond, is_always)) in pairs.iter().enumerate() {
                if *is_always && i + 1 == pairs.len() {
                    args.push(val.clone());
                } else {
                    args.push(cond.clone());
                    args.push(val.clone());
                }
            }
            format!("piecewise({})", args.join(", "))
        }
        TargetLang::Rust => {
            let mut out = String::new();
            for (i, (val, cond, is_always)) in pairs.iter().enumerate() {
                if i == 0 {
                    out.push_str(&format!("if {} {{ {} }}", cond, val));
                } else if *is_always || i + 1 == pairs.len() {
                    out.push_str(&format!(" else {{ {} }}", val));
                } else {
                    out.push_str(&format!(" else if {} {{ {} }}", cond, val));
                }
            }
            out
        }
        TargetLang::PythonNumpy => {
            let mut cur = pairs.last().map(|p| p.0.clone()).unwrap_or_else(|| "0.0".into());
            for (val, cond, _) in pairs.iter().rev().skip(1) {
                cur = format!("np.where({}, {}, {})", cond, val, cur);
            }
            cur
        }
        TargetLang::PythonSympy => {
            let items: Vec<String> = pairs
                .iter()
                .map(|(v, c, _)| format!("({}, {})", v, c))
                .collect();
            format!("sp.Piecewise({})", items.join(", "))
        }
        TargetLang::Cpp | TargetLang::JavaScript => {
            let mut cur = pairs.last().map(|p| p.0.clone()).unwrap_or_else(|| "0.0".into());
            for (val, cond, _) in pairs.iter().rev().skip(1) {
                cur = format!("(({}) ? ({}) : ({}))", cond, val, cur);
            }
            cur
        }
        TargetLang::Matlab => {
            let branches: Vec<(String, String)> = pairs.into_iter().map(|(v, c, _)| (v, c)).collect();
            matlab_piecewise(&branches)
        }
        TargetLang::Wolfram => {
            let items: Vec<String> = pairs
                .iter()
                .map(|(v, c, _)| format!("{{{}, {}}}", v, c))
                .collect();
            format!("Piecewise[{{{}}}]", items.join(", "))
        }
        TargetLang::Excel => {
            let mut cur = pairs.last().map(|p| p.0.clone()).unwrap_or_else(|| "0".into());
            for (val, cond, _) in pairs.iter().rev().skip(1) {
                cur = format!("IF({}, {}, {})", cond, val, cur);
            }
            cur
        }
        _ => String::new(),
    }
}

fn call_multi_to_code(name: &str, args: &[Expr], lang: TargetLang, parent_prec: u8) -> String {
    let rendered: Vec<String> = args.iter().map(|a| expr_to_code(a, lang, 0)).collect();
    let joined = rendered.join(", ");
    match (name, args) {
        ("mod" | "bmod", [a, b]) => {
            let la = expr_to_code(a, lang, 2);
            let lb = expr_to_code(b, lang, 3);
            let s = match lang {
                TargetLang::PythonNumpy | TargetLang::PythonSympy => {
                    format!("{la} % {lb}")
                }
                TargetLang::Rust => format!("({la}).rem_euclid({lb})"),
                TargetLang::Matlab => format!("mod({}, {})", rendered[0], rendered[1]),
                TargetLang::Excel => format!("MOD({}, {})", rendered[0], rendered[1]),
                _ => format!("mod({}, {})", rendered[0], rendered[1]),
            };
            if parent_prec > 2 && matches!(lang, TargetLang::PythonNumpy | TargetLang::PythonSympy) {
                format!("({s})")
            } else {
                s
            }
        }
        ("div" | "floordiv", [a, b]) => {
            let la = expr_to_code(a, lang, 2);
            let lb = expr_to_code(b, lang, 3);
            let s = match lang {
                TargetLang::PythonNumpy | TargetLang::PythonSympy => {
                    format!("{la} // {lb}")
                }
                TargetLang::Rust => format!("(({la}) / ({lb})).floor()"),
                TargetLang::Cpp => format!("std::floor(({la}) / ({lb}))"),
                TargetLang::JavaScript => format!("Math.floor(({la}) / ({lb}))"),
                TargetLang::Matlab => format!("floor(({la}) / ({lb}))"),
                TargetLang::Excel => format!("INT(({la})/({lb}))"),
                _ => format!("div({}, {})", rendered[0], rendered[1]),
            };
            if parent_prec > 2 && matches!(lang, TargetLang::PythonNumpy | TargetLang::PythonSympy) {
                format!("({s})")
            } else {
                s
            }
        }
        ("log", [x, base]) => {
            let lx = expr_to_code(x, lang, 0);
            let lb = expr_to_code(base, lang, 0);
            match lang {
                TargetLang::Rust => format!("({}).log({})", lx, lb),
                TargetLang::PythonNumpy => format!("(np.log({}) / np.log({}))", lx, lb),
                TargetLang::PythonSympy => format!("sp.log({}, {})", lx, lb),
                TargetLang::Cpp => format!("(std::log({}) / std::log({}))", lx, lb),
                TargetLang::JavaScript => format!("(Math.log({}) / Math.log({}))", lx, lb),
                TargetLang::Matlab => format!("(log({}) / log({}))", lx, lb),
                TargetLang::Excel => format!("LOG({}, {})", lx, lb),
                _ => format!("log({}, {})", lx, lb),
            }
        }
        ("binomial" | "nCr" | "ncr" | "choose" | "binom", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.binomial({})", joined),
            TargetLang::Excel => format!("COMBIN({})", joined),
            _ => format!("binomial({})", joined),
        },
        ("bessel_j" | "besselj" | "J", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.besselj({})", joined),
            _ => format!("bessel_j({})", joined),
        },
        ("bessel_y" | "bessely" | "Y", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.bessely({})", joined),
            _ => format!("bessel_y({})", joined),
        },
        ("bessel_i" | "besseli" | "I", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.besseli({})", joined),
            _ => format!("bessel_i({})", joined),
        },
        ("bessel_k" | "besselk" | "K", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.besselk({})", joined),
            _ => format!("bessel_k({})", joined),
        },
        ("beta" | "Beta", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.beta({})", joined),
            _ => format!("beta({})", joined),
        },
        ("polylog" | "Li", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.polylog({})", joined),
            _ => format!("polylog({})", joined),
        },
        ("lambertw" | "W", [_, _]) => match lang {
            TargetLang::PythonSympy => format!("sp.LambertW({}, {})", rendered[1], rendered[0]),
            _ => format!("lambertw({})", joined),
        },
        _ => match lang {
            TargetLang::Excel => format!("{}({})", name.to_uppercase(), joined),
            _ => format!("{}({})", name, joined),
        },
    }
}

fn is_library_function(name: &str) -> bool {
    crate::symbols::is_known_function(name) || matches!(name, "sqrt" | "abs" | "floor" | "ceil")
}

fn call_to_code(name: &str, arg: &Expr, lang: TargetLang) -> String {
    if name == "coth" && !matches!(lang, TargetLang::Datenburg | TargetLang::PythonSympy | TargetLang::Matlab | TargetLang::Excel | TargetLang::Wolfram) {
        let one = format_num_for_lang(1.0, lang);
        return format!("({one} / {})", call_to_code("tanh", arg, lang));
    }
    if matches!(name, "round" | "sign" | "sgn")
        && let Some(code) = half_away_call(name, &expr_to_code(arg, lang, 0), lang)
    {
        return code;
    }
    // Rust calls these as methods on the argument, so it must bind tightly there.
    let method = lang == TargetLang::Rust
        && matches!(name, "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "sqrt" | "ln" | "exp" | "floor"
            | "ceil" | "abs" | "log" | "arcsin" | "arccos" | "arctan" | "cot" | "sec" | "csc" | "coth" | "sech" | "csch"
            | "asin" | "acos" | "atan" | "asinh" | "acosh" | "atanh" | "arsinh" | "arcsinh" | "arcosh" | "arccosh"
            | "artanh" | "arctanh" | "cbrt" | "log2" | "log10");
    let a = expr_to_code(arg, lang, if method { 4 } else { 0 });
    match lang {
        TargetLang::Datenburg => match name {
            "ln" => format!("ln({})", a),
            "log" | "log10" => format!("log10({})", a),
            "arcsin" | "asin" => format!("asin({})", a),
            "arccos" | "acos" => format!("acos({})", a),
            "arctan" | "atan" => format!("atan({})", a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Rust => match name {
            "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "asinh" | "acosh" | "atanh"
            | "sqrt" | "cbrt" | "ln" | "log2" | "log10" | "exp" | "floor" | "ceil"
            | "abs" => format!("{}.{}()", a, name),
            "log" => format!("{}.log10()", a),
            "arcsin" | "asin" => format!("{}.asin()", a),
            "arccos" | "acos" => format!("{}.acos()", a),
            "arctan" | "atan" => format!("{}.atan()", a),
            "arsinh" | "arcsinh" => format!("{}.asinh()", a),
            "arcosh" | "arccosh" => format!("{}.acosh()", a),
            "artanh" | "arctanh" => format!("{}.atanh()", a),
            "cot" => format!("(1.0_f64 / {}.tan())", a),
            "sec" => format!("(1.0_f64 / {}.cos())", a),
            "csc" => format!("(1.0_f64 / {}.sin())", a),
            "coth" => format!("(1.0_f64 / {}.tanh())", a),
            "sech" => format!("(1.0_f64 / {}.cosh())", a),
            "csch" => format!("(1.0_f64 / {}.sinh())", a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::PythonNumpy => match name {
            "ln" => format!("np.log({})", a),
            "log" | "log10" => format!("np.log10({})", a),
            "log2" => format!("np.log2({})", a),
            "cbrt" => format!("np.cbrt({})", a),
            "asinh" | "arsinh" | "arcsinh" => format!("np.arcsinh({})", a),
            "acosh" | "arcosh" | "arccosh" => format!("np.arccosh({})", a),
            "atanh" | "artanh" | "arctanh" => format!("np.arctanh({})", a),
            "cot" => format!("(1.0 / np.tan({}))", a),
            "sec" => format!("(1.0 / np.cos({}))", a),
            "csc" => format!("(1.0 / np.sin({}))", a),
            "coth" => format!("(1.0 / np.tanh({}))", a),
            "sech" => format!("(1.0 / np.cosh({}))", a),
            "csch" => format!("(1.0 / np.sinh({}))", a),
            _ if is_library_function(name) => format!("np.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::PythonSympy => match name {
            "ln" => format!("sp.log({})", a),
            "log" | "log10" => format!("sp.log({}, 10)", a),
            "log2" => format!("sp.log({}, 2)", a),
            "cbrt" => format!("sp.cbrt({})", a),
            "arcsin" | "asin" => format!("sp.asin({})", a),
            "arccos" | "acos" => format!("sp.acos({})", a),
            "arctan" | "atan" => format!("sp.atan({})", a),
            "asinh" | "arsinh" | "arcsinh" => format!("sp.asinh({})", a),
            "acosh" | "arcosh" | "arccosh" => format!("sp.acosh({})", a),
            "atanh" | "artanh" | "arctanh" => format!("sp.atanh({})", a),
            "double_factorial" | "factorial2" => format!("sp.factorial2({})", a),
            "gamma" | "Gamma" => format!("sp.gamma({})", a),
            "zeta" => format!("sp.zeta({})", a),
            "ceil" => format!("sp.ceiling({})", a),
            "abs" => format!("sp.Abs({})", a),
            _ if is_library_function(name) => format!("sp.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Cpp => match name {
            "ln" => format!("std::log({})", a),
            "log" | "log10" => format!("std::log10({})", a),
            "log2" => format!("std::log2({})", a),
            "cbrt" => format!("std::cbrt({})", a),
            "arcsin" | "asin" => format!("std::asin({})", a),
            "arccos" | "acos" => format!("std::acos({})", a),
            "arctan" | "atan" => format!("std::atan({})", a),
            "asinh" | "arsinh" | "arcsinh" => format!("std::asinh({})", a),
            "acosh" | "arcosh" | "arccosh" => format!("std::acosh({})", a),
            "atanh" | "artanh" | "arctanh" => format!("std::atanh({})", a),
            "erf" => format!("std::erf({})", a),
            "erfc" => format!("std::erfc({})", a),
            "gamma" | "Gamma" => format!("std::tgamma({})", a),
            "lgamma" | "gamma_ln" => format!("std::lgamma({})", a),
            "cot" => format!("(1.0 / std::tan({}))", a),
            "sec" => format!("(1.0 / std::cos({}))", a),
            "csc" => format!("(1.0 / std::sin({}))", a),
            "coth" => format!("(1.0 / std::tanh({}))", a),
            "sech" => format!("(1.0 / std::cosh({}))", a),
            "csch" => format!("(1.0 / std::sinh({}))", a),
            _ if is_library_function(name) => format!("std::{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Matlab => match name {
            "ln" => format!("log({})", a),
            "log" | "log10" => format!("log10({})", a),
            "log2" => format!("log2({})", a),
            "cbrt" => format!("nthroot({}, 3)", a),
            "arcsin" | "asin" => format!("asin({})", a),
            "arccos" | "acos" => format!("acos({})", a),
            "arctan" | "atan" => format!("atan({})", a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::JavaScript => match name {
            "ln" => format!("Math.log({})", a),
            "log" | "log10" => format!("Math.log10({})", a),
            "log2" => format!("Math.log2({})", a),
            "cbrt" => format!("Math.cbrt({})", a),
            "arcsin" | "asin" => format!("Math.asin({})", a),
            "arccos" | "acos" => format!("Math.acos({})", a),
            "arctan" | "atan" => format!("Math.atan({})", a),
            "asinh" | "arsinh" | "arcsinh" => format!("Math.asinh({})", a),
            "acosh" | "arcosh" | "arccosh" => format!("Math.acosh({})", a),
            "atanh" | "artanh" | "arctanh" => format!("Math.atanh({})", a),
            "cot" => format!("(1 / Math.tan({}))", a),
            "sec" => format!("(1 / Math.cos({}))", a),
            "csc" => format!("(1 / Math.sin({}))", a),
            "coth" => format!("(1 / Math.tanh({}))", a),
            "sech" => format!("(1 / Math.cosh({}))", a),
            "csch" => format!("(1 / Math.sinh({}))", a),
            _ if is_library_function(name) => format!("Math.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Excel => match name {
            "ln" => format!("LN({})", a),
            "log" | "log10" => format!("LOG10({})", a),
            "log2" => format!("LOG({}, 2)", a),
            "arcsin" | "asin" => format!("ASIN({})", a),
            "arccos" | "acos" => format!("ACOS({})", a),
            "arctan" | "atan" => format!("ATAN({})", a),
            "double_factorial" | "factorial2" => format!("FACTDOUBLE({})", a),
            "gamma" | "Gamma" => format!("GAMMA({})", a),
            "floor" => format!("FLOOR({}, 1)", a),
            "ceil" => format!("CEILING({}, 1)", a),
            _ => format!("{}({})", name.to_uppercase(), a),
        },
        TargetLang::Wolfram => {
            let wf = match name {
                "sin" => "Sin",
                "cos" => "Cos",
                "tan" => "Tan",
                "cot" => "Cot",
                "sec" => "Sec",
                "csc" => "Csc",
                "arcsin" => "ArcSin",
                "arccos" => "ArcCos",
                "arctan" => "ArcTan",
                "sinh" => "Sinh",
                "cosh" => "Cosh",
                "tanh" => "Tanh",
                "sqrt" => "Sqrt",
                "ln" => "Log",
                "log" => "Log10",
                "exp" => "Exp",
                "floor" => "Floor",
                "ceil" => "Ceiling",
                "abs" => "Abs",
                _ => name,
            };
            format!("{}[{}]", wf, a)
        }
        _ => format!("{}({})", name, a),
    }
}

/// `round` takes halves away from zero and `sign(0)` is 0; several libraries differ.
fn half_away_call(name: &str, x: &str, lang: TargetLang) -> Option<String> {
    let round = name == "round";
    Some(match (lang, round) {
        (TargetLang::Rust, true) => format!("({x}).round()"),
        (TargetLang::Rust, false) => format!("(if {x} == 0.0 {{ 0.0 }} else {{ ({x}).signum() }})"),
        (TargetLang::Cpp, true) => format!("std::round({x})"),
        (TargetLang::Cpp, false) => format!("(({x} > 0.0) - ({x} < 0.0))"),
        (TargetLang::JavaScript, true) => format!("(Math.sign({x}) * Math.round(Math.abs({x})))"),
        (TargetLang::JavaScript, false) => format!("Math.sign({x})"),
        (TargetLang::PythonNumpy, true) => format!("(np.sign({x}) * np.floor(np.abs({x}) + 0.5))"),
        (TargetLang::PythonNumpy, false) => format!("np.sign({x})"),
        (TargetLang::PythonSympy, false) => format!("sp.sign({x})"),
        (TargetLang::Matlab, true) => format!("round({x})"),
        (TargetLang::Matlab, false) => format!("sign({x})"),
        (TargetLang::Excel, true) => format!("ROUND({x}, 0)"),
        (TargetLang::Excel, false) => format!("SIGN({x})"),
        (TargetLang::Wolfram, false) => format!("Sign[{x}]"),
        _ => return None,
    })
}
