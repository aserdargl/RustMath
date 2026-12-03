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
    if list.nodes.len() == 1 {
        if let Node::Matrix { kind, rows } = &list.nodes[0] {
            return matrix_to_code(*kind, rows, lang);
        }
    }

    // 2. Check for `LHS = Matrix / Cases` (e.g. `f(x) = \begin{cases} ... \end{cases}` or `A = \begin{pmatrix} ...`)
    if let Some(eq_pos) = list
        .nodes
        .iter()
        .position(|n| matches!(n, Node::Symbol { display, .. } if display == "="))
    {
        let lhs_list = MathList::from_nodes(list.nodes[..eq_pos].to_vec());
        let rhs_list = MathList::from_nodes(list.nodes[eq_pos + 1..].to_vec());
        if rhs_list.nodes.len() == 1 {
            if let Node::Matrix { kind, rows } = &rhs_list.nodes[0] {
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
    }

    // 3. Standard algebraic / calculus expression translation
    match mathlist_to_expr(list) {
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
    let expr = mathlist_to_expr(list)?;
    let code = expr_to_code(&expr, lang, 0);
    if lang == TargetLang::Excel && !code.starts_with('=') {
        Ok(format!("={}", code))
    } else {
        Ok(code)
    }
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
            let items: Vec<String> = branches
                .iter()
                .map(|(v, c)| format!("({}) .* ({})", v, c))
                .collect();
            items.join(" + ")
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

fn translate_condition(list: &MathList, lang: TargetLang) -> String {
    let raw = to_asciimath(list);
    let normalized = raw
        .replace('≤', "<=")
        .replace('≥', ">=")
        .replace('≠', "!=")
        .replace('−', "-");
    if lang == TargetLang::Wolfram {
        normalized.replace("==", "==").trim().to_string()
    } else {
        normalized.trim().to_string()
    }
}

fn format_num_for_lang(v: f64, lang: TargetLang) -> String {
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
        || (v.abs() >= 1.0 && (v - v.round()).abs() < 1e-10 && v.abs() < 1e12);
    let format_float = |val: f64| -> String {
        if val != 0.0 && (val.abs() < 1e-4 || val.abs() >= 1e9) {
            format!("{:e}", val)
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
        Expr::Num(v) => format_num_for_lang(*v, lang),
        Expr::ExactInt(raw) => match lang {
            TargetLang::Rust => format!("{}.0_f64", raw),
            TargetLang::Cpp => format!("{}.0", raw),
            _ => raw.clone(),
        },
        Expr::Var(name) => {
            if let Some(c) = constant_for_lang(name, lang) {
                c.to_string()
            } else {
                normalize_ident(name)
            }
        }
        Expr::Neg(a) => {
            let inner = expr_to_code(a, lang, 3);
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
            // Exponentiation is right-associative: `(a**b)**c` must parenthesize `base`,
            // while `a**b**c` means `a**(b**c)`. Passing prec=5 to base forces parens on
            // both `Neg` (`(-x)**2`) and nested left `Pow` (`(2**3)**2`).
            let b_atom = expr_to_code(base, lang, 5);
            let b_raw = expr_to_code(base, lang, 0);
            let e_raw = expr_to_code(exp, lang, 0);
            let e_atom = expr_to_code(exp, lang, 4);
            let s = match lang {
                TargetLang::Rust => {
                    if let Expr::Num(n) = exp.as_ref() {
                        if (*n - n.round()).abs() < 1e-10 && n.abs() < 1000.0 {
                            format!("{}.powi({})", b_atom, n.round() as i32)
                        } else {
                            format!("{}.powf({})", b_atom, e_raw)
                        }
                    } else {
                        format!("{}.powf({})", b_atom, e_raw)
                    }
                }
                TargetLang::Datenburg | TargetLang::PythonNumpy | TargetLang::PythonSympy => {
                    format!("{}**{}", b_atom, e_atom)
                }
                TargetLang::Cpp => format!("std::pow({}, {})", b_raw, e_raw),
                TargetLang::Matlab => format!("{}.^{}", b_atom, e_atom),
                TargetLang::JavaScript => format!("Math.pow({}, {})", b_raw, e_raw),
                TargetLang::Excel | TargetLang::Wolfram => format!("{}^{}", b_atom, e_atom),
                _ => format!("{}^{}", b_atom, e_atom),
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
                TargetLang::Rust => format!("(1..=({} as u64)).product::<u64>() as f64", inner),
                TargetLang::PythonNumpy => format!("math.factorial(int({}))", inner),
                TargetLang::PythonSympy => format!("sp.factorial({})", inner),
                TargetLang::Cpp => format!("std::tgamma(({}) + 1.0)", inner),
                TargetLang::Matlab => format!("factorial({})", inner),
                TargetLang::JavaScript => format!("factorial({})", inner),
                TargetLang::Excel => format!("FACT({})", inner),
                TargetLang::Wolfram => format!("Factorial[{}]", inner),
                _ => format!("({})!", inner),
            }
        }
        Expr::Call(name, arg) => call_to_code(name, arg, lang),
        Expr::CallMulti(name, args) => {
            let rendered: Vec<String> = args.iter().map(|a| expr_to_code(a, lang, 0)).collect();
            let joined = rendered.join(", ");
            match lang {
                TargetLang::Wolfram => format!("{}[{}]", name, joined),
                TargetLang::Excel => format!("{}({})", name.to_uppercase(), joined),
                _ => format!("{}({})", name, joined),
            }
        }
        Expr::Index(base, indices) => {
            let b = expr_to_code(base, lang, 4);
            let idxs: Vec<String> = indices.iter().map(|e| expr_to_code(e, lang, 0)).collect();
            match lang {
                TargetLang::Rust | TargetLang::Cpp | TargetLang::JavaScript => {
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
                    "[&]() {{ double acc = 0.0; for (int {v} = {s}; {v} <= {e}; ++{v}) acc += {b}; return acc; }}()"
                ),
                TargetLang::Matlab => format!("sum(arrayfun(@({v}) {b}, ({s}):({e})))"),
                TargetLang::JavaScript => format!(
                    "(() => {{ let acc = 0; for (let {v} = {s}; {v} <= {e}; {v}++) acc += {b}; return acc; }})()"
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
                    "[&]() {{ double acc = 1.0; for (int {v} = {s}; {v} <= {e}; ++{v}) acc *= {b}; return acc; }}()"
                ),
                TargetLang::Matlab => format!("prod(arrayfun(@({v}) {b}, ({s}):({e})))"),
                TargetLang::JavaScript => format!(
                    "(() => {{ let acc = 1; for (let {v} = {s}; {v} <= {e}; {v}++) acc *= {b}; return acc; }})()"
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
            match lang {
                TargetLang::Datenburg => format!("integral({f}, {v}, {a}, {b_hi})"),
                TargetLang::Rust => format!(
                    "{{ let (a, b, n) = ({a}, {b_hi}, 400_usize); let h = (b - a) / n as f64; (0..=n).map(|i| {{ let {v} = a + i as f64 * h; let w = if i == 0 || i == n {{ 1.0 }} else if i % 2 == 1 {{ 4.0 }} else {{ 2.0 }}; w * ({f}) }}).sum::<f64>() * h / 3.0 }}"
                ),
                TargetLang::PythonNumpy => format!("scipy.integrate.quad(lambda {v}: {f}, {a}, {b_hi})[0]"),
                TargetLang::PythonSympy => format!("sp.integrate({f}, ({v}, {a}, {b_hi}))"),
                TargetLang::Cpp => format!(
                    "[&]() {{ double a = {a}, b = {b_hi}; int n = 400; double h = (b - a) / n, s = 0.0; for (int i = 0; i <= n; ++i) {{ double {v} = a + i * h; double w = (i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0); s += w * ({f}); }} return s * h / 3.0; }}()"
                ),
                TargetLang::Matlab => format!("integral(@({v}) {f}, {a}, {b_hi})"),
                TargetLang::JavaScript => format!(
                    "(() => {{ const a = {a}, b = {b_hi}, n = 400, h = (b - a) / n; let s = 0; for (let i = 0; i <= n; i++) {{ const {v} = a + i * h; const w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2); s += w * ({f}); }} return s * h / 3; }})()"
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
            let op_str = match (lang, op) {
                (TargetLang::Excel, crate::cas::CmpOp::Ne) => "<>",
                (TargetLang::Excel, crate::cas::CmpOp::Eq) => "=",
                (TargetLang::Matlab, crate::cas::CmpOp::Ne) => "~=",
                (TargetLang::JavaScript, crate::cas::CmpOp::Eq) => "===",
                (TargetLang::JavaScript, crate::cas::CmpOp::Ne) => "!==",
                _ => op.code_op(),
            };
            format!("{} {} {}", l, op_str, r)
        }
        Expr::Piecewise(branches) => piecewise_expr_to_code(branches, lang),
    }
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
            op.code_op(),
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
            let items: Vec<String> = pairs
                .iter()
                .map(|(v, c, _)| format!("({}) .* ({})", v, c))
                .collect();
            items.join(" + ")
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

fn call_to_code(name: &str, arg: &Expr, lang: TargetLang) -> String {
    let a = expr_to_code(arg, lang, 0);
    let a_atom = expr_to_code(arg, lang, 4);
    match lang {
        TargetLang::Datenburg => match name {
            "ln" => format!("ln({})", a),
            "log" => format!("log10({})", a),
            "arcsin" => format!("asin({})", a),
            "arccos" => format!("acos({})", a),
            "arctan" => format!("atan({})", a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Rust => match name {
            "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "sqrt" | "ln" | "exp" | "floor"
            | "ceil" | "abs" => format!("{}.{}()", a_atom, name),
            "log" => format!("{}.log10()", a_atom),
            "arcsin" => format!("{}.asin()", a_atom),
            "arccos" => format!("{}.acos()", a_atom),
            "arctan" => format!("{}.atan()", a_atom),
            "cot" => format!("(1.0_f64 / {}.tan())", a_atom),
            "sec" => format!("(1.0_f64 / {}.cos())", a_atom),
            "csc" => format!("(1.0_f64 / {}.sin())", a_atom),
            _ => format!("{}({})", name, a),
        },
        TargetLang::PythonNumpy => match name {
            "ln" => format!("np.log({})", a),
            "log" => format!("np.log10({})", a),
            "cot" => format!("(1.0 / np.tan({}))", a),
            "sec" => format!("(1.0 / np.cos({}))", a),
            "csc" => format!("(1.0 / np.sin({}))", a),
            _ if crate::symbols::is_known_function(name) => format!("np.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::PythonSympy => match name {
            "ln" => format!("sp.log({})", a),
            "log" => format!("sp.log({}, 10)", a),
            "arcsin" => format!("sp.asin({})", a),
            "arccos" => format!("sp.acos({})", a),
            "arctan" => format!("sp.atan({})", a),
            _ if crate::symbols::is_known_function(name) => format!("sp.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Cpp => match name {
            "ln" => format!("std::log({})", a),
            "log" => format!("std::log10({})", a),
            "arcsin" => format!("std::asin({})", a),
            "arccos" => format!("std::acos({})", a),
            "arctan" => format!("std::atan({})", a),
            "cot" => format!("(1.0 / std::tan({}))", a),
            "sec" => format!("(1.0 / std::cos({}))", a),
            "csc" => format!("(1.0 / std::sin({}))", a),
            _ if crate::symbols::is_known_function(name) => format!("std::{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Matlab => match name {
            "ln" => format!("log({})", a),
            "log" => format!("log10({})", a),
            "arcsin" => format!("asin({})", a),
            "arccos" => format!("acos({})", a),
            "arctan" => format!("atan({})", a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::JavaScript => match name {
            "ln" => format!("Math.log({})", a),
            "log" => format!("Math.log10({})", a),
            "arcsin" => format!("Math.asin({})", a),
            "arccos" => format!("Math.acos({})", a),
            "arctan" => format!("Math.atan({})", a),
            "cot" => format!("(1 / Math.tan({}))", a),
            "sec" => format!("(1 / Math.cos({}))", a),
            "csc" => format!("(1 / Math.sin({}))", a),
            _ if crate::symbols::is_known_function(name) => format!("Math.{}({})", name, a),
            _ => format!("{}({})", name, a),
        },
        TargetLang::Excel => match name {
            "ln" => format!("LN({})", a),
            "log" => format!("LOG10({})", a),
            "arcsin" => format!("ASIN({})", a),
            "arccos" => format!("ACOS({})", a),
            "arctan" => format!("ATAN({})", a),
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
