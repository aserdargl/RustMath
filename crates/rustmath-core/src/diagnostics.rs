use serde::{Deserialize, Serialize};

use crate::symbols::{
    all_commands, is_known_function, lookup_accent, lookup_big_op, lookup_style, lookup_symbol_node,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DiagnosticSeverity {
    Error,
    Warning,
}

/// Span-accurate diagnostic for LaTeX / formula input with optional auto-fix suggestion.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FormulaDiagnostic {
    /// Start byte offset in the input string.
    pub start: usize,
    /// End byte offset in the input string (exclusive).
    pub end: usize,
    pub severity: DiagnosticSeverity,
    pub message: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub suggestion: Option<String>,
}

const EXTRA_KNOWN_COMMANDS: &[&str] = &[
    "frac", "dfrac", "tfrac", "binom", "sqrt", "left", "right", "middle", "big", "bigl", "bigr",
    "bigm", "Big", "Bigl", "Bigr", "Bigm", "bigg", "biggl", "biggr", "biggm", "Bigg", "Biggl",
    "Biggr", "Biggm", "begin", "end", "textcolor", "color", "text", "textrm", "mbox", "mathrm",
    "operatorname", "tag", "notag", "nonumber", "xrightarrow", "xleftarrow", "substack", "overset",
    "underset", "stackrel", "ce", "SI", "si", "qty", "unit", "quad", "qquad", "limits", "nolimits",
    "displaystyle", "textstyle", "hline", "square", "placeholder", "langle", "rangle", "lfloor",
    "rfloor", "lceil", "rceil", "Vert", "vert",
];

/// Inspect a LaTeX math string and report exact byte-span diagnostics:
/// - Unbalanced `{` / `}` braces
/// - Unmatched `\left` / `\right` delimiters
/// - Unknown LaTeX commands with Levenshtein "did you mean ...?" suggestions
/// - Consecutive binary operators (e.g. `++`, `//`)
pub fn diagnose_latex(input: &str) -> Vec<FormulaDiagnostic> {
    let mut diags = Vec::new();
    let bytes = input.as_bytes();
    let mut brace_stack: Vec<usize> = Vec::new();
    let mut left_stack: Vec<usize> = Vec::new();
    let mut i = 0usize;

    while i < bytes.len() {
        let b = bytes[i];
        match b {
            b'{' => {
                brace_stack.push(i);
                i += 1;
            }
            b'}' => {
                if brace_stack.pop().is_none() {
                    diags.push(FormulaDiagnostic {
                        start: i,
                        end: i + 1,
                        severity: DiagnosticSeverity::Error,
                        message: "Eşleşmeyen kapanış süslü parantezi `}`".into(),
                        suggestion: Some("Fazla `}` karakterini kaldırın veya açılış `{` ekleyin".into()),
                    });
                }
                i += 1;
            }
            b'\\' => {
                let cmd_start = i;
                i += 1;
                if i >= bytes.len() {
                    diags.push(FormulaDiagnostic {
                        start: cmd_start,
                        end: i,
                        severity: DiagnosticSeverity::Error,
                        message: "Tamamlanmamış LaTeX komutu `\\`".into(),
                        suggestion: None,
                    });
                    break;
                }
                if bytes[i].is_ascii_alphabetic() {
                    let name_start = i;
                    while i < bytes.len() && bytes[i].is_ascii_alphabetic() {
                        i += 1;
                    }
                    let cmd = &input[name_start..i];
                    if cmd == "left" {
                        left_stack.push(cmd_start);
                    } else if cmd == "right" {
                        if left_stack.pop().is_none() {
                            diags.push(FormulaDiagnostic {
                                start: cmd_start,
                                end: i,
                                severity: DiagnosticSeverity::Error,
                                message: "Eşleşmeyen `\\right` ayırıcısı (`\\left` eksik)".into(),
                                suggestion: Some("Öncesine `\\left(` veya `\\left.` ekleyin".into()),
                            });
                        }
                    } else if !is_known_latex_cmd(cmd) {
                        let suggestion = closest_command(cmd).map(|c| format!("\\{}", c));
                        diags.push(FormulaDiagnostic {
                            start: cmd_start,
                            end: i,
                            severity: DiagnosticSeverity::Warning,
                            message: format!("Bilinmeyen LaTeX komutu `\\{}`", cmd),
                            suggestion,
                        });
                    }
                } else {
                    // Single-character escape like `\,`, `\{`, `\\`
                    i += 1;
                }
            }
            b'/' if i + 1 < bytes.len() && bytes[i + 1] == b'/' => {
                diags.push(FormulaDiagnostic {
                    start: i,
                    end: i + 2,
                    severity: DiagnosticSeverity::Error,
                    message: "Ardışık bölme operatörü `//` geçersiz".into(),
                    suggestion: Some("Tek `/` veya `\\frac{a}{b}` kullanın".into()),
                });
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }

    for open_pos in brace_stack {
        diags.push(FormulaDiagnostic {
            start: open_pos,
            end: (open_pos + 1).min(input.len()),
            severity: DiagnosticSeverity::Error,
            message: "Kapatılmamış süslü parantez `{`".into(),
            suggestion: Some("Eşleşen bir `}` ekleyin".into()),
        });
    }

    for left_pos in left_stack {
        diags.push(FormulaDiagnostic {
            start: left_pos,
            end: (left_pos + 5).min(input.len()),
            severity: DiagnosticSeverity::Error,
            message: "Kapatılmamış `\\left` ayırıcısı (`\\right` eksik)".into(),
            suggestion: Some("İfadenin sonuna `\\right)` veya `\\right.` ekleyin".into()),
        });
    }

    // Dimensional / unit consistency check when syntax is valid and units appear
    if diags.is_empty()
        && (input.contains("\\SI")
            || input.contains("\\qty")
            || input.contains("\\unit")
            || input.contains("\\text{")
            || input.contains("\\mathrm{"))
    {
        let ast = crate::parser::parse_latex(input);
        if let Ok(expr) = crate::cas::mathlist_to_expr(&ast)
            && let Err(err) = crate::units::eval_quantity(&expr, &std::collections::HashMap::new()) {
                let lower = err.to_lowercase();
                if lower.contains("dimension")
                    || lower.contains("incompatible")
                    || lower.contains("boyut")
                    || lower.contains("unit")
                {
                    diags.push(FormulaDiagnostic {
                        start: 0,
                        end: input.len(),
                        severity: DiagnosticSeverity::Error,
                        message: format!("Birim / boyut tutarsızlığı: {err}"),
                        suggestion: Some("Toplanan veya karşılaştırılan terimlerin aynı fiziksel boyutta olduğundan emin olun".into()),
                    });
                }
            }
    }

    // Semantic disambiguation: single-letter `f(...)` could mean function call or `f * (...)`
    if diags.is_empty() {
        let mut idx = 0usize;
        while idx + 1 < bytes.len() {
            if bytes[idx].is_ascii_alphabetic() && bytes[idx + 1] == b'(' {
                let prev_is_ident_or_cmd = idx > 0
                    && (bytes[idx - 1].is_ascii_alphabetic() || bytes[idx - 1] == b'\\');
                if !prev_is_ident_or_cmd {
                    let ch = bytes[idx] as char;
                    diags.push(FormulaDiagnostic {
                        start: idx,
                        end: idx + 2,
                        severity: DiagnosticSeverity::Warning,
                        message: format!(
                            "Anlamsal belirsizlik: `{ch}(...)` fonksiyon çağrısı mı yoksa `{ch} · (...)` çarpımı mı?"
                        ),
                        suggestion: Some(format!(
                            "Çarpım ise `{ch} \\cdot (...)` yazın; fonksiyon ise `{ch}` tanımlı olmalı"
                        )),
                    });
                    break;
                }
            }
            idx += 1;
        }
    }

    diags
}

fn is_known_latex_cmd(cmd: &str) -> bool {
    EXTRA_KNOWN_COMMANDS.contains(&cmd)
        || lookup_symbol_node(cmd).is_some()
        || is_known_function(cmd)
        || lookup_big_op(cmd).is_some()
        || lookup_accent(cmd).is_some()
        || lookup_style(cmd).is_some()
}

fn closest_command(unknown: &str) -> Option<&'static str> {
    let mut best: Option<(&'static str, usize)> = None;
    let candidates = all_commands()
        .iter()
        .map(|c| c.name)
        .chain(EXTRA_KNOWN_COMMANDS.iter().copied());
    for cand in candidates {
        let d = levenshtein(unknown, cand);
        if d <= 2 && best.map(|(_, bd)| d < bd).unwrap_or(true) {
            best = Some((cand, d));
        }
    }
    best.map(|(c, _)| c)
}

fn levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut curr = vec![0usize; b.len() + 1];
    for (i, &ca) in a.iter().enumerate() {
        curr[0] = i + 1;
        for (j, &cb) in b.iter().enumerate() {
            let cost = usize::from(ca != cb);
            curr[j + 1] = (prev[j + 1] + 1).min(curr[j] + 1).min(prev[j] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[b.len()]
}
