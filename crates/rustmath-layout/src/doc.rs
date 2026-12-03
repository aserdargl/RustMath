use std::collections::HashMap;
use std::fmt::Write as _;

use rustmath_core::{parse_latex, to_speech_en};

use crate::layout::layout_math_styled;
use crate::metrics::{DefaultMetrics, MathStyle};
use crate::opentype_math::OpenTypeMathFont;
use crate::svg::{render_svg_with_font, SvgRenderOptions};

/// Configuration for compiling a Markdown + TeX Math document into standalone zero-JS HTML5.
#[derive(Debug, Clone)]
pub struct DocRenderOptions {
    pub title: String,
    pub inline_font_size: f32,
    pub display_font_size: f32,
    /// Emit deduplicated `<defs>`/`<use>` vector glyph outlines (zero font dependency).
    pub vector_paths: bool,
    /// Auto-number `$$...$$` display equations (`(1)`, `(2)`, ...) and resolve `\label`/`\ref`.
    pub number_equations: bool,
}

impl Default for DocRenderOptions {
    fn default() -> Self {
        Self {
            title: String::from("RustMath Document"),
            inline_font_size: 16.5,
            display_font_size: 22.0,
            vector_paths: true,
            number_equations: true,
        }
    }
}

/// Compile a Markdown document containing inline `$...$` and display `$$...$$` LaTeX math
/// (including `\label{...}` and `\ref{...}` / `\eqref{...}` cross-references) into a
/// self-contained, zero-JavaScript, print-ready HTML5 report with font-independent vector SVGs.
pub fn render_markdown_math_html(markdown: &str, opts: &DocRenderOptions) -> String {
    let ot = OpenTypeMathFont::from_embedded_or_system();
    let labels = collect_equation_labels(markdown);

    let mut body = String::with_capacity(markdown.len() * 3 + 1024);
    let mut eq_counter = 0usize;
    let mut in_code_block = false;
    let mut in_list = false;
    let mut lines = markdown.lines().peekable();

    while let Some(line) = lines.next() {
        let trimmed = line.trim();

        // Fenced code blocks ```
        if trimmed.starts_with("```") {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            if in_code_block {
                body.push_str("</code></pre>\n");
                in_code_block = false;
            } else {
                body.push_str("<pre><code>");
                in_code_block = true;
            }
            continue;
        }
        if in_code_block {
            let _ = writeln!(body, "{}", escape_html(line));
            continue;
        }

        // Display math block `$$ ... $$` (single-line or multi-line)
        if trimmed.starts_with("$$") {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            let mut math_src = String::new();
            let after_open = trimmed.strip_prefix("$$").unwrap_or("");
            if let Some(before_close) = after_open.strip_suffix("$$") {
                math_src.push_str(before_close.trim());
            } else {
                math_src.push_str(after_open);
                for next_line in lines.by_ref() {
                    let nt = next_line.trim();
                    if let Some(before_close) = nt.strip_suffix("$$") {
                        if !math_src.is_empty() {
                            math_src.push('\n');
                        }
                        math_src.push_str(before_close);
                        break;
                    } else {
                        if !math_src.is_empty() {
                            math_src.push('\n');
                        }
                        math_src.push_str(next_line);
                    }
                }
            }

            let (clean_latex, _lbl) = strip_label(&math_src);
            eq_counter += 1;
            let svg = render_formula_svg(&clean_latex, ot.as_ref(), opts.display_font_size, true, opts.vector_paths);
            if opts.number_equations {
                let _ = writeln!(
                    body,
                    "<div class=\"eq-block\" id=\"eq-{n}\"><div class=\"eq-svg\">{svg}</div><span class=\"eq-num\">({n})</span></div>",
                    n = eq_counter,
                    svg = svg
                );
            } else {
                let _ = writeln!(
                    body,
                    "<div class=\"eq-block\"><div class=\"eq-svg\">{svg}</div></div>",
                    svg = svg
                );
            }
            continue;
        }

        if trimmed.is_empty() {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            continue;
        }

        // Headings `#`, `##`, `###`
        if let Some(h3) = trimmed.strip_prefix("### ") {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            let _ = writeln!(body, "<h3>{}</h3>", render_inline_text(h3, ot.as_ref(), &labels, opts));
            continue;
        }
        if let Some(h2) = trimmed.strip_prefix("## ") {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            let _ = writeln!(body, "<h2>{}</h2>", render_inline_text(h2, ot.as_ref(), &labels, opts));
            continue;
        }
        if let Some(h1) = trimmed.strip_prefix("# ") {
            if in_list {
                body.push_str("</ul>\n");
                in_list = false;
            }
            let _ = writeln!(body, "<h1>{}</h1>", render_inline_text(h1, ot.as_ref(), &labels, opts));
            continue;
        }

        // Unordered list item `- ` or `* `
        if let Some(item) = trimmed.strip_prefix("- ").or_else(|| trimmed.strip_prefix("* ")) {
            if !in_list {
                body.push_str("<ul>\n");
                in_list = true;
            }
            let _ = writeln!(
                body,
                "<li>{}</li>",
                render_inline_text(item, ot.as_ref(), &labels, opts)
            );
            continue;
        }

        if in_list {
            body.push_str("</ul>\n");
            in_list = false;
        }
        let _ = writeln!(
            body,
            "<p>{}</p>",
            render_inline_text(trimmed, ot.as_ref(), &labels, opts)
        );
    }

    if in_list {
        body.push_str("</ul>\n");
    }
    if in_code_block {
        body.push_str("</code></pre>\n");
    }

    format!(
        r#"<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="utf-8"/>
<title>{title}</title>
<style>
  body {{ font-family: Georgia, 'Times New Roman', serif; color: #1c1917; background: #fff; max-width: 820px; margin: 40px auto; padding: 0 24px; line-height: 1.72; font-size: 16.5px; }}
  h1, h2, h3 {{ font-family: system-ui, -apple-system, sans-serif; color: #0f172a; margin-top: 1.6em; }}
  pre {{ background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px 14px; overflow-x: auto; font-size: 13.5px; }}
  code {{ font-family: ui-monospace, Consolas, monospace; font-size: 0.9em; background: #f1f5f9; padding: 1px 4px; border-radius: 3px; }}
  pre code {{ background: none; padding: 0; }}
  .eq-block {{ display: flex; align-items: center; justify-content: center; position: relative; margin: 1.2em 0; overflow-x: auto; }}
  .eq-svg {{ flex: 1; text-align: center; }}
  .eq-num {{ color: #475569; font-size: 0.92em; margin-left: 16px; white-space: nowrap; }}
  a.eq-ref {{ color: #0f766e; text-decoration: none; }}
  a.eq-ref:hover {{ text-decoration: underline; }}
  @media print {{ body {{ margin: 0; max-width: none; }} }}
</style>
</head>
<body>
{body}</body>
</html>
"#,
        title = escape_html(&opts.title),
        body = body
    )
}

fn render_formula_svg(
    latex: &str,
    ot: Option<&OpenTypeMathFont>,
    font_size: f32,
    display: bool,
    vector_paths: bool,
) -> String {
    let ast = parse_latex(latex.trim());
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let layout = if let Some(f) = ot {
        layout_math_styled(&ast, f, font_size, style, None, false, &[])
    } else {
        layout_math_styled(&ast, &DefaultMetrics, font_size, style, None, false, &[])
    };
    let mut svg_opts = if vector_paths {
        SvgRenderOptions::vector_paths()
    } else {
        SvgRenderOptions::default()
    };
    svg_opts.inline_baseline = !display;
    svg_opts.fg_color = String::from("currentColor");
    svg_opts.padding = if display { 6.0 } else { 1.5 };
    svg_opts.aria_label = Some(to_speech_en(&ast));
    render_svg_with_font(&layout, ot, &svg_opts).svg
}

fn render_inline_text(
    text: &str,
    ot: Option<&OpenTypeMathFont>,
    labels: &HashMap<String, usize>,
    opts: &DocRenderOptions,
) -> String {
    let mut out = String::with_capacity(text.len() * 2);
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0usize;

    while i < chars.len() {
        // Inline math `$...$`
        if chars[i] == '$' && (i == 0 || chars[i - 1] != '\\') {
            if let Some(end_rel) = chars[i + 1..].iter().position(|&c| c == '$') {
                let end = i + 1 + end_rel;
                let math_src: String = chars[i + 1..end].iter().collect();
                let svg = render_formula_svg(
                    &math_src,
                    ot,
                    opts.inline_font_size,
                    false,
                    opts.vector_paths,
                );
                out.push_str(&svg);
                i = end + 1;
                continue;
            }
        }
        // Cross-reference `\eqref{foo}` or `\ref{foo}`
        if chars[i] == '\\' {
            let rest: String = chars[i..].iter().collect();
            let prefix = if rest.starts_with("\\eqref{") {
                Some("\\eqref{")
            } else if rest.starts_with("\\ref{") {
                Some("\\ref{")
            } else {
                None
            };
            if let Some(p) = prefix {
                if let Some(close) = rest[p.len()..].find('}') {
                    let key = rest[p.len()..p.len() + close].trim();
                    if let Some(&num) = labels.get(key) {
                        let _ = write!(out, "<a class=\"eq-ref\" href=\"#eq-{0}\">({0})</a>", num);
                    } else {
                        let _ = write!(out, "(??)");
                    }
                    i += p.len() + close + 1;
                    continue;
                }
            }
        }
        // Inline code `` `...` ``
        if chars[i] == '`' {
            if let Some(end_rel) = chars[i + 1..].iter().position(|&c| c == '`') {
                let end = i + 1 + end_rel;
                let code_str: String = chars[i + 1..end].iter().collect();
                let _ = write!(out, "<code>{}</code>", escape_html(&code_str));
                i = end + 1;
                continue;
            }
        }
        // Bold `**...**`
        if i + 1 < chars.len() && chars[i] == '*' && chars[i + 1] == '*' {
            let rest: String = chars[i + 2..].iter().collect();
            if let Some(end_byte) = rest.find("**") {
                let inner = &rest[..end_byte];
                let _ = write!(out, "<strong>{}</strong>", escape_html(inner));
                i += 2 + inner.chars().count() + 2;
                continue;
            }
        }

        match chars[i] {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            c => out.push(c),
        }
        i += 1;
    }
    out
}

fn collect_equation_labels(markdown: &str) -> HashMap<String, usize> {
    let mut map = HashMap::new();
    let mut eq_num = 0usize;
    let mut lines = markdown.lines().peekable();
    while let Some(line) = lines.next() {
        let trimmed = line.trim();
        if trimmed.starts_with("$$") {
            let mut src = String::new();
            let after = trimmed.strip_prefix("$$").unwrap_or("");
            if let Some(before) = after.strip_suffix("$$") {
                src.push_str(before);
            } else {
                src.push_str(after);
                for nl in lines.by_ref() {
                    let nt = nl.trim();
                    if let Some(before) = nt.strip_suffix("$$") {
                        src.push_str(before);
                        break;
                    }
                    src.push_str(nl);
                }
            }
            eq_num += 1;
            let (_, lbl) = strip_label(&src);
            if let Some(name) = lbl {
                map.insert(name, eq_num);
            }
        }
    }
    map
}

fn strip_label(latex: &str) -> (String, Option<String>) {
    if let Some(pos) = latex.find("\\label{") {
        let after = &latex[pos + 7..];
        if let Some(end) = after.find('}') {
            let name = after[..end].trim().to_string();
            let mut cleaned = String::with_capacity(latex.len());
            cleaned.push_str(&latex[..pos]);
            cleaned.push_str(&after[end + 1..]);
            return (cleaned, Some(name));
        }
    }
    (latex.to_string(), None)
}

fn escape_html(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
