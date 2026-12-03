use std::fmt::Write as _;
use std::path::PathBuf;

use rustmath_core::{parse_latex, to_speech_en, to_speech_tr};
use rustmath_layout::{
    layout_math_styled, layout_math_wrapped, render_svg_with_font, DefaultMetrics, MathStyle,
    OpenTypeMathFont, SvgRenderOptions,
};

fn main() {
    let ot = OpenTypeMathFont::from_embedded_or_system();
    let font_label = ot
        .as_ref()
        .map(|f| format!("{} (MATH table: {})", f.font_name(), f.has_math_table()))
        .unwrap_or_else(|| "DefaultMetrics (headless)".to_string());

    let cases: &[(&str, &str, bool)] = &[
        ("Quadratic Formula", r"x = \frac{-b \pm \sqrt{b^2 - 4ac}}{2a}", true),
        ("Unary vs Binary Spacing", r"(-x) + a = -b - c", true),
        ("Sup/Sub Collision & Cramped", r"\frac{1}{x^2} + \sqrt{x^2} + x_{\frac{a}{b}}^{2}", true),
        ("Asymmetric Eval Bar", r"\left. \frac{df}{dx} \right|_{x=0} = \lim_{h \to 0} \frac{f(h) - f(0)}{h}", true),
        ("Conditional Probability (\\middle|)", r"P\left( A \;\middle|\; B \right) = \frac{P(A \cap B)}{P(B)}", true),
        ("Manual Delimiter Sizes", r"\big( \Big[ \bigg\{ \Bigg| x \Bigg| \bigg\} \Big] \big)", true),
        ("Overset & Underset", r"f(x) \overset{\text{def}}{=} \underset{t \to \infty}{\lim} \frac{1}{t} \int_0^t g(s)\,ds", true),
        ("Substack & Extensible Arrow", r"\sum_{\substack{i=1 \\ i \neq j}}^{n} a_{ij} \xrightarrow[T \to \infty]{k_1} \mathcal{L}(x)", true),
        ("Boxed, Cancel & Phantom", r"\boxed{E = mc^2} \quad \frac{\cancel{x} + 1}{\cancel{x}} \quad a\phantom{= b}c", true),
        ("Augmented Matrix (array)", r"\begin{array}{cc|c} 1 & 2 & 5 \\ 3 & 4 & 11 \end{array}", true),
        ("Piecewise Cases", r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}", true),
        ("Numbered Align", r"\begin{align} \nabla \cdot \mathbf{E} &= \frac{\rho}{\varepsilon_0} \\ \nabla \times \mathbf{B} &= \mu_0 \mathbf{J} + \mu_0 \varepsilon_0 \frac{\partial \mathbf{E}}{\partial t} \end{align}", true),
        ("Chemistry (\\ce)", r"\ce{H2O + CO2 <=> H2CO3} \quad \ce{Fe^{2+} -> Fe^{3+}}", true),
        ("SI Units (\\SI)", r"g = \SI{9.81}{\m/\s^2}, \quad R = \SI{470}{\ohm}, \quad T = \SI{25}{\celsius}", true),
        ("Math Alphabets", r"\mathbb{R} \quad \mathcal{L} \quad \mathfrak{g} \quad \mathsf{T} \quad \mathtt{0xFF} \quad \mathbf{\alpha\beta\Gamma}", true),
        ("Round Dot/Ddot Accents", r"\ddot{x} + 2\zeta\omega_n \dot{x} + \omega_n^2 x = 0", true),
        ("Inline Text Style Sum", r"\sum_{i=1}^{n} i^2 = \frac{n(n+1)(2n+1)}{6}", false),
    ];

    let mut html = String::with_capacity(64 * 1024);
    let _ = writeln!(
        html,
        r#"<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="utf-8"/>
<title>RustMath Visual Regression Gallery</title>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif; background: #f8fafc; color: #0f172a; margin: 24px auto; max-width: 1120px; padding: 0 16px; }}
  h1 {{ margin-bottom: 4px; }}
  .meta {{ color: #475569; margin-bottom: 24px; font-size: 14px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(480px, 1fr)); gap: 16px; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 16px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }}
  .card h3 {{ margin: 0 0 8px 0; font-size: 14px; color: #334155; }}
  .render {{ padding: 12px; background: #fcfcfd; border: 1px dashed #cbd5e1; border-radius: 6px; overflow-x: auto; }}
  .latex {{ font-family: ui-monospace, Consolas, monospace; font-size: 12px; color: #64748b; margin-top: 8px; word-break: break-all; }}
  .speech {{ font-size: 11px; color: #0f766e; margin-top: 4px; }}
</style>
</head>
<body>
<h1>RustMath Visual Regression Gallery</h1>
<div class="meta">Font Engine: <b>{}</b> · Mode: Font-independent Vector-Path SVG (<code>&lt;defs&gt;/&lt;use&gt;</code>)</div>
<div class="grid">"#,
        font_label
    );

    let mut svg_opts = SvgRenderOptions::vector_paths();
    svg_opts.padding = 8.0;

    for (title, latex, display) in cases {
        let ast = parse_latex(latex);
        let style = if *display {
            MathStyle::Display
        } else {
            MathStyle::Text
        };
        let layout = if let Some(ref f) = ot {
            layout_math_styled(&ast, f, 26.0, style, None, false, &[])
        } else {
            layout_math_styled(&ast, &DefaultMetrics, 26.0, style, None, false, &[])
        };
        let speech_tr = to_speech_tr(&ast);
        let speech_en = to_speech_en(&ast);
        svg_opts.aria_label = Some(speech_en.clone());
        let rendered = render_svg_with_font(&layout, ot.as_ref(), &svg_opts);

        let _ = writeln!(
            html,
            r#"<div class="card">
  <h3>{}</h3>
  <div class="render">{}</div>
  <div class="latex">{}</div>
  <div class="speech">TR: {} | EN: {}</div>
</div>"#,
            title,
            rendered.svg,
            latex.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;"),
            speech_tr,
            speech_en
        );
    }

    // Extra card: Automatic line breaking demo
    let long_latex = "f(x) = a_0 + a_1 x + a_2 x^2 + a_3 x^3 + a_4 x^4 + a_5 x^5 + a_6 x^6";
    let long_ast = parse_latex(long_latex);
    let wrapped = if let Some(ref f) = ot {
        layout_math_wrapped(&long_ast, f, 26.0, MathStyle::Display, 280.0, None, false, &[])
    } else {
        layout_math_wrapped(&long_ast, &DefaultMetrics, 26.0, MathStyle::Display, 280.0, None, false, &[])
    };
    let rendered_w = render_svg_with_font(&wrapped, ot.as_ref(), &svg_opts);
    let _ = writeln!(
        html,
        r#"<div class="card">
  <h3>Automatic Line Breaking (max_width = 280px)</h3>
  <div class="render">{}</div>
  <div class="latex">{}</div>
</div>"#,
        rendered_w.svg, long_latex
    );

    html.push_str("</div>\n</body>\n</html>\n");

    let out_path = PathBuf::from("target/rustmath_gallery.html");
    std::fs::create_dir_all("target").ok();
    std::fs::write(&out_path, html).expect("Failed to write gallery HTML");
    println!(
        "Generated RustMath Visual Regression Gallery ({} cases) -> {}",
        cases.len() + 1,
        out_path.display()
    );
}
