use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::Serialize;
use ttf_parser::{GlyphId, OutlineBuilder};

use crate::display::{DrawItem, LayoutResult};
use crate::metrics::FontFace;
use crate::opentype_math::OpenTypeMathFont;

/// Configuration for publication-grade standalone or inline HTML/WebView SVG rendering.
#[derive(Debug, Clone)]
pub struct SvgRenderOptions {
    /// Foreground color (`"currentColor"` recommended for inline WebView HTML so CSS themes apply automatically).
    pub fg_color: String,
    /// Optional background fill (`None` = transparent).
    pub bg_color: Option<String>,
    /// Outer padding in CSS pixels (`2.0` recommended for inline cells, `12.0` for standalone files).
    pub padding: f32,
    /// Emit inline CSS `vertical-align` baseline shift + `class="rustmath-svg"` + compact markup for WebView DOM embedding.
    pub inline_baseline: bool,
    /// Optional accessible label (`aria-label`).
    pub aria_label: Option<String>,
    /// Optional custom primary math font family (e.g. `"STIX Two Math"`).
    pub font_family: Option<String>,
    /// When `true` and an `OpenTypeMathFont` is available, emit every glyph as a deduplicated
    /// `<defs><path id="g..."/></defs>` + `<use>` vector outline for 100% font-independent,
    /// pixel-identical rendering across all browsers and operating systems.
    pub outline_glyphs: bool,
}

impl Default for SvgRenderOptions {
    fn default() -> Self {
        Self {
            fg_color: String::from("#111827"),
            bg_color: None,
            padding: 12.0,
            inline_baseline: false,
            aria_label: None,
            font_family: None,
            outline_glyphs: false,
        }
    }
}

impl SvgRenderOptions {
    /// Preset tailored for inline HTML / WebView embedding (Datenburg Sheet, Calculations, Equation Plotter).
    pub fn inline() -> Self {
        Self {
            fg_color: String::from("currentColor"),
            bg_color: None,
            padding: 2.0,
            inline_baseline: true,
            aria_label: None,
            font_family: None,
            outline_glyphs: false,
        }
    }

    /// Preset for 100% font-independent vector-path SVG (`<defs>`/`<use>` glyph outlines).
    pub fn vector_paths() -> Self {
        Self {
            outline_glyphs: true,
            ..Self::default()
        }
    }
}

/// Crisp SVG output paired with exact typographic metrics for seamless HTML baseline alignment.
#[derive(Debug, Clone, Serialize)]
pub struct RenderedSvg {
    pub svg: String,
    pub width: f32,
    pub height: f32,
    pub ascent: f32,
    pub descent: f32,
    /// Recommended CSS `vertical-align` shift in pixels (`-(descent + padding)`).
    pub baseline_shift: f32,
}

/// Export a laid-out equation to a standalone, crisp SVG document.
pub fn render_svg(
    layout: &LayoutResult,
    fg_color: &str,
    bg_color: Option<&str>,
    padding: f32,
) -> String {
    let opts = SvgRenderOptions {
        fg_color: fg_color.to_string(),
        bg_color: bg_color.map(str::to_string),
        padding,
        inline_baseline: false,
        aria_label: None,
        font_family: None,
        outline_glyphs: false,
    };
    render_svg_detailed(layout, &opts).svg
}

/// Export a laid-out equation to a compact, baseline-aligned inline SVG for HTML/WebView cells.
pub fn render_inline_svg(
    layout: &LayoutResult,
    fg_color: &str,
    padding: f32,
    aria_label: Option<&str>,
) -> RenderedSvg {
    let opts = SvgRenderOptions {
        fg_color: if fg_color.trim().is_empty() {
            String::from("currentColor")
        } else {
            fg_color.to_string()
        },
        bg_color: None,
        padding,
        inline_baseline: true,
        aria_label: aria_label.map(str::to_string),
        font_family: None,
        outline_glyphs: false,
    };
    render_svg_detailed(layout, &opts)
}

/// Full-featured SVG serializer returning both crisp markup and exact baseline geometry.
/// Automatically discovers the system `OpenTypeMathFont` when needed for `OutlineGlyph` items
/// or when `opts.outline_glyphs` is enabled.
pub fn render_svg_detailed(layout: &LayoutResult, opts: &SvgRenderOptions) -> RenderedSvg {
    let needs_font = opts.outline_glyphs
        || layout
            .items
            .iter()
            .any(|it| matches!(it, DrawItem::OutlineGlyph { .. }));
    let auto_font = if needs_font {
        OpenTypeMathFont::load_system_math_font()
    } else {
        None
    };
    render_svg_with_font(layout, auto_font.as_ref(), opts)
}

/// Full-featured SVG serializer with an explicit optional `OpenTypeMathFont` for zero-drift
/// `<defs><path/></defs>` + `<use>` vector glyph rendering and OpenType `MATH` stretchy glyphs.
pub fn render_svg_with_font(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    opts: &SvgRenderOptions,
) -> RenderedSvg {
    let pad = opts.padding.max(0.0);
    let min_dim = if opts.inline_baseline { 6.0 } else { 20.0 };
    let w = (layout.width + pad * 2.0).max(min_dim);
    let total_h = layout.total_height().max(1.0);
    let h = (total_h + pad * 2.0).max(min_dim);
    let baseline_shift = -(layout.descent + pad);

    let nl = if opts.inline_baseline { "" } else { "\n" };
    let ind = if opts.inline_baseline { "" } else { "    " };

    // Collect deduplicated glyph path definitions (in font design units, Y flipped for SVG)
    let mut glyph_defs: BTreeMap<u16, String> = BTreeMap::new();
    let mut body = String::with_capacity(layout.items.len() * 110 + 128);

    let math_stack = match opts.font_family.as_deref() {
        Some(custom) if !custom.trim().is_empty() => {
            format!(
                "'{}', 'Cambria Math', 'STIX Two Math', 'Latin Modern Math', Georgia, serif",
                escape_attr(custom.trim())
            )
        }
        _ => String::from("'Cambria Math', 'STIX Two Math', 'Latin Modern Math', Georgia, serif"),
    };

    let face_opt = font.and_then(|f| f.face());
    let upem = face_opt
        .as_ref()
        .map(|f| f.units_per_em().max(1) as f32)
        .unwrap_or(1000.0);

    for item in &layout.items {
        match item {
            DrawItem::Glyph {
                x,
                baseline_y,
                text,
                size,
                face,
                color,
            } => {
                let fill = color.as_deref().unwrap_or(&opts.fg_color);
                if opts.outline_glyphs {
                    if let (Some(ot), Some(ttf_face)) = (font, &face_opt) {
                        let scale = *size / upem;
                        let mut cursor_x = *x;
                        let mut emitted_any = false;
                        for ch in text.chars() {
                            if let Some((gid, adv_em)) = ot.resolve_glyph(ttf_face, ch, *face) {
                                if ensure_glyph_def(ttf_face, gid, &mut glyph_defs) {
                                    let _ = write!(
                                        body,
                                        "{}<use href=\"#g{}\" transform=\"translate({:.2},{:.2}) scale({:.5})\" fill=\"{}\"/>{}",
                                        ind,
                                        gid.0,
                                        cursor_x,
                                        baseline_y,
                                        scale,
                                        escape_attr(fill),
                                        nl
                                    );
                                    emitted_any = true;
                                }
                                cursor_x += adv_em * *size;
                            } else {
                                cursor_x += *size * 0.52;
                            }
                        }
                        if emitted_any {
                            continue;
                        }
                    }
                }

                let (family, style, weight) = match face {
                    FontFace::MathItalic => (math_stack.as_str(), "italic", "normal"),
                    FontFace::MathRoman => (math_stack.as_str(), "normal", "normal"),
                    FontFace::MathBold => (math_stack.as_str(), "normal", "bold"),
                    FontFace::Blackboard => (math_stack.as_str(), "normal", "bold"),
                    FontFace::Calligraphic => {
                        ("'Brush Script MT', 'Segoe Script', cursive", "italic", "normal")
                    }
                    FontFace::Fraktur => (math_stack.as_str(), "normal", "normal"),
                    FontFace::SansSerif => ("'Segoe UI', system-ui, sans-serif", "normal", "normal"),
                    FontFace::Monospace => ("'Cascadia Mono', 'Consolas', monospace", "normal", "normal"),
                    FontFace::Text => ("'Segoe UI', system-ui, sans-serif", "normal", "normal"),
                };
                let _ = write!(
                    body,
                    "{}<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"{}\" font-size=\"{:.2}\"",
                    ind, x, baseline_y, family, size
                );
                if style != "normal" {
                    let _ = write!(body, " font-style=\"{}\"", style);
                }
                if weight != "normal" {
                    let _ = write!(body, " font-weight=\"{}\"", weight);
                }
                let _ = write!(
                    body,
                    " fill=\"{}\">{}</text>{}",
                    escape_attr(fill),
                    escape_svg(text),
                    nl
                );
            }
            DrawItem::OutlineGlyph {
                x,
                baseline_y,
                glyph_id,
                size,
                fallback_text,
                color,
            } => {
                let fill = color.as_deref().unwrap_or(&opts.fg_color);
                if let Some(ttf_face) = &face_opt {
                    let gid = GlyphId(*glyph_id);
                    if ensure_glyph_def(ttf_face, gid, &mut glyph_defs) {
                        let scale = *size / upem;
                        let _ = write!(
                            body,
                            "{}<use href=\"#g{}\" transform=\"translate({:.2},{:.2}) scale({:.5})\" fill=\"{}\"/>{}",
                            ind,
                            glyph_id,
                            x,
                            baseline_y,
                            scale,
                            escape_attr(fill),
                            nl
                        );
                        continue;
                    }
                }
                let _ = write!(
                    body,
                    "{}<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"{}\" font-size=\"{:.2}\" fill=\"{}\">{}</text>{}",
                    ind,
                    x,
                    baseline_y,
                    math_stack,
                    size,
                    escape_attr(fill),
                    escape_svg(fallback_text),
                    nl
                );
            }
            DrawItem::Rule { x, y, w, h, color } => {
                let fill = color.as_deref().unwrap_or(&opts.fg_color);
                let _ = write!(
                    body,
                    "{}<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>{}",
                    ind,
                    x,
                    y,
                    w,
                    h.max(0.8),
                    escape_attr(fill),
                    nl
                );
            }
            DrawItem::Circle { cx, cy, r, color } => {
                let fill = color.as_deref().unwrap_or(&opts.fg_color);
                let _ = write!(
                    body,
                    "{}<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"{}\"/>{}",
                    ind,
                    cx,
                    cy,
                    r.max(0.6),
                    escape_attr(fill),
                    nl
                );
            }
            DrawItem::Polyline {
                points,
                stroke_width,
                color,
            } => {
                let stroke = color.as_deref().unwrap_or(&opts.fg_color);
                let mut pts = String::with_capacity(points.len() * 12);
                for (i, (px, py)) in points.iter().enumerate() {
                    if i > 0 {
                        pts.push(' ');
                    }
                    let _ = write!(pts, "{:.2},{:.2}", px, py);
                }
                let _ = write!(
                    body,
                    "{}<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.2}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/>{}",
                    ind,
                    pts,
                    escape_attr(stroke),
                    stroke_width,
                    nl
                );
            }
            DrawItem::PlaceholderBox { x, y, w, h } => {
                let _ = write!(
                    body,
                    "{}<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"none\" stroke=\"#b45309\" stroke-opacity=\"0.65\" stroke-width=\"1\" stroke-dasharray=\"3,2\" rx=\"2\"/>{}",
                    ind, x, y, w, h, nl
                );
            }
            DrawItem::SelectionRect { .. } | DrawItem::Caret { .. } => {}
        }
    }

    let mut out = String::with_capacity(body.len() + glyph_defs.len() * 160 + 256);
    out.push_str("<svg xmlns=\"http://www.w3.org/2000/svg\"");
    if opts.inline_baseline {
        out.push_str(" class=\"rustmath-svg\" role=\"math\" shape-rendering=\"geometricPrecision\"");
        if let Some(ref label) = opts.aria_label {
            if !label.is_empty() {
                let _ = write!(out, " aria-label=\"{}\"", escape_attr(label));
            }
        }
        let _ = write!(
            out,
            " style=\"vertical-align:{:.2}px;display:inline-block;overflow:visible;\"",
            baseline_shift
        );
    }
    let _ = write!(
        out,
        " width=\"{:.2}\" height=\"{:.2}\" viewBox=\"0 0 {:.2} {:.2}\">{}",
        w, h, w, h, nl
    );

    if !glyph_defs.is_empty() {
        let _ = write!(out, "{}<defs>{}", if opts.inline_baseline { "" } else { "  " }, nl);
        for (gid, path_d) in &glyph_defs {
            let _ = write!(out, "{}<path id=\"g{}\" d=\"{}\"/>{}", ind, gid, path_d, nl);
        }
        let _ = write!(out, "{}</defs>{}", if opts.inline_baseline { "" } else { "  " }, nl);
    }

    if let Some(ref bg) = opts.bg_color {
        let _ = write!(
            out,
            "{}<rect x=\"0\" y=\"0\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>{}",
            if opts.inline_baseline { "" } else { "  " },
            w,
            h,
            escape_attr(bg),
            nl
        );
    }

    let has_translate = pad > 0.001;
    if has_translate {
        let _ = write!(
            out,
            "{}<g transform=\"translate({:.2},{:.2})\">{}",
            if opts.inline_baseline { "" } else { "  " },
            pad,
            pad,
            nl
        );
    }

    out.push_str(&body);

    if has_translate {
        let _ = write!(
            out,
            "{}</g>{}",
            if opts.inline_baseline { "" } else { "  " },
            nl
        );
    }
    out.push_str("</svg>");
    if !opts.inline_baseline {
        out.push('\n');
    }

    RenderedSvg {
        svg: out,
        width: w,
        height: h,
        ascent: layout.ascent,
        descent: layout.descent,
        baseline_shift,
    }
}

fn ensure_glyph_def(
    face: &ttf_parser::Face<'_>,
    gid: GlyphId,
    defs: &mut BTreeMap<u16, String>,
) -> bool {
    if defs.contains_key(&gid.0) {
        return true;
    }
    let mut pb = SvgPathBuilder(String::new());
    if face.outline_glyph(gid, &mut pb).is_some() && !pb.0.is_empty() {
        defs.insert(gid.0, pb.0);
        true
    } else {
        false
    }
}

/// Converts OpenType glyph outlines (Y-up in design units) directly into compact SVG path data (Y-down).
struct SvgPathBuilder(String);

impl OutlineBuilder for SvgPathBuilder {
    fn move_to(&mut self, x: f32, y: f32) {
        let _ = write!(self.0, "M{:.1} {:.1}", x, -y);
    }

    fn line_to(&mut self, x: f32, y: f32) {
        let _ = write!(self.0, "L{:.1} {:.1}", x, -y);
    }

    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        let _ = write!(self.0, "Q{:.1} {:.1} {:.1} {:.1}", x1, -y1, x, -y);
    }

    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        let _ = write!(
            self.0,
            "C{:.1} {:.1} {:.1} {:.1} {:.1} {:.1}",
            x1, -y1, x2, -y2, x, -y
        );
    }

    fn close(&mut self) {
        self.0.push('Z');
    }
}

fn escape_svg(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn escape_attr(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
