use tiny_skia::{
    Color, FillRule, LineCap, LineJoin, Paint, PathBuilder, Pixmap, Rect, Stroke, Transform,
};
use ttf_parser::OutlineBuilder;

use crate::display::{DrawItem, LayoutResult};
use crate::opentype_math::OpenTypeMathFont;

/// Render a `LayoutResult` to a crisp, high-DPI anti-aliased RGBA PNG image.
///
/// - Pass `bg_hex = None` for a **fully transparent background** (ideal for slides, papers, dark/light docs).
/// - Pass `dpi = 300.0` (or `192.0`, `600.0`) for publication-quality resolution (96 DPI = 1x).
/// - Uses `OpenTypeMathFont` glyph outlines when provided or auto-discovered from the system.
pub fn render_png(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    fg_hex: &str,
    bg_hex: Option<&str>,
    padding: f32,
    dpi: f32,
) -> Result<Vec<u8>, String> {
    let scale = (dpi / 96.0).clamp(0.5, 10.0);
    let pixmap = render_pixmap(layout, font, fg_hex, bg_hex, padding, scale)?;
    pixmap
        .encode_png()
        .map_err(|e| format!("PNG kodlama hatası: {}", e))
}

/// Render a `LayoutResult` directly into unpremultiplied RGBA8 pixels `(width, height, rgba_bytes)`
/// at `scale` (e.g. `pixels_per_point` for HiDPI GPU textures in egui/WebGPU without PNG overhead).
pub fn render_rgba(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    fg_hex: &str,
    bg_hex: Option<&str>,
    padding: f32,
    scale: f32,
) -> Result<(u32, u32, Vec<u8>), String> {
    let pixmap = render_pixmap(layout, font, fg_hex, bg_hex, padding, scale.clamp(0.5, 10.0))?;
    let w = pixmap.width();
    let h = pixmap.height();
    // Convert premultiplied RGBA -> straight RGBA8 for standard GPU/egui texture uploads
    let mut out = Vec::with_capacity((w * h * 4) as usize);
    for p in pixmap.pixels() {
        let a = p.alpha();
        if a == 0 {
            out.extend_from_slice(&[0, 0, 0, 0]);
        } else if a == 255 {
            out.extend_from_slice(&[p.red(), p.green(), p.blue(), 255]);
        } else {
            let af = a as f32 / 255.0;
            out.push(((p.red() as f32 / af).round().clamp(0.0, 255.0)) as u8);
            out.push(((p.green() as f32 / af).round().clamp(0.0, 255.0)) as u8);
            out.push(((p.blue() as f32 / af).round().clamp(0.0, 255.0)) as u8);
            out.push(a);
        }
    }
    Ok((w, h, out))
}

fn render_pixmap(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    fg_hex: &str,
    bg_hex: Option<&str>,
    padding: f32,
    scale: f32,
) -> Result<Pixmap, String> {
    let logical_w = (layout.width + padding * 2.0).max(20.0);
    let logical_h = (layout.total_height() + padding * 2.0).max(20.0);

    // A formula larger than the bitmap limit is scaled down, never cut off.
    const MAX_SIDE: f32 = 8192.0;
    let scale = scale.min(MAX_SIDE / logical_w).min(MAX_SIDE / logical_h);
    let px_w = ((logical_w * scale).ceil() as u32).clamp(16, 8192);
    let px_h = ((logical_h * scale).ceil() as u32).clamp(16, 8192);

    let mut pixmap =
        Pixmap::new(px_w, px_h).ok_or_else(|| "PNG piksel tamponu oluşturulamadı".to_string())?;

    if let Some(bg) = bg_hex {
        pixmap.fill(parse_color(bg, Color::WHITE));
    }

    let auto_font = if font.is_none() {
        OpenTypeMathFont::from_embedded_or_system()
    } else {
        None
    };
    let active_font = font.or(auto_font.as_ref());

    let default_fg = parse_color(fg_hex, Color::from_rgba8(17, 24, 39, 255));
    let xf = Transform::from_scale(scale, scale);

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
                let col = color
                    .as_deref()
                    .map(|c| parse_color(c, default_fg))
                    .unwrap_or(default_fg);
                let mut paint = Paint::default();
                paint.set_color(col);
                paint.anti_alias = true;

                let gx = *x + padding;
                let gy = *baseline_y + padding;

                if let Some(f) = active_font {
                    let mut skia_builder = SkiaOutlineBuilder(PathBuilder::new());
                    if f.outline_text(text, *size, *face, gx, gy, &mut skia_builder)
                        && let Some(path) = skia_builder.0.finish() {
                            pixmap.fill_path(&path, &paint, FillRule::Winding, xf, None);
                        }
                } else {
                    // Fallback vector bar when running headless with zero fonts installed
                    let w = (text.chars().count() as f32 * size * 0.5).max(size * 0.35);
                    if let Some(rect) = Rect::from_xywh(gx, gy - size * 0.65, w, size * 0.65) {
                        let stroke = Stroke {
                            width: (size * 0.06).max(1.0),
                            ..Stroke::default()
                        };
                        let mut pb = PathBuilder::new();
                        pb.push_rect(rect);
                        if let Some(path) = pb.finish() {
                            pixmap.stroke_path(&path, &paint, &stroke, xf, None);
                        }
                    }
                }
            }
            DrawItem::OutlineGlyph {
                x,
                baseline_y,
                glyph_id,
                size,
                fallback_text,
                color,
            } => {
                let col = color
                    .as_deref()
                    .map(|c| parse_color(c, default_fg))
                    .unwrap_or(default_fg);
                let mut paint = Paint::default();
                paint.set_color(col);
                paint.anti_alias = true;

                let gx = *x + padding;
                let gy = *baseline_y + padding;

                if let Some(f) = active_font {
                    let mut skia_builder = SkiaOutlineBuilder(PathBuilder::new());
                    if (f.outline_glyph_id(*glyph_id, *size, gx, gy, &mut skia_builder)
                        || f.outline_text(
                            fallback_text,
                            *size,
                            crate::metrics::FontFace::MathRoman,
                            gx,
                            gy,
                            &mut skia_builder,
                        ))
                        && let Some(path) = skia_builder.0.finish() {
                            pixmap.fill_path(&path, &paint, FillRule::Winding, xf, None);
                        }
                }
            }
            DrawItem::Circle { cx, cy, r, color } => {
                let col = color
                    .as_deref()
                    .map(|c| parse_color(c, default_fg))
                    .unwrap_or(default_fg);
                let mut paint = Paint::default();
                paint.set_color(col);
                paint.anti_alias = true;
                if let Some(path) = PathBuilder::from_circle(*cx + padding, *cy + padding, (*r).max(0.6)) {
                    pixmap.fill_path(&path, &paint, FillRule::Winding, xf, None);
                }
            }
            DrawItem::Rule { x, y, w, h, color } => {
                let col = color
                    .as_deref()
                    .map(|c| parse_color(c, default_fg))
                    .unwrap_or(default_fg);
                let mut paint = Paint::default();
                paint.set_color(col);
                paint.anti_alias = true;

                if let Some(rect) = Rect::from_xywh(*x + padding, *y + padding, (*w).max(0.5), (*h).max(0.5)) {
                    pixmap.fill_rect(rect, &paint, xf, None);
                }
            }
            DrawItem::Polyline {
                points,
                stroke_width,
                color,
            } => {
                if points.len() < 2 {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_color(c, default_fg))
                    .unwrap_or(default_fg);
                let mut paint = Paint::default();
                paint.set_color(col);
                paint.anti_alias = true;

                let mut pb = PathBuilder::new();
                pb.move_to(points[0].0 + padding, points[0].1 + padding);
                for &(px, py) in &points[1..] {
                    pb.line_to(px + padding, py + padding);
                }
                if let Some(path) = pb.finish() {
                    let stroke = Stroke {
                        width: (*stroke_width).max(1.0),
                        line_cap: LineCap::Round,
                        line_join: LineJoin::Round,
                        ..Stroke::default()
                    };
                    pixmap.stroke_path(&path, &paint, &stroke, xf, None);
                }
            }
            DrawItem::PlaceholderBox { x, y, w, h } => {
                let mut paint = Paint::default();
                paint.set_color(Color::from_rgba8(136, 136, 136, 200));
                paint.anti_alias = true;
                if let Some(rect) = Rect::from_xywh(*x + padding, *y + padding, (*w).max(1.0), (*h).max(1.0)) {
                    let mut pb = PathBuilder::new();
                    pb.push_rect(rect);
                    if let Some(path) = pb.finish() {
                        let stroke = Stroke {
                            width: 1.0,
                            ..Stroke::default()
                        };
                        pixmap.stroke_path(&path, &paint, &stroke, xf, None);
                    }
                }
            }
            DrawItem::SelectionRect { .. } | DrawItem::Caret { .. } => {}
        }
    }

    Ok(pixmap)
}

struct SkiaOutlineBuilder(PathBuilder);

impl OutlineBuilder for SkiaOutlineBuilder {
    fn move_to(&mut self, x: f32, y: f32) {
        self.0.move_to(x, y);
    }

    fn line_to(&mut self, x: f32, y: f32) {
        self.0.line_to(x, y);
    }

    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        self.0.quad_to(x1, y1, x, y);
    }

    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        self.0.cubic_to(x1, y1, x2, y2, x, y);
    }

    fn close(&mut self) {
        self.0.close();
    }
}

pub(crate) fn parse_color(spec: &str, fallback: Color) -> Color {
    let s = spec.trim();
    if let Some(hex) = s.strip_prefix('#').filter(|hex| hex.is_ascii()) {
        if hex.len() == 6 {
            if let (Ok(r), Ok(g), Ok(b)) = (
                u8::from_str_radix(&hex[0..2], 16),
                u8::from_str_radix(&hex[2..4], 16),
                u8::from_str_radix(&hex[4..6], 16),
            ) {
                return Color::from_rgba8(r, g, b, 255);
            }
        } else if hex.len() == 3
            && let (Ok(r), Ok(g), Ok(b)) = (
                u8::from_str_radix(&hex[0..1], 16),
                u8::from_str_radix(&hex[1..2], 16),
                u8::from_str_radix(&hex[2..3], 16),
            ) {
                return Color::from_rgba8(r * 17, g * 17, b * 17, 255);
            }
    }
    match s.to_lowercase().as_str() {
        "white" => Color::WHITE,
        "black" => Color::BLACK,
        "red" => Color::from_rgba8(239, 68, 68, 255),
        "blue" => Color::from_rgba8(59, 130, 246, 255),
        "green" => Color::from_rgba8(34, 197, 94, 255),
        "orange" => Color::from_rgba8(249, 115, 22, 255),
        "purple" | "violet" => Color::from_rgba8(168, 85, 247, 255),
        "teal" | "cyan" => Color::from_rgba8(20, 184, 166, 255),
        "gold" | "yellow" => Color::from_rgba8(234, 179, 8, 255),
        "gray" | "grey" => Color::from_rgba8(100, 116, 139, 255),
        _ => fallback,
    }
}

#[cfg(test)]
mod limit_tests {
    use super::*;

    #[test]
    fn a_wide_formula_is_scaled_down_instead_of_cut() {
        let list = rustmath_core::parse_latex(&"x+".repeat(200));
        let layout = crate::layout_math(&list, &crate::DefaultMetrics, 24.0, None, false);
        let pixmap = render_pixmap(&layout, None, "#000000", Some("#ffffff"), 8.0, 4.0).unwrap();
        assert!(layout.width * 4.0 > 8192.0 && pixmap.width() <= 8192);
        let ratio = pixmap.width() as f32 / pixmap.height() as f32;
        assert!((ratio / ((layout.width + 16.0) / (layout.total_height() + 16.0)) - 1.0).abs() < 0.05);
    }

    #[test]
    fn a_colour_with_multibyte_text_falls_back() {
        for spec in ["#aşbc", "#şşş", "#é1"] {
            assert_eq!(parse_color(spec, Color::BLACK), Color::BLACK);
        }
    }
}
