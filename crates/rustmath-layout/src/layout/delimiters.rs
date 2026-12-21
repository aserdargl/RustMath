use super::*;

/// Build an auto-sizing delimiter using OpenType `MATH` stretchy variants/assembly when available,
/// gracefully falling back to smooth vector geometry for backends without OpenType MATH outlines.
#[allow(clippy::too_many_arguments)]
pub(super) fn build_stretchy_delimiter<M: FontMetrics>(
    metrics: &M,
    kind: DelimiterKind,
    is_left: bool,
    x: f32,
    y_top: f32,
    h: f32,
    size: f32,
    color: Option<String>,
) -> (f32, Vec<DrawItem>) {
    let delim_str = if is_left {
        kind.left_char()
    } else {
        kind.right_char()
    };
    if let Some(ch) = delim_str.chars().next()
        && let Some(sg) = metrics.stretchy_vertical_glyph(ch, size, h) {
            // Vertically center the assembled/variant glyph inside [y_top, y_top + h]
            let dy_center = y_top + (h - sg.height) * 0.5;
            let items: Vec<DrawItem> = sg
                .parts
                .into_iter()
                .map(|p| DrawItem::OutlineGlyph {
                    x: x + p.dx,
                    baseline_y: dy_center + p.baseline_dy,
                    glyph_id: p.glyph_id,
                    size,
                    fallback_text: delim_str.to_string(),
                    color: color.clone(),
                })
                .collect();
            return (sg.width, items);
        }

    // Fallback: smooth vector geometry
    let w = (size * 0.36).max(8.5);
    let mut items = Vec::new();
    draw_stretchy_delimiter_fallback(&mut items, kind, is_left, x, y_top, w, h, size, color);
    (w, items)
}

/// Smooth Bezier-sampled horizontal brace points (fallback when OpenType MATH horizontal assembly is unavailable).
pub(super) fn smooth_horizontal_brace(x0: f32, w: f32, y_base: f32, dy: f32) -> Vec<(f32, f32)> {
    let mid_x = x0 + w * 0.5;
    let tip_y = y_base + dy;
    let mid_y = y_base + dy * 0.5;
    let r = (w * 0.10).min(dy.abs() * 0.9);
    let mut pts = Vec::with_capacity(21);
    // Left curve from (x0, y_base) to (x0 + r, mid_y)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((x0 + r * (1.0 - a.cos()), y_base + (mid_y - y_base) * a.sin()));
    }
    // Center-left curve from (mid_x - r, mid_y) to (mid_x, tip_y)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((mid_x - r * a.cos(), mid_y + (tip_y - mid_y) * (1.0 - (1.0 - a.sin()))));
    }
    // Center-right curve from (mid_x, tip_y) to (mid_x + r, mid_y)
    for i in 1..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((mid_x + r * a.sin(), tip_y + (mid_y - tip_y) * (1.0 - a.cos())));
    }
    // Right curve from (x0 + w - r, mid_y) to (x0 + w, y_base)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((x0 + w - r + r * a.sin(), mid_y + (y_base - mid_y) * (1.0 - a.cos())));
    }
    pts
}

/// Draw smooth auto-sizing vector mathematical delimiters matching arbitrary height `h`.
#[allow(clippy::too_many_arguments)]
pub(super) fn draw_stretchy_delimiter_fallback(
    items: &mut Vec<DrawItem>,
    kind: DelimiterKind,
    is_left: bool,
    x: f32,
    y_top: f32,
    w: f32,
    h: f32,
    size: f32,
    color: Option<String>,
) {
    let sw = (size * 0.055).max(1.3);
    let y_bot = y_top + h;
    let y_mid = y_top + h * 0.5;

    match kind {
        DelimiterKind::Paren => {
            let steps = 20usize;
            let pts: Vec<(f32, f32)> = (0..=steps)
                .map(|i| {
                    let t = i as f32 / steps as f32;
                    let py = y_top + t * h;
                    let u = 2.0 * t - 1.0;
                    let curve = (1.0 - u * u).max(0.0).sqrt();
                    let px = if is_left {
                        x + w * 0.85 - curve * (w * 0.58)
                    } else {
                        x + w * 0.15 + curve * (w * 0.58)
                    };
                    (px, py)
                })
                .collect();
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Bracket => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25 + hook, y_top),
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                    (x + w * 0.25 + hook, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75 - hook, y_top),
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                    (x + w * 0.75 - hook, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Brace => {
            // Smooth 20-point calligraphic brace curve
            let dir = if is_left { -1.0_f32 } else { 1.0_f32 };
            let stem_x = x + w * 0.50;
            let tip_dx = w * 0.34 * dir;
            let end_dx = -w * 0.34 * dir;
            let r = (h * 0.08).min(w * 0.85);
            let mut pts = Vec::with_capacity(20);

            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + end_dx * a.cos(), y_top + r * (1.0 - a.cos())));
            }
            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + tip_dx * (1.0 - a.cos()), y_mid - r * a.cos()));
            }
            for i in 1..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + tip_dx * a.cos(), y_mid + r * a.sin()));
            }
            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + end_dx * (1.0 - a.cos()), y_bot - r * a.cos()));
            }
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Abs => {
            let px = x + w * 0.5;
            items.push(DrawItem::Polyline {
                points: vec![(px, y_top), (px, y_bot)],
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Norm => {
            let dx = (w * 0.18).max(2.0);
            items.push(DrawItem::Polyline {
                points: vec![(x + w * 0.5 - dx, y_top), (x + w * 0.5 - dx, y_bot)],
                stroke_width: sw,
                color: color.clone(),
            });
            items.push(DrawItem::Polyline {
                points: vec![(x + w * 0.5 + dx, y_top), (x + w * 0.5 + dx, y_bot)],
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Angle => {
            let pts = if is_left {
                vec![(x + w * 0.82, y_top), (x + w * 0.18, y_mid), (x + w * 0.82, y_bot)]
            } else {
                vec![(x + w * 0.18, y_top), (x + w * 0.82, y_mid), (x + w * 0.18, y_bot)]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Floor => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                    (x + w * 0.25 + hook, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                    (x + w * 0.75 - hook, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Ceil => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25 + hook, y_top),
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75 - hook, y_top),
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
    }
}
