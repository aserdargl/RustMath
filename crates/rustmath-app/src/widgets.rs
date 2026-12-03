use egui::{
    Align2, Color32, CornerRadius, FontFamily, FontId, Pos2, Rect, Response, Sense, Stroke, Ui,
    Vec2,
};
use rustmath_core::parse_latex;
use rustmath_layout::{layout_math, DrawItem, FontFace};

use crate::canvas::EguiMetrics;

/// Cohesive Datenburg Definitions-inspired paper & dark UI palette for tactile equation tiles,
/// collapsible Math Tools sections, green parameter pills, and visual gallery cards.
#[derive(Clone, Copy)]
pub struct StudioPalette {
    pub shell_bg: Color32,
    pub panel_border: Color32,
    pub divider: Color32,
    pub btn_top: Color32,
    pub btn_bottom: Color32,
    pub btn_hover_top: Color32,
    pub btn_hover_bottom: Color32,
    pub btn_active_bg: Color32,
    pub btn_border: Color32,
    pub btn_hover_border: Color32,
    pub accent: Color32,
    pub green_top: Color32,
    pub green_bottom: Color32,
    pub green_border: Color32,
    pub blue_top: Color32,
    pub blue_bottom: Color32,
    pub blue_border: Color32,
    pub fg: Color32,
    pub fg_muted: Color32,
    pub placeholder: Color32,
}

impl StudioPalette {
    pub fn from_dark_mode(dark: bool) -> Self {
        if dark {
            Self {
                shell_bg: Color32::from_rgb(28, 27, 26),
                panel_border: Color32::from_rgb(68, 64, 60),
                divider: Color32::from_rgb(68, 64, 60),
                btn_top: Color32::from_rgb(48, 46, 44),
                btn_bottom: Color32::from_rgb(38, 36, 34),
                btn_hover_top: Color32::from_rgb(76, 56, 26),
                btn_hover_bottom: Color32::from_rgb(58, 42, 18),
                btn_active_bg: Color32::from_rgb(92, 62, 20),
                btn_border: Color32::from_rgb(87, 83, 78),
                btn_hover_border: Color32::from_rgb(245, 158, 11),
                accent: Color32::from_rgb(251, 191, 36),
                green_top: Color32::from_rgb(33, 136, 73),
                green_bottom: Color32::from_rgb(22, 101, 52),
                green_border: Color32::from_rgb(21, 128, 61),
                blue_top: Color32::from_rgb(59, 130, 246),
                blue_bottom: Color32::from_rgb(37, 99, 235),
                blue_border: Color32::from_rgb(29, 78, 216),
                fg: Color32::from_rgb(245, 245, 244),
                fg_muted: Color32::from_rgb(168, 162, 158),
                placeholder: Color32::from_rgb(245, 158, 11),
            }
        } else {
            // Authentic Datenburg Definitions warm parchment paper surface (`sheet_input.css`)
            Self {
                shell_bg: Color32::from_rgb(245, 243, 238),       // #f5f3ee
                panel_border: Color32::from_rgb(184, 178, 168),   // #b8b2a8
                divider: Color32::from_rgb(203, 213, 225),        // #cbd5e1
                btn_top: Color32::from_rgb(255, 255, 255),        // #ffffff
                btn_bottom: Color32::from_rgb(231, 229, 228),     // #e7e5e4
                btn_hover_top: Color32::from_rgb(255, 251, 235),  // #fffbeb
                btn_hover_bottom: Color32::from_rgb(253, 230, 138), // #fde68a
                btn_active_bg: Color32::from_rgb(253, 230, 138),  // #fde68a
                btn_border: Color32::from_rgb(168, 162, 158),     // #a8a29e
                btn_hover_border: Color32::from_rgb(180, 83, 9),  // #b45309
                accent: Color32::from_rgb(180, 83, 9),            // #b45309
                green_top: Color32::from_rgb(33, 136, 73),        // #218849
                green_bottom: Color32::from_rgb(22, 101, 52),     // #166534
                green_border: Color32::from_rgb(20, 83, 45),      // #14532d
                blue_top: Color32::from_rgb(59, 130, 246),
                blue_bottom: Color32::from_rgb(37, 99, 235),
                blue_border: Color32::from_rgb(29, 78, 216),
                fg: Color32::from_rgb(41, 37, 36),                // #292524
                fg_muted: Color32::from_rgb(87, 83, 78),          // #57534e
                placeholder: Color32::from_rgb(180, 83, 9),       // #b45309
            }
        }
    }
}

/// Paint a crisp tactile vertical two-tone button surface matching Datenburg Definitions `sheet_input.css`.
fn paint_tactile_box(
    painter: &egui::Painter,
    rect: Rect,
    radius: u8,
    top: Color32,
    bottom: Color32,
    border: Color32,
    stroke_w: f32,
) {
    // Subtle 1px drop shadow beneath the keycap
    let shadow_rect = rect.translate(Vec2::new(0.0, 1.0));
    painter.rect_filled(
        shadow_rect,
        CornerRadius::same(radius),
        Color32::from_rgba_unmultiplied(15, 23, 42, 24),
    );

    // Top-half / bottom-half tactile bevel fill
    painter.rect_filled(rect, CornerRadius::same(radius), bottom);
    let top_half = Rect::from_min_max(
        rect.min,
        Pos2::new(rect.max.x, rect.min.y + rect.height() * 0.52),
    );
    painter.rect_filled(
        top_half,
        CornerRadius {
            nw: radius,
            ne: radius,
            sw: 0,
            se: 0,
        },
        top,
    );

    // Outer crisp stone/amber border
    painter.rect_stroke(
        rect,
        CornerRadius::same(radius),
        Stroke::new(stroke_w, border),
        egui::StrokeKind::Inside,
    );
}

/// Tactile compact control button for the Definitions control strip (`A−`, `A+`, `x₂`, `x²`, `xᵢⁿ`, `⤢`, `Temizle`, `Geri Al`).
pub fn definitions_control_btn(
    ui: &mut Ui,
    label: &str,
    tooltip: &str,
    size: Vec2,
    enabled: bool,
    pal: &StudioPalette,
) -> Response {
    let sense = if enabled {
        Sense::click()
    } else {
        Sense::hover()
    };
    let (rect, resp) = ui.allocate_exact_size(size, sense);

    if ui.is_rect_visible(rect) {
        let hovered = enabled && resp.hovered();
        let down = enabled && resp.is_pointer_button_down_on();
        let (top, bottom, border, text_col) = if !enabled {
            (
                pal.shell_bg,
                pal.shell_bg,
                pal.panel_border,
                pal.fg_muted.linear_multiply(0.55),
            )
        } else if down {
            (
                pal.btn_active_bg,
                pal.btn_active_bg,
                pal.btn_hover_border,
                pal.fg,
            )
        } else if hovered {
            (
                pal.btn_hover_top,
                pal.btn_hover_bottom,
                pal.btn_hover_border,
                pal.fg,
            )
        } else {
            (pal.btn_top, pal.btn_bottom, pal.btn_border, pal.fg)
        };

        paint_tactile_box(
            ui.painter(),
            rect,
            3,
            top,
            bottom,
            border,
            if hovered { 1.25 } else { 1.0 },
        );
        ui.painter().text(
            rect.center(),
            Align2::CENTER_CENTER,
            label,
            FontId::proportional(11.5),
            text_col,
        );
    }

    if tooltip.is_empty() {
        resp
    } else {
        resp.on_hover_text(tooltip)
    }
}

/// Primary accent button (blue `Uygula` / `Kopyala` or emerald green `+ Değişken ▾`).
pub fn definitions_accent_btn(
    ui: &mut Ui,
    label: &str,
    tooltip: &str,
    green: bool,
    min_w: f32,
    height: f32,
    pal: &StudioPalette,
) -> Response {
    let font = FontId::proportional(11.5);
    let galley = ui
        .painter()
        .layout_no_wrap(label.to_string(), font.clone(), Color32::WHITE);
    let desired = Vec2::new((galley.size().x + 16.0).max(min_w), height);
    let (rect, resp) = ui.allocate_exact_size(desired, Sense::click());

    if ui.is_rect_visible(rect) {
        let hovered = resp.hovered();
        let down = resp.is_pointer_button_down_on();
        let (mut top, mut bottom, border) = if green {
            (pal.green_top, pal.green_bottom, pal.green_border)
        } else {
            (pal.blue_top, pal.blue_bottom, pal.blue_border)
        };
        if down {
            top = bottom;
        } else if hovered {
            top = top.linear_multiply(1.08);
            bottom = bottom.linear_multiply(1.08);
        }
        paint_tactile_box(ui.painter(), rect, 4, top, bottom, border, 1.0);
        ui.painter()
            .text(rect.center(), Align2::CENTER_CENTER, label, font, Color32::WHITE);
    }

    if tooltip.is_empty() {
        resp
    } else {
        resp.on_hover_text(tooltip)
    }
}

/// Collapsible category header for the Definitions "Math Tools" accordion:
/// `[Category Name] ────────────────────────── [▾]`
pub fn definitions_category_header(
    ui: &mut Ui,
    title: &str,
    open: &mut bool,
    pal: &StudioPalette,
) -> Response {
    let desired = Vec2::new(ui.available_width().max(120.0), 22.0);
    let (rect, resp) = ui.allocate_exact_size(desired, Sense::click());
    if resp.clicked() {
        *open = !*open;
    }

    if ui.is_rect_visible(rect) {
        let hovered = resp.hovered();
        let p = ui.painter();
        let font = FontId::proportional(11.5);
        let text_col = if hovered { pal.accent } else { pal.fg };
        let galley = p.layout_no_wrap(title.to_string(), font.clone(), text_col);
        let text_w = galley.size().x;

        // Title on left
        p.text(
            Pos2::new(rect.left() + 2.0, rect.center().y),
            Align2::LEFT_CENTER,
            title,
            font,
            text_col,
        );

        // Horizontal hairline stretching from title to chevron (exact `sheet_input.css` `.sheet-math-tools-summary::after`)
        let line_x0 = rect.left() + text_w + 10.0;
        let line_x1 = rect.right() - 18.0;
        if line_x1 > line_x0 + 8.0 {
            p.line_segment(
                [
                    Pos2::new(line_x0, rect.center().y),
                    Pos2::new(line_x1, rect.center().y),
                ],
                Stroke::new(1.0, if hovered { pal.btn_hover_border } else { pal.divider }),
            );
        }

        // Chevron on right
        p.text(
            Pos2::new(rect.right() - 4.0, rect.center().y),
            Align2::RIGHT_CENTER,
            if *open { "▾" } else { "▸" },
            FontId::proportional(11.5),
            if hovered { pal.accent } else { pal.fg_muted },
        );
    }

    resp
}

/// Authentic Datenburg Definitions 60×40px tactile math tool tile rendering a real 2D miniature equation.
pub fn definitions_tool_tile(
    ui: &mut Ui,
    preview_latex: &str,
    tooltip: &str,
    tile_size: Vec2,
    math_font_size: f32,
    pal: &StudioPalette,
) -> Response {
    let (rect, resp) = ui.allocate_exact_size(tile_size, Sense::click());

    if ui.is_rect_visible(rect) {
        let hovered = resp.hovered();
        let down = resp.is_pointer_button_down_on();
        let (top, bottom, border) = if down {
            (pal.btn_active_bg, pal.btn_active_bg, pal.btn_hover_border)
        } else if hovered {
            (pal.btn_hover_top, pal.btn_hover_bottom, pal.btn_hover_border)
        } else {
            (pal.btn_top, pal.btn_bottom, pal.btn_border)
        };
        paint_tactile_box(
            ui.painter(),
            rect,
            3,
            top,
            bottom,
            border,
            if hovered { 1.3 } else { 1.0 },
        );

        paint_mini_latex(
            ui.painter(),
            rect.shrink2(Vec2::new(4.5, 3.0)),
            preview_latex,
            math_font_size,
            pal.fg,
            pal.placeholder,
        );
    }

    if tooltip.is_empty() {
        resp
    } else {
        resp.on_hover_text(tooltip)
    }
}

/// Visual gallery card with a 2D miniature equation preview on top and crisp title + badge below.
/// Ideal for Piecewise / Heaviside dropdown galleries.
pub fn math_gallery_card(
    ui: &mut Ui,
    title: &str,
    subtitle: &str,
    preview_latex: &str,
    card_size: Vec2,
    math_font_size: f32,
    pal: &StudioPalette,
) -> Response {
    let (rect, resp) = ui.allocate_exact_size(card_size, Sense::click());

    if ui.is_rect_visible(rect) {
        let hovered = resp.hovered();
        let down = resp.is_pointer_button_down_on();
        let (top, bottom, border) = if down {
            (pal.btn_active_bg, pal.btn_active_bg, pal.btn_hover_border)
        } else if hovered {
            (pal.btn_hover_top, pal.btn_hover_bottom, pal.btn_hover_border)
        } else {
            (pal.btn_top, pal.btn_bottom, pal.btn_border)
        };

        let p = ui.painter();
        paint_tactile_box(
            p,
            rect,
            5,
            top,
            bottom,
            border,
            if hovered { 1.4 } else { 1.0 },
        );

        let footer_h = 26.0;
        let preview_rect = Rect::from_min_max(
            Pos2::new(rect.left() + 6.0, rect.top() + 5.0),
            Pos2::new(rect.right() - 6.0, rect.bottom() - footer_h),
        );
        paint_mini_latex(
            p,
            preview_rect,
            preview_latex,
            math_font_size,
            pal.fg,
            pal.placeholder,
        );

        let div_y = rect.bottom() - footer_h;
        p.line_segment(
            [
                Pos2::new(rect.left() + 8.0, div_y),
                Pos2::new(rect.right() - 8.0, div_y),
            ],
            Stroke::new(0.8, pal.divider),
        );

        p.text(
            Pos2::new(rect.left() + 9.0, div_y + 4.0),
            Align2::LEFT_TOP,
            title,
            FontId::proportional(11.5),
            if hovered { pal.accent } else { pal.fg },
        );
        if !subtitle.is_empty() {
            p.text(
                Pos2::new(rect.right() - 9.0, div_y + 5.0),
                Align2::RIGHT_TOP,
                subtitle,
                FontId::proportional(10.0),
                pal.fg_muted,
            );
        }
    }

    resp
}

/// Paint a centered, auto-fitted miniature 2D LaTeX expression directly onto `painter` inside `bounds`.
pub fn paint_mini_latex(
    painter: &egui::Painter,
    bounds: Rect,
    latex: &str,
    base_font_size: f32,
    fg: Color32,
    placeholder_col: Color32,
) {
    let ast = parse_latex(latex);
    let metrics = EguiMetrics::new(painter);
    let mut size = base_font_size;
    let mut layout = layout_math(&ast, &metrics, size, None, true);

    let max_w = bounds.width().max(12.0);
    let max_h = bounds.height().max(12.0);
    let scale_x = if layout.width > max_w {
        max_w / layout.width
    } else {
        1.0
    };
    let scale_y = if layout.total_height() > max_h {
        max_h / layout.total_height()
    } else {
        1.0
    };
    let fit = scale_x.min(scale_y);
    if fit < 0.96 {
        size = (size * fit * 0.95).clamp(7.5, base_font_size);
        layout = layout_math(&ast, &metrics, size, None, true);
    }

    let ox = bounds.center().x - layout.width * 0.5;
    let oy = bounds.center().y - layout.total_height() * 0.5;

    let clip_painter = painter.with_clip_rect(bounds);
    for item in &layout.items {
        match item {
            DrawItem::Glyph {
                x,
                baseline_y,
                text,
                size,
                face,
                ..
            } => {
                let font = match face {
                    FontFace::Text => FontId::new(*size, FontFamily::Proportional),
                    _ => FontId::new(*size, FontFamily::Name("math".into())),
                };
                let pos = Pos2::new(ox + *x, oy + *baseline_y - *size * 0.78);
                clip_painter.text(pos, Align2::LEFT_TOP, text, font, fg);
            }
            DrawItem::Circle { cx, cy, r, .. } => {
                clip_painter.circle_filled(Pos2::new(ox + *cx, oy + *cy), (*r).max(1.0), fg);
            }
            DrawItem::OutlineGlyph {
                x,
                baseline_y,
                size,
                fallback_text,
                ..
            } => {
                let font = FontId::new(*size, FontFamily::Name("math".into()));
                let pos = Pos2::new(ox + *x, oy + *baseline_y - *size * 0.78);
                clip_painter.text(pos, Align2::LEFT_TOP, fallback_text, font, fg);
            }
            DrawItem::Rule { x, y, w, h, .. } => {
                let r = Rect::from_min_size(Pos2::new(ox + *x, oy + *y), Vec2::new(*w, (*h).max(1.0)));
                clip_painter.rect_filled(r, CornerRadius::ZERO, fg);
            }
            DrawItem::Polyline {
                points,
                stroke_width,
                ..
            } => {
                if points.len() >= 2 {
                    let pts: Vec<Pos2> = points
                        .iter()
                        .map(|(px, py)| Pos2::new(ox + *px, oy + *py))
                        .collect();
                    clip_painter.add(egui::Shape::line(
                        pts,
                        Stroke::new((*stroke_width).max(1.0), fg),
                    ));
                }
            }
            DrawItem::PlaceholderBox { x, y, w, h } => {
                let r = Rect::from_min_size(Pos2::new(ox + *x, oy + *y), Vec2::new(*w, *h));
                clip_painter.rect(
                    r,
                    CornerRadius::same(2),
                    Color32::from_rgba_unmultiplied(
                        placeholder_col.r(),
                        placeholder_col.g(),
                        placeholder_col.b(),
                        28,
                    ),
                    Stroke::new(0.9, placeholder_col),
                    egui::StrokeKind::Inside,
                );
            }
            DrawItem::SelectionRect { .. } | DrawItem::Caret { .. } => {}
        }
    }
}
