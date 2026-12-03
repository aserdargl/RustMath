use std::path::Path;
use std::sync::Arc;

use egui::{Color32, CornerRadius, FontData, FontDefinitions, FontFamily, Pos2, Rect, Response, Sense, Stroke, Ui, Vec2};

/// Datenburg warm parchment & dark studio color tokens.
#[derive(Clone, Copy)]
pub struct SheetPalette {
    pub dark: bool,
    pub shell_bg: Color32,
    pub panel_bg: Color32,
    pub grid_bg: Color32,
    pub header_bg: Color32,
    pub header_active_bg: Color32,
    pub grid_line: Color32,
    pub border: Color32,
    pub text: Color32,
    pub text_muted: Color32,
    pub accent: Color32,
    pub selection_fill: Color32,
    pub selection_stroke: Color32,
    pub green: Color32,
    pub blue: Color32,
    #[allow(dead_code)]
    pub amber: Color32,
    pub red: Color32,
    pub btn_top: Color32,
    pub btn_bottom: Color32,
    pub btn_hover: Color32,
}

impl SheetPalette {
    pub fn from_dark(dark: bool) -> Self {
        if dark {
            Self {
                dark: true,
                shell_bg: Color32::from_rgb(26, 26, 28),
                panel_bg: Color32::from_rgb(34, 34, 38),
                grid_bg: Color32::from_rgb(22, 23, 26),
                header_bg: Color32::from_rgb(42, 43, 48),
                header_active_bg: Color32::from_rgb(54, 72, 98),
                grid_line: Color32::from_rgb(56, 58, 66),
                border: Color32::from_rgb(76, 78, 88),
                text: Color32::from_rgb(240, 240, 242),
                text_muted: Color32::from_rgb(162, 166, 176),
                accent: Color32::from_rgb(245, 158, 11),
                selection_fill: Color32::from_rgba_unmultiplied(59, 130, 246, 52),
                selection_stroke: Color32::from_rgb(96, 165, 250),
                green: Color32::from_rgb(34, 154, 84),
                blue: Color32::from_rgb(59, 130, 246),
                amber: Color32::from_rgb(245, 158, 11),
                red: Color32::from_rgb(239, 68, 68),
                btn_top: Color32::from_rgb(52, 54, 60),
                btn_bottom: Color32::from_rgb(42, 44, 49),
                btn_hover: Color32::from_rgb(66, 70, 80),
            }
        } else {
            // Authentic Datenburg warm parchment aesthetic (#FFF7E3 / #F5F3EE)
            Self {
                dark: false,
                shell_bg: Color32::from_rgb(255, 247, 227),      // #FFF7E3
                panel_bg: Color32::from_rgb(246, 243, 236),      // #F6F3EC
                grid_bg: Color32::from_rgb(255, 255, 255),       // Crisp white sheet
                header_bg: Color32::from_rgb(239, 235, 225),     // Warm header stone
                header_active_bg: Color32::from_rgb(214, 232, 248),
                grid_line: Color32::from_rgb(218, 214, 205),
                border: Color32::from_rgb(180, 174, 164),
                text: Color32::from_rgb(38, 35, 33),
                text_muted: Color32::from_rgb(104, 98, 92),
                accent: Color32::from_rgb(180, 83, 9),           // Warm Datenburg amber
                selection_fill: Color32::from_rgba_unmultiplied(36, 120, 200, 38),
                selection_stroke: Color32::from_rgb(33, 115, 70), // Classic Excel-meets-Datenburg green
                green: Color32::from_rgb(33, 136, 73),           // #218849
                blue: Color32::from_rgb(36, 120, 200),           // #2478C8
                amber: Color32::from_rgb(180, 83, 9),
                red: Color32::from_rgb(200, 44, 44),
                btn_top: Color32::from_rgb(255, 255, 255),
                btn_bottom: Color32::from_rgb(236, 232, 224),
                btn_hover: Color32::from_rgb(255, 249, 225),
            }
        }
    }

    pub fn apply_visuals(&self, ctx: &egui::Context) {
        let mut visuals = if self.dark {
            egui::Visuals::dark()
        } else {
            egui::Visuals::light()
        };
        visuals.panel_fill = self.panel_bg;
        visuals.window_fill = self.panel_bg;
        visuals.extreme_bg_color = self.grid_bg;
        visuals.widgets.noninteractive.bg_fill = self.panel_bg;
        visuals.widgets.noninteractive.fg_stroke = Stroke::new(1.0, self.text);
        visuals.widgets.inactive.bg_fill = self.btn_bottom;
        visuals.widgets.inactive.weak_bg_fill = self.btn_bottom;
        visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, self.border);
        visuals.widgets.hovered.bg_fill = self.btn_hover;
        visuals.widgets.hovered.bg_stroke = Stroke::new(1.0, self.accent);
        visuals.widgets.active.bg_fill = self.header_active_bg;
        visuals.selection.bg_fill = self.selection_fill;
        visuals.selection.stroke = Stroke::new(1.2, self.selection_stroke);
        ctx.set_visuals(visuals);
    }
}

/// Configure Segoe UI + Segoe UI Symbol + Cambria so Turkish & math/chart glyphs render cleanly.
pub fn configure_fonts(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();
    let candidates: &[(&str, &[&str])] = &[
        (
            "segoe_ui",
            &[
                r"C:\Windows\Fonts\segoeui.ttf",
                r"C:\Windows\Fonts\arial.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            ],
        ),
        (
            "segoe_sym",
            &[
                r"C:\Windows\Fonts\seguisym.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            ],
        ),
        (
            "consolas",
            &[
                r"C:\Windows\Fonts\consola.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
            ],
        ),
    ];

    let mut loaded = Vec::new();
    for (name, paths) in candidates {
        for p in *paths {
            if Path::new(p).exists() {
                if let Ok(bytes) = std::fs::read(p) {
                    fonts
                        .font_data
                        .insert((*name).to_string(), Arc::new(FontData::from_owned(bytes)));
                    loaded.push(*name);
                    break;
                }
            }
        }
    }

    if loaded.contains(&"segoe_ui") {
        fonts
            .families
            .entry(FontFamily::Proportional)
            .or_default()
            .insert(0, "segoe_ui".into());
    }
    if loaded.contains(&"segoe_sym") {
        fonts
            .families
            .entry(FontFamily::Proportional)
            .or_default()
            .push("segoe_sym".into());
        fonts
            .families
            .entry(FontFamily::Monospace)
            .or_default()
            .push("segoe_sym".into());
    }
    if loaded.contains(&"consolas") {
        fonts
            .families
            .entry(FontFamily::Monospace)
            .or_default()
            .insert(0, "consolas".into());
    }

    ctx.set_fonts(fonts);
}

/// Crisp Datenburg-style raised pill button.
pub fn pill_button(
    ui: &mut Ui,
    pal: &SheetPalette,
    label: &str,
    active: bool,
    accent_bg: Option<Color32>,
) -> Response {
    let font = egui::FontId::proportional(12.5);
    let galley = ui.painter().layout_no_wrap(label.into(), font, pal.text);
    let desired = Vec2::new(galley.size().x + 18.0, 26.0);
    let (rect, resp) = ui.allocate_exact_size(desired, Sense::click());
    if ui.is_rect_visible(rect) {
        let p = ui.painter();
        let (fill, border, fg) = if let Some(abg) = accent_bg {
            let f = if resp.hovered() {
                Color32::from_rgb(
                    abg.r().saturating_add(16),
                    abg.g().saturating_add(16),
                    abg.b().saturating_add(16),
                )
            } else {
                abg
            };
            (f, abg, Color32::WHITE)
        } else if active {
            (pal.header_active_bg, pal.blue, pal.text)
        } else if resp.hovered() {
            (pal.btn_hover, pal.accent, pal.text)
        } else {
            (pal.btn_top, pal.border, pal.text)
        };
        p.rect_filled(rect, CornerRadius::same(4), fill);
        if accent_bg.is_none() && !active && !resp.hovered() {
            let bottom = Rect::from_min_max(
                Pos2::new(rect.min.x, rect.center().y),
                rect.max,
            );
            p.rect_filled(bottom, CornerRadius { nw: 0, ne: 0, sw: 4, se: 4 }, pal.btn_bottom);
        }
        p.rect_stroke(rect, CornerRadius::same(4), Stroke::new(1.0, border), egui::StrokeKind::Inside);
        p.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            label,
            egui::FontId::proportional(12.5),
            fg,
        );
    }
    resp
}
