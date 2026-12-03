use egui::{
    Align2, Color32, ColorImage, CornerRadius, Event, FontFamily, FontId, Id, Key, Painter, Pos2,
    Rect, Sense, Stroke, TextureHandle, TextureOptions, Ui, Vec2,
};
use rustmath_core::{to_latex, MathEditor};
use rustmath_layout::{
    layout_math, render_rgba, DrawItem, FontFace, FontMetrics, MathConstants, OpenTypeMathFont,
};

#[derive(Clone)]
struct CachedOpenTypeCanvas {
    key: (String, i32, [u8; 3], i32),
    texture: TextureHandle,
    logical_size: Vec2,
    pad: f32,
}

/// Exact egui-backed font metrics combined with real OpenType `MATH` table constants
/// so cursor, selection, and hit-testing align pixel-for-pixel with publication proportions.
pub struct EguiMetrics<'a> {
    painter: &'a Painter,
    math_constants: MathConstants,
}

impl<'a> EguiMetrics<'a> {
    pub fn new(painter: &'a Painter) -> Self {
        let math_constants = OpenTypeMathFont::load_system_math_font()
            .map(|f| f.math_constants())
            .unwrap_or_default();
        Self {
            painter,
            math_constants,
        }
    }

    pub fn font_id(size: f32, face: FontFace) -> FontId {
        match face {
            FontFace::Text => FontId::new(size, FontFamily::Proportional),
            _ => FontId::new(size, FontFamily::Name("math".into())),
        }
    }
}

impl<'a> FontMetrics for EguiMetrics<'a> {
    fn measure_text(&self, text: &str, size: f32, face: FontFace) -> (f32, f32, f32) {
        let font = Self::font_id(size, face);
        let galley = self
            .painter
            .layout_no_wrap(text.to_string(), font, Color32::WHITE);
        let w = galley.size().x.max(size * 0.22);
        let h = galley.size().y.max(size);
        let ascent = h * 0.78;
        let descent = h * 0.22;
        (w, ascent, descent)
    }

    fn math_constants(&self) -> MathConstants {
        self.math_constants
    }
}

pub struct CanvasTheme {
    pub bg: Color32,
    pub active_border: Color32,
    pub inactive_border: Color32,
    pub fg: Color32,
    pub caret: Color32,
    pub selection: Color32,
    pub placeholder: Color32,
    pub command_bg: Color32,
    pub command_border: Color32,
    pub command_highlight: Color32,
}

impl CanvasTheme {
    pub fn from_dark_mode(dark: bool) -> Self {
        if dark {
            Self {
                bg: Color32::from_rgb(26, 28, 34),
                active_border: Color32::from_rgb(245, 158, 11),
                inactive_border: Color32::from_rgb(68, 64, 60),
                fg: Color32::from_rgb(245, 245, 244),
                caret: Color32::from_rgb(251, 191, 36),
                selection: Color32::from_rgba_unmultiplied(245, 158, 11, 70),
                placeholder: Color32::from_rgb(148, 142, 136),
                command_bg: Color32::from_rgb(38, 36, 34),
                command_border: Color32::from_rgb(245, 158, 11),
                command_highlight: Color32::from_rgb(92, 62, 20),
            }
        } else {
            // Authentic Datenburg Definitions paper equation surface
            Self {
                bg: Color32::from_rgb(255, 255, 255),
                active_border: Color32::from_rgb(180, 83, 9),   // #b45309 warm amber focus
                inactive_border: Color32::from_rgb(184, 178, 168), // #b8b2a8 warm stone
                fg: Color32::from_rgb(41, 37, 36),              // #292524 warm ink
                caret: Color32::from_rgb(180, 83, 9),
                selection: Color32::from_rgba_unmultiplied(217, 119, 6, 52),
                placeholder: Color32::from_rgb(120, 113, 108),  // #78716c
                command_bg: Color32::from_rgb(255, 251, 235),   // #fffbeb
                command_border: Color32::from_rgb(180, 83, 9),
                command_highlight: Color32::from_rgb(253, 230, 138), // #fde68a
            }
        }
    }
}

fn parse_named_color(name: &str, fallback: Color32) -> Color32 {
    match name.trim().to_lowercase().as_str() {
        "red" => Color32::from_rgb(239, 68, 68),
        "blue" => Color32::from_rgb(59, 130, 246),
        "green" => Color32::from_rgb(34, 197, 94),
        "orange" => Color32::from_rgb(249, 115, 22),
        "purple" | "violet" => Color32::from_rgb(168, 85, 247),
        "teal" | "cyan" => Color32::from_rgb(20, 184, 166),
        "gold" | "yellow" => Color32::from_rgb(234, 179, 8),
        "gray" | "grey" => Color32::GRAY,
        _ => fallback,
    }
}

#[allow(dead_code)]
pub struct CanvasInteraction {
    pub clicked: bool,
    pub modified: bool,
    pub quick_copy_requested: bool,
}

/// Render an interactive WYSIWYG math editor cell and handle keyboard + mouse input when active.
#[allow(clippy::too_many_arguments)]
pub fn show_math_canvas(
    ui: &mut Ui,
    id_salt: &str,
    editor: &mut MathEditor,
    font_size: f32,
    is_active: bool,
    capture_keyboard: bool,
    theme: &CanvasTheme,
    min_height: f32,
) -> CanvasInteraction {
    let mut modified = false;
    let mut quick_copy_requested = false;
    let mut visual_vertical_dir: Option<bool> = None;

    // Handle keyboard events when active and no text input (like raw LaTeX box) owns focus
    if is_active && capture_keyboard {
        let events: Vec<Event> = ui.input(|i| i.events.clone());
        for ev in events {
            match ev {
                Event::Text(text) => {
                    for c in text.chars() {
                        if !c.is_control() {
                            editor.insert_char(c);
                            modified = true;
                        }
                    }
                }
                Event::Paste(text) => {
                    editor.paste_latex(&text);
                    modified = true;
                }
                Event::Copy => {
                    let latex = editor.copy_latex();
                    ui.ctx().copy_text(latex);
                }
                Event::Cut => {
                    let latex = editor.cut_latex();
                    ui.ctx().copy_text(latex);
                    modified = true;
                }
                Event::Key {
                    key,
                    pressed: true,
                    modifiers,
                    ..
                } => {
                    if modifiers.command {
                        match key {
                            Key::Z if modifiers.shift => {
                                modified |= editor.redo();
                            }
                            Key::Z => {
                                modified |= editor.undo();
                            }
                            Key::Y => {
                                modified |= editor.redo();
                            }
                            Key::A => {
                                editor.select_all();
                            }
                            Key::Enter => {
                                quick_copy_requested = true;
                            }
                            _ => {}
                        }
                    } else {
                        match key {
                            Key::Backspace => {
                                editor.backspace();
                                modified = true;
                            }
                            Key::Delete => {
                                editor.delete_forward();
                                modified = true;
                            }
                            Key::ArrowLeft => editor.move_left(modifiers.shift),
                            Key::ArrowRight => editor.move_right(modifiers.shift),
                            Key::ArrowUp => visual_vertical_dir = Some(true),
                            Key::ArrowDown => visual_vertical_dir = Some(false),
                            Key::Home => editor.move_home(modifiers.shift),
                            Key::End => editor.move_end(modifiers.shift),
                            Key::Tab => {
                                editor.tab_next(modifiers.shift);
                            }
                            Key::Enter => {
                                if editor.is_in_command_mode() {
                                    modified |= editor.commit_command_mode();
                                } else if editor.is_inside_matrix() {
                                    modified |= editor.matrix_add_row();
                                }
                            }
                            Key::Escape => {
                                editor.cancel_command_mode();
                            }
                            _ => {}
                        }
                    }
                }
                _ => {}
            }
        }
    }

    // Measure & layout equation with real OpenType MATH font when available (pixel-identical to SVG/PNG/PDF),
    // falling back to egui font metrics when headless.
    let ot_font = OpenTypeMathFont::from_embedded_or_system();
    let sel_ref = if is_active {
        Some(&editor.selection)
    } else {
        None
    };
    let mut layout = if let Some(ref f) = ot_font {
        layout_math(&editor.root, f, font_size, sel_ref, true)
    } else {
        let metrics = EguiMetrics::new(ui.painter());
        layout_math(&editor.root, &metrics, font_size, sel_ref, true)
    };

    // Apply true 2D visual Up/Down caret movement using exact rendered slot geometry
    if let Some(go_up) = visual_vertical_dir {
        if let Some(next_cur) = layout.move_vertical(&editor.selection.focus, go_up) {
            editor.set_cursor(next_cur);
        } else if go_up {
            editor.move_up();
        } else {
            editor.move_down();
        }
        let sel_after = if is_active {
            Some(&editor.selection)
        } else {
            None
        };
        layout = if let Some(ref f) = ot_font {
            layout_math(&editor.root, f, font_size, sel_after, true)
        } else {
            let metrics = EguiMetrics::new(ui.painter());
            layout_math(&editor.root, &metrics, font_size, sel_after, true)
        };
    }

    let pad_x = 24.0;
    let pad_y = 20.0;
    let desired_w = ui.available_width().max(layout.width + pad_x * 2.0);
    let desired_h = (layout.total_height() + pad_y * 2.0).max(min_height);

    let (rect, response) = ui.allocate_exact_size(
        Vec2::new(desired_w, desired_h),
        Sense::click_and_drag(),
    );
    let _ = id_salt;

    // Origin for centered-left rendering inside the box
    let origin = Pos2::new(
        rect.left() + pad_x,
        rect.center().y - layout.total_height() * 0.5,
    );

    let clicked = response.clicked() || response.drag_started();
    if clicked {
        response.request_focus();
    }
    if response.clicked() {
        if let Some(pos) = response.interact_pointer_pos() {
            let lx = pos.x - origin.x;
            let ly = pos.y - origin.y;
            let cur = layout.hit_test(lx, ly);
            let shift = ui.input(|i| i.modifiers.shift);
            if shift && is_active {
                editor.extend_selection_to(cur);
            } else {
                editor.set_cursor(cur);
            }
        }
    } else if response.drag_started() {
        if let Some(pos) = response.interact_pointer_pos() {
            let cur = layout.hit_test(pos.x - origin.x, pos.y - origin.y);
            editor.set_cursor(cur);
        }
    } else if response.dragged() {
        if let Some(pos) = response.interact_pointer_pos() {
            let cur = layout.hit_test(pos.x - origin.x, pos.y - origin.y);
            editor.extend_selection_to(cur);
        }
    }

    // Paint background frame
    let painter = ui.painter_at(rect);
    let border_col = if is_active {
        theme.active_border
    } else {
        theme.inactive_border
    };
    painter.rect(
        rect,
        CornerRadius::same(4),
        theme.bg,
        Stroke::new(if is_active { 1.6 } else { 1.0 }, border_col),
        egui::StrokeKind::Inside,
    );

    // Subtle hint when root is empty
    if editor.root.is_empty() && !editor.is_in_command_mode() {
        painter.text(
            Pos2::new(origin.x + 12.0, rect.center().y),
            Align2::LEFT_CENTER,
            "Formül yazın... (örn: x^2/2, sqrt, sin, \\int, \\sum, \\pmatrix)",
            FontId::proportional(14.0),
            theme.placeholder.linear_multiply(0.75),
        );
    }

    // Blinking caret state
    let time = ui.input(|i| i.time);
    let caret_visible = ((time * 2.0) as i64) % 2 == 0;
    if is_active {
        ui.ctx().request_repaint_after(std::time::Duration::from_millis(350));
    }

    // Paint selection highlights first (behind glyphs)
    for item in &layout.items {
        if let DrawItem::SelectionRect { x, y, w, h } = item {
            let r = Rect::from_min_size(Pos2::new(origin.x + x, origin.y + y), Vec2::new(*w, *h));
            painter.rect_filled(r, CornerRadius::same(3), theme.selection);
        }
    }

    // Pixel-identical HiDPI OpenType MATH texture rendering when an OpenType font is available
    let mut painted_opentype_texture = false;
    if let Some(ref ot) = ot_font {
        if !editor.root.is_empty() {
            let ppp = ui.ctx().pixels_per_point().clamp(1.0, 4.0);
            let fg_rgb = [theme.fg.r(), theme.fg.g(), theme.fg.b()];
            let cache_key = (
                to_latex(&editor.root),
                (font_size * 10.0).round() as i32,
                fg_rgb,
                (ppp * 10.0).round() as i32,
            );
            let cache_id = Id::new(("rustmath_ot_canvas", id_salt));
            let existing: Option<CachedOpenTypeCanvas> =
                ui.ctx().data(|d| d.get_temp(cache_id));

            let cached = if let Some(entry) = existing.filter(|e| e.key == cache_key) {
                Some(entry)
            } else {
                let tex_pad = 4.0_f32;
                let fg_hex = format!("#{:02x}{:02x}{:02x}", fg_rgb[0], fg_rgb[1], fg_rgb[2]);
                if let Ok((px_w, px_h, rgba)) =
                    render_rgba(&layout, Some(ot), &fg_hex, None, tex_pad, ppp)
                {
                    let img = ColorImage::from_rgba_unmultiplied(
                        [px_w as usize, px_h as usize],
                        &rgba,
                    );
                    let tex = ui.ctx().load_texture(
                        format!("rustmath_eq_{}", id_salt),
                        img,
                        TextureOptions::LINEAR,
                    );
                    let entry = CachedOpenTypeCanvas {
                        key: cache_key,
                        texture: tex,
                        logical_size: Vec2::new(px_w as f32 / ppp, px_h as f32 / ppp),
                        pad: tex_pad,
                    };
                    ui.ctx().data_mut(|d| d.insert_temp(cache_id, entry.clone()));
                    Some(entry)
                } else {
                    None
                }
            };

            if let Some(entry) = cached {
                let img_rect = Rect::from_min_size(
                    Pos2::new(origin.x - entry.pad, origin.y - entry.pad),
                    entry.logical_size,
                );
                painter.image(
                    entry.texture.id(),
                    img_rect,
                    Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)),
                    Color32::WHITE,
                );
                painted_opentype_texture = true;
            }
        }
    }

    // Paint remaining DisplayList primitives (always paint Caret; paint glyphs/rules only if fallback)
    for item in &layout.items {
        match item {
            DrawItem::SelectionRect { .. } => {}
            DrawItem::PlaceholderBox { x, y, w, h } => {
                if !painted_opentype_texture {
                    let r = Rect::from_min_size(Pos2::new(origin.x + x, origin.y + y), Vec2::new(*w, *h));
                    draw_dashed_rect(&painter, r, Stroke::new(1.1, theme.placeholder));
                }
            }
            DrawItem::Rule { x, y, w, h, color } => {
                if painted_opentype_texture {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_named_color(c, theme.fg))
                    .unwrap_or(theme.fg);
                let r = Rect::from_min_size(Pos2::new(origin.x + x, origin.y + y), Vec2::new(*w, *h));
                painter.rect_filled(r, CornerRadius::ZERO, col);
            }
            DrawItem::Polyline {
                points,
                stroke_width,
                color,
            } => {
                if painted_opentype_texture {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_named_color(c, theme.fg))
                    .unwrap_or(theme.fg);
                let pts: Vec<Pos2> = points
                    .iter()
                    .map(|(px, py)| Pos2::new(origin.x + px, origin.y + py))
                    .collect();
                painter.add(egui::Shape::line(pts, Stroke::new(*stroke_width, col)));
            }
            DrawItem::Circle { cx, cy, r, color } => {
                if painted_opentype_texture {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_named_color(c, theme.fg))
                    .unwrap_or(theme.fg);
                painter.circle_filled(Pos2::new(origin.x + cx, origin.y + cy), (*r).max(1.0), col);
            }
            DrawItem::OutlineGlyph {
                x,
                baseline_y,
                size,
                fallback_text,
                color,
                ..
            } => {
                if painted_opentype_texture {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_named_color(c, theme.fg))
                    .unwrap_or(theme.fg);
                let font = EguiMetrics::font_id(*size, FontFace::MathRoman);
                let galley = painter.layout_no_wrap(fallback_text.clone(), font, col);
                let top_y = origin.y + baseline_y - galley.size().y * 0.78;
                painter.galley(Pos2::new(origin.x + x, top_y), galley, col);
            }
            DrawItem::Glyph {
                x,
                baseline_y,
                text,
                size,
                face,
                color,
            } => {
                if painted_opentype_texture {
                    continue;
                }
                let col = color
                    .as_deref()
                    .map(|c| parse_named_color(c, theme.fg))
                    .unwrap_or(theme.fg);
                let font = EguiMetrics::font_id(*size, *face);
                let galley = painter.layout_no_wrap(text.clone(), font, col);
                let top_y = origin.y + baseline_y - galley.size().y * 0.78;
                painter.galley(Pos2::new(origin.x + x, top_y), galley, col);
            }
            DrawItem::Caret {
                x,
                y_top,
                y_bottom,
            } => {
                if is_active && caret_visible && !editor.is_in_command_mode() {
                    painter.line_segment(
                        [
                            Pos2::new(origin.x + x, origin.y + y_top),
                            Pos2::new(origin.x + x, origin.y + y_bottom),
                        ],
                        Stroke::new(2.2, theme.caret),
                    );
                }
            }
        }
    }

    // Paint inline `\command` prompt + floating autocomplete popup
    if is_active {
        if let Some(cmd_state) = editor.command_input.clone() {
            let (cx, yt, yb) = layout
                .caret_pos
                .unwrap_or((layout.width, 0.0, font_size));
            let anchor = Pos2::new(origin.x + cx, origin.y + yb + 6.0);

            // Inline command pill at caret
            let pill_text = format!("\\{}", cmd_state.buffer);
            let pill_galley = painter.layout_no_wrap(
                pill_text,
                FontId::monospace((font_size * 0.62).clamp(13.0, 22.0)),
                theme.active_border,
            );
            let pill_rect = Rect::from_min_size(
                Pos2::new(origin.x + cx + 2.0, origin.y + yt),
                pill_galley.size() + Vec2::new(10.0, 6.0),
            );
            painter.rect(
                pill_rect,
                CornerRadius::same(5),
                theme.command_bg,
                Stroke::new(1.2, theme.command_border),
                egui::StrokeKind::Inside,
            );
            painter.galley(pill_rect.min + Vec2::new(5.0, 3.0), pill_galley, theme.active_border);

            // Floating autocomplete menu using egui::Area
            let suggestions = cmd_state.suggestions(8);
            let mut clicked_cmd: Option<&'static str> = None;
            egui::Area::new(egui::Id::new("latex_autocomplete_popup"))
                .fixed_pos(anchor)
                .order(egui::Order::Foreground)
                .show(ui.ctx(), |ui| {
                    egui::Frame::popup(ui.style())
                        .fill(theme.command_bg)
                        .stroke(Stroke::new(1.0, theme.command_border))
                        .corner_radius(CornerRadius::same(8))
                        .show(ui, |ui| {
                            ui.set_min_width(250.0);
                            if suggestions.is_empty() {
                                ui.label("Eşleşen LaTeX komutu yok");
                            } else {
                                for (idx, item) in suggestions.iter().enumerate() {
                                    let selected = idx == cmd_state.selected_index;
                                    let bg = if selected {
                                        theme.command_highlight
                                    } else {
                                        Color32::TRANSPARENT
                                    };
                                    let row_resp = egui::Frame::NONE
                                        .fill(bg)
                                        .corner_radius(CornerRadius::same(4))
                                        .inner_margin(egui::Margin::symmetric(8, 4))
                                        .show(ui, |ui| {
                                            ui.horizontal(|ui| {
                                                ui.label(
                                                    egui::RichText::new(item.display)
                                                        .font(FontId::new(16.0, FontFamily::Name("math".into())))
                                                        .strong(),
                                                );
                                                ui.label(
                                                    egui::RichText::new(format!("\\{}", item.name))
                                                        .monospace()
                                                        .color(theme.active_border),
                                                );
                                                ui.with_layout(
                                                    egui::Layout::right_to_left(egui::Align::Center),
                                                    |ui| {
                                                        ui.label(
                                                            egui::RichText::new(item.description)
                                                                .small()
                                                                .weak(),
                                                        );
                                                    },
                                                );
                                            });
                                        })
                                        .response;
                                    if row_resp.interact(Sense::click()).clicked() {
                                        clicked_cmd = Some(item.name);
                                    }
                                }
                            }
                        });
                });
            if let Some(name) = clicked_cmd {
                editor.cancel_command_mode();
                modified |= editor.insert_command(name);
            }
        }
    }

    CanvasInteraction {
        clicked,
        modified,
        quick_copy_requested,
    }
}

fn draw_dashed_rect(painter: &Painter, rect: Rect, stroke: Stroke) {
    let seg = 4.0;
    let gap = 3.0;
    let edges = [
        (rect.left_top(), rect.right_top()),
        (rect.right_top(), rect.right_bottom()),
        (rect.right_bottom(), rect.left_bottom()),
        (rect.left_bottom(), rect.left_top()),
    ];
    for (a, b) in edges {
        let delta = b - a;
        let len = delta.length();
        if len < 0.5 {
            continue;
        }
        let dir = delta / len;
        let mut t = 0.0;
        while t < len {
            let p0 = a + dir * t;
            let p1 = a + dir * (t + seg).min(len);
            painter.line_segment([p0, p1], stroke);
            t += seg + gap;
        }
    }
}
