mod canvas;
mod fonts;
mod plotter;
mod presets;
mod widgets;

use std::collections::HashMap;

use eframe::egui;
use egui::{
    Color32, CornerRadius, FontFamily, FontId, RichText, ScrollArea, Sense, Stroke, Ui, Vec2,
    ViewportCommand, WindowLevel,
};
use rustmath_core::{
    analyze_mathlist, differentiate, differentiate_steps, eval_complex, eval_quantity,
    expr_to_latex, find_roots, generate_code, gradient, gradient_to_latex, simplify,
    simplify_steps, solve_equation_steps, symbolic_integrate, symbolic_limit, taylor_series,
    to_asciimath, to_clipboard_html_mathml, to_latex, to_mathml, to_omml, to_typst, Complex,
    DelimiterKind, LimitPoint, MathEditor, MathWorksheet, Matrix, MatrixKind, Node, Quantity,
    StepSolution, TargetLang,
};
use rustmath_layout::{
    layout_math, render_pdf, render_png, render_svg, DefaultMetrics, OpenTypeMathFont,
};

use crate::canvas::{show_math_canvas, CanvasTheme};
use crate::fonts::configure_math_fonts;
use crate::plotter::GraphPlotter;
use crate::presets::formula_presets;
use crate::widgets::{
    definitions_accent_btn, definitions_category_header, definitions_control_btn,
    definitions_tool_tile, math_gallery_card, StudioPalette,
};

pub fn run() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("RustMath Studio — Matematik Editörü & Kod Çevirici")
            .with_inner_size([1380.0, 860.0])
            .with_min_inner_size([620.0, 260.0]),
        ..Default::default()
    };

    eframe::run_native(
        "RustMath Studio",
        options,
        Box::new(|cc| {
            configure_math_fonts(&cc.egui_ctx);
            Ok(Box::new(RustMathApp::new()))
        }),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InspectorTab {
    CodeGen,
    CasAndGraph,
    Worksheet,
    Formats,
    AstInspector,
}

struct MathCell {
    title: String,
    editor: MathEditor,
}

impl MathCell {
    fn new(title: impl Into<String>, latex: &str) -> Self {
        Self {
            title: title.into(),
            editor: MathEditor::from_latex(latex),
        }
    }
}

struct RustMathApp {
    cells: Vec<MathCell>,
    active_cell: usize,
    raw_latex_buf: String,
    raw_latex_focused: bool,
    dark_mode: bool,
    always_on_top: bool,
    mini_mode: bool,
    auto_copy: bool,
    target_lang: TargetLang,
    matrix_picker_kind: MatrixKind,
    zoom: f32,
    show_math_tools: bool,
    open_tool_groups: [bool; 5],
    inspector_tab: InspectorTab,
    variables: HashMap<String, f64>,
    plotter: GraphPlotter,
    cas_output_latex: Option<(String, String)>,
    step_solution: Option<StepSolution>,
    worksheet: MathWorksheet,
    unit_convert_target: String,
    png_dpi: f32,
    png_transparent: bool,
    inspector_text_focused: bool,
    status_msg: Option<(String, f64)>,
}

impl RustMathApp {
    fn new() -> Self {
        let mut vars = HashMap::new();
        vars.insert("x".into(), 2.0);
        vars.insert("a".into(), 1.0);
        vars.insert("b".into(), -3.0);
        vars.insert("c".into(), 2.0);

        let cells = vec![
            MathCell::new(
                "Grafik & Kod Örneği",
                r"\sin\left(x\right) + \frac{x^{2}}{4} - 1",
            ),
            MathCell::new("Belirli İntegral", r"\int_{0}^{3} x^{2} dx"),
            MathCell::new(
                "3×3 Matris & Determinant",
                r"\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}",
            ),
            MathCell::new(
                "İkinci Dereceden Kök Formülü",
                r"x = \frac{-b \pm \sqrt{b^{2} - 4ac}}{2a}",
            ),
        ];
        let initial_latex = cells[0].editor.to_latex();

        Self {
            cells,
            active_cell: 0,
            raw_latex_buf: initial_latex,
            raw_latex_focused: false,
            dark_mode: false,
            always_on_top: false,
            mini_mode: false,
            auto_copy: false,
            target_lang: TargetLang::Rust,
            matrix_picker_kind: MatrixKind::Paren,
            zoom: 1.0,
            show_math_tools: true,
            open_tool_groups: [true, true, true, true, true],
            inspector_tab: InspectorTab::CodeGen,
            variables: vars,
            plotter: GraphPlotter::default(),
            cas_output_latex: None,
            step_solution: None,
            worksheet: MathWorksheet::demo_engineering(),
            unit_convert_target: String::from("kJ"),
            png_dpi: 300.0,
            png_transparent: true,
            inspector_text_focused: false,
            status_msg: None,
        }
    }

    fn active_editor(&self) -> &MathEditor {
        &self.cells[self.active_cell].editor
    }

    fn active_editor_mut(&mut self) -> &mut MathEditor {
        &mut self.cells[self.active_cell].editor
    }

    fn sync_raw_from_active(&mut self, ctx: &egui::Context) {
        self.raw_latex_buf = self.active_editor().to_latex();
        if self.auto_copy {
            self.copy_in_target_format(ctx, false);
        }
    }

    fn copy_in_target_format(&mut self, ctx: &egui::Context, announce: bool) {
        let out = generate_code(&self.active_editor().root, self.target_lang);
        ctx.copy_text(out);
        if announce {
            self.set_status(
                ctx,
                format!(
                    "{} formatında panoya kopyalandı! (Hedef programda Ctrl+V yapın)",
                    self.target_lang.display_name()
                ),
            );
        }
    }

    fn set_status(&mut self, ctx: &egui::Context, msg: impl Into<String>) {
        let now = ctx.input(|i| i.time);
        self.status_msg = Some((msg.into(), now + 3.5));
    }

    fn add_cell(&mut self, ctx: &egui::Context, title: impl Into<String>, latex: &str) {
        self.cells.push(MathCell::new(title, latex));
        self.active_cell = self.cells.len() - 1;
        self.sync_raw_from_active(ctx);
    }

    fn toggle_always_on_top(&mut self, ctx: &egui::Context) {
        self.always_on_top = !self.always_on_top;
        ctx.send_viewport_cmd(ViewportCommand::WindowLevel(if self.always_on_top {
            WindowLevel::AlwaysOnTop
        } else {
            WindowLevel::Normal
        }));
    }

    fn toggle_mini_mode(&mut self, ctx: &egui::Context) {
        self.mini_mode = !self.mini_mode;
        if self.mini_mode {
            if !self.always_on_top {
                self.always_on_top = true;
                ctx.send_viewport_cmd(ViewportCommand::WindowLevel(WindowLevel::AlwaysOnTop));
            }
            ctx.send_viewport_cmd(ViewportCommand::InnerSize(Vec2::new(820.0, 330.0)));
        } else {
            ctx.send_viewport_cmd(ViewportCommand::InnerSize(Vec2::new(1380.0, 860.0)));
        }
    }

    fn render_top_bar(&mut self, ctx: &egui::Context) {
        let pal = StudioPalette::from_dark_mode(self.dark_mode);
        egui::TopBottomPanel::top("top_header")
            .frame(
                egui::Frame::side_top_panel(&ctx.style())
                    .fill(pal.shell_bg)
                    .stroke(Stroke::new(1.0, pal.panel_border))
                    .inner_margin(egui::Margin::symmetric(14, 8)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing = egui::vec2(6.0, 4.0);

                    // Brand mark
                    ui.label(
                        RichText::new("∑ RustMath")
                            .strong()
                            .size(16.0)
                            .color(pal.accent),
                    );
                    ui.separator();

                    // Preset Formula Gallery
                    ui.menu_button(RichText::new("Şablonlar ▾").size(12.5).strong(), |ui| {
                        ui.set_min_width(280.0);
                        ScrollArea::vertical().max_height(380.0).show(ui, |ui| {
                            for preset in formula_presets() {
                                if ui
                                    .button(format!("[{}] {}", preset.category, preset.title))
                                    .clicked()
                                {
                                    self.cells[self.active_cell].title = preset.title.to_string();
                                    self.active_editor_mut().set_latex(preset.latex);
                                    self.sync_raw_from_active(ctx);
                                    ui.close_menu();
                                }
                            }
                        });
                    });

                    // Word-style Matrix Grid Picker
                    ui.menu_button(RichText::new("⊞ Matris ▾").size(12.5).strong(), |ui| {
                        self.render_matrix_grid_picker(ctx, ui, true);
                    });

                    // Dynamic Matrix Controls (visible only when cursor is inside a matrix)
                    if self.active_editor().is_inside_matrix() {
                        ui.separator();
                        for (lbl, act) in [
                            ("+Satır", 0u8),
                            ("−Satır", 1),
                            ("+Sütun", 2),
                            ("−Sütun", 3),
                        ] {
                            if ui.small_button(lbl).clicked() {
                                let _ = match act {
                                    0 => self.active_editor_mut().matrix_add_row(),
                                    1 => self.active_editor_mut().matrix_remove_row(),
                                    2 => self.active_editor_mut().matrix_add_col(),
                                    _ => self.active_editor_mut().matrix_remove_col(),
                                };
                                self.sync_raw_from_active(ctx);
                            }
                        }
                    }

                    ui.separator();

                    // Cross-App Output Format & Instant Copy
                    ui.label(RichText::new("Hedef:").size(12.0).color(pal.fg_muted));
                    egui::ComboBox::from_id_salt("target_lang_combo")
                        .selected_text(self.target_lang.display_name())
                        .width(156.0)
                        .show_ui(ui, |ui| {
                            for &lang in TargetLang::all_export_targets() {
                                if ui
                                    .selectable_value(
                                        &mut self.target_lang,
                                        lang,
                                        lang.display_name(),
                                    )
                                    .clicked()
                                    && self.auto_copy
                                {
                                    self.copy_in_target_format(ctx, false);
                                }
                            }
                        });

                    if definitions_accent_btn(
                        ui,
                        "Kopyala",
                        "Seçili hedef formatta panoya kopyala (Ctrl+Enter)",
                        false,
                        68.0,
                        25.0,
                        &pal,
                    )
                    .clicked()
                    {
                        self.copy_in_target_format(ctx, true);
                    }

                    ui.checkbox(&mut self.auto_copy, RichText::new("Oto").size(12.0))
                        .on_hover_text("Her değişiklikte seçili hedef formatı otomatik panoya yazar");

                    // Right-aligned Export & Window Controls
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.spacing_mut().item_spacing = egui::vec2(5.0, 4.0);

                        if definitions_control_btn(
                            ui,
                            if self.dark_mode { "☀" } else { "🌙" },
                            "Açık / Koyu Tema",
                            Vec2::new(28.0, 25.0),
                            true,
                            &pal,
                        )
                        .clicked()
                        {
                            self.dark_mode = !self.dark_mode;
                        }

                        let pin_btn = ui
                            .selectable_label(self.always_on_top, RichText::new("📌").size(13.0))
                            .on_hover_text("Pencereyi her zaman üstte tut");
                        if pin_btn.clicked() {
                            self.toggle_always_on_top(ctx);
                        }

                        let mini_btn = ui
                            .selectable_label(self.mini_mode, RichText::new("⚡ Mini").size(12.0))
                            .on_hover_text("Küçük yüzen denklem çubuğu modu");
                        if mini_btn.clicked() {
                            self.toggle_mini_mode(ctx);
                        }

                        if !self.mini_mode {
                            ui.menu_button(RichText::new("Dışa Aktar ▾").size(12.0), |ui| {
                                ui.set_min_width(190.0);
                                let ot = rustmath_layout::OpenTypeMathFont::from_embedded_or_system();
                                let root_clone = self.active_editor().root.clone();
                                let make_layout = || {
                                    if let Some(ref f) = ot {
                                        layout_math(&root_clone, f, 36.0, None, false)
                                    } else {
                                        layout_math(&root_clone, &DefaultMetrics, 36.0, None, false)
                                    }
                                };
                                if ui.button("Vektör SVG (equation.svg)").clicked() {
                                    let layout = make_layout();
                                    let mut opts = rustmath_layout::SvgRenderOptions::vector_paths();
                                    opts.bg_color = Some("#ffffff".to_string());
                                    let svg = rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &opts).svg;
                                    match std::fs::write("equation.svg", &svg) {
                                        Ok(()) => self.set_status(ctx, "equation.svg (vektör) kaydedildi!"),
                                        Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                    }
                                    ui.close_menu();
                                }
                                if ui.button("Şeffaf PNG 300 DPI (equation.png)").clicked() {
                                    let layout = make_layout();
                                    match rustmath_layout::render_png(&layout, ot.as_ref(), "#111827", None, 16.0, 300.0) {
                                        Ok(bytes) => match std::fs::write("equation.png", bytes) {
                                            Ok(()) => self.set_status(ctx, "equation.png (300 DPI) kaydedildi!"),
                                            Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                        },
                                        Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                    }
                                    ui.close_menu();
                                }
                                if ui.button("Vektör PDF (equation.pdf)").clicked() {
                                    let layout = make_layout();
                                    let ltx = to_latex(&self.active_editor().root);
                                    match rustmath_layout::render_pdf_with_actual_text(
                                        &layout,
                                        ot.as_ref(),
                                        "#111827",
                                        Some("#ffffff"),
                                        16.0,
                                        Some(&ltx),
                                    ) {
                                        Ok(bytes) => match std::fs::write("equation.pdf", bytes) {
                                            Ok(()) => self.set_status(ctx, "equation.pdf kaydedildi!"),
                                            Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                        },
                                        Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                    }
                                    ui.close_menu();
                                }
                                ui.separator();
                                if ui.button("Lean 4 Teorem (theorem.lean)").clicked() {
                                    let thm = rustmath_core::generate_lean4_theorem(
                                        &self.active_editor().root,
                                        "rustmath_thm",
                                    );
                                    match std::fs::write("theorem.lean", thm) {
                                        Ok(()) => self.set_status(ctx, "theorem.lean kaydedildi!"),
                                        Err(e) => self.set_status(ctx, format!("Hata: {}", e)),
                                    }
                                    ui.close_menu();
                                }
                            });
                        }
                    });
                });
            });
    }

    fn render_matrix_grid_picker(&mut self, ctx: &egui::Context, ui: &mut Ui, close_on_pick: bool) {
        ui.label(RichText::new("Matris Tipi & Boyutu Seçin (Satır × Sütun)").strong());
        ui.horizontal(|ui| {
            let kinds = [
                (MatrixKind::Paren, "( )"),
                (MatrixKind::Bracket, "[ ]"),
                (MatrixKind::Pipe, "| |"),
                (MatrixKind::Brace, "{ }"),
                (MatrixKind::Plain, "Düz"),
            ];
            for (k, lbl) in kinds {
                ui.selectable_value(&mut self.matrix_picker_kind, k, lbl);
            }
        });
        ui.add_space(6.0);

        // Interactive 6x6 hover grid (just like Word / PowerPoint!)
        let max_dim = 6usize;
        let cell_sz = 24.0;
        let gap = 4.0;
        let total = max_dim as f32 * (cell_sz + gap);
        let (rect, resp) = ui.allocate_exact_size(Vec2::new(total, total), Sense::click());
        let painter = ui.painter_at(rect);

        let mut hover_rc: Option<(usize, usize)> = None;
        if let Some(pos) = resp.hover_pos() {
            if rect.contains(pos) {
                let c = (((pos.x - rect.left()) / (cell_sz + gap)).floor() as usize).min(max_dim - 1);
                let r = (((pos.y - rect.top()) / (cell_sz + gap)).floor() as usize).min(max_dim - 1);
                hover_rc = Some((r + 1, c + 1));
            }
        }

        for r in 0..max_dim {
            for c in 0..max_dim {
                let x = rect.left() + c as f32 * (cell_sz + gap);
                let y = rect.top() + r as f32 * (cell_sz + gap);
                let cell_rect = egui::Rect::from_min_size(egui::pos2(x, y), Vec2::splat(cell_sz));
                let active = hover_rc
                    .map(|(hr, hc)| r < hr && c < hc)
                    .unwrap_or(false);
                let fill = if active {
                    Color32::from_rgb(56, 152, 255)
                } else if self.dark_mode {
                    Color32::from_rgb(42, 48, 62)
                } else {
                    Color32::from_rgb(230, 236, 244)
                };
                painter.rect(
                    cell_rect,
                    CornerRadius::same(4),
                    fill,
                    Stroke::new(1.0, Color32::from_gray(110)),
                    egui::StrokeKind::Inside,
                );
            }
        }

        if let Some((r, c)) = hover_rc {
            ui.label(
                RichText::new(format!("{} × {} Matris Ekle", r, c))
                    .strong()
                    .color(Color32::from_rgb(56, 152, 255)),
            );
            if resp.clicked() {
                let kind = self.matrix_picker_kind;
                self.active_editor_mut().insert_matrix(kind, r, c);
                self.sync_raw_from_active(ctx);
                if close_on_pick {
                    ui.close_menu();
                }
            }
        } else {
            ui.label(RichText::new("Boyut seçmek için karelerin üzerine gelin").small().weak());
        }
    }

    fn render_piecewise_gallery(&mut self, ctx: &egui::Context, ui: &mut Ui, pal: &StudioPalette) {
        ui.set_min_width(370.0);
        ui.label(
            RichText::new("Parçalı Tanımlı Fonksiyon Galerisi")
                .strong()
                .size(13.0),
        );
        ui.label(
            RichText::new("Saf matematiksel notasyon • Satır içi Enter ile sınırsız dal eklenir")
                .small()
                .weak(),
        );
        ui.add_space(6.0);

        let gallery: &[(&str, &str, &str)] = &[
            (
                "Heaviside H(x)",
                "2 dal",
                r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}",
            ),
            (
                "Parçalı f(x)",
                "2 dal",
                r"f(x) = \begin{cases} \square, & x < 0 \\ \square, & x \geq 0 \end{cases}",
            ),
            (
                "Parçalı f(x)",
                "3 dal",
                r"f(x) = \begin{cases} 0, & x < 0 \\ x, & 0 \leq x < 2 \\ 2, & x \geq 2 \end{cases}",
            ),
            (
                "Parçalı f(x)",
                "4 dal",
                r"f(x) = \begin{cases} \square, & x < 0 \\ \square, & 0 \leq x < 1 \\ \square, & 1 \leq x < 2 \\ \square, & x \geq 2 \end{cases}",
            ),
            (
                "Parçalı f(x)",
                "5 dal",
                r"f(x) = \begin{cases} \square, & \square \\ \square, & \square \\ \square, & \square \\ \square, & \square \\ \square, & \square \end{cases}",
            ),
            (
                "İşaret sgn(x)",
                "3 dal",
                r"\operatorname{sgn}(x) = \begin{cases} -1, & x < 0 \\ 0, & x = 0 \\ 1, & x > 0 \end{cases}",
            ),
        ];

        let mut changed = false;
        egui::Grid::new("piecewise_gallery_grid")
            .num_columns(2)
            .spacing([8.0, 8.0])
            .show(ui, |ui| {
                for (idx, &(title, sub, tmpl)) in gallery.iter().enumerate() {
                    if math_gallery_card(
                        ui,
                        title,
                        sub,
                        tmpl,
                        Vec2::new(180.0, 92.0),
                        12.5,
                        pal,
                    )
                    .clicked()
                    {
                        self.active_editor_mut().insert_template_latex(tmpl);
                        changed = true;
                        ui.close_menu();
                    }
                    if idx % 2 == 1 {
                        ui.end_row();
                    }
                }
            });

        ui.add_space(6.0);
        ui.separator();
        ui.horizontal(|ui| {
            if ui.button("➕ Yeni Dal (Satır) Ekle").clicked() {
                self.active_editor_mut().matrix_add_row();
                changed = true;
                ui.close_menu();
            }
            if ui.button("➖ Son Dalı Sil").clicked() {
                self.active_editor_mut().matrix_remove_row();
                changed = true;
                ui.close_menu();
            }
        });
        if changed {
            self.sync_raw_from_active(ctx);
        }
    }

    fn render_structures_menu(&mut self, ctx: &egui::Context, ui: &mut Ui, pal: &StudioPalette) {
        ui.set_min_width(210.0);
        ui.menu_button("⊞  Matris Ekle (6×6)", |ui| {
            self.render_matrix_grid_picker(ctx, ui, true);
        });
        ui.menu_button("{  Parçalı / Heaviside", |ui| {
            self.render_piecewise_gallery(ctx, ui, pal);
        });
        ui.menu_button("≡  Çok Satırlı Denklem", |ui| {
            let envs = [
                ("Numaralı Hizalı (align)", r"\begin{align} f(x) &= x^{2} + 1 \\ f'(x) &= 2x \end{align}"),
                ("Numarasız Hizalı (align*)", r"\begin{align*} \square &= \square \\ \square &= \square \end{align*}"),
                ("Ortalanmış (gather)", r"\begin{gather} \square \\ \square \end{gather}"),
            ];
            for (lbl, tmpl) in envs {
                if ui.button(lbl).clicked() {
                    self.active_editor_mut().insert_template_latex(tmpl);
                    self.sync_raw_from_active(ctx);
                    ui.close_menu();
                }
            }
        });
        ui.menu_button("̂  Aksan & Yazı Stili", |ui| {
            let items = [
                ("x̂  Şapka (\\hat)", "hat"),
                ("x⃗  Vektör (\\vec)", "vec"),
                ("x̄  Ortalama (\\bar)", "bar"),
                ("ẋ  Tek Nokta (\\dot)", "dot"),
                ("ẍ  Çift Nokta (\\ddot)", "ddot"),
                ("x̃  Tilde (\\tilde)", "tilde"),
                ("Kalın (\\mathbf)", "mathbf"),
                ("Blackboard (\\mathbb)", "mathbb"),
                ("Kaligrafik (\\mathcal)", "mathcal"),
                ("Metin (\\text)", "text"),
            ];
            for (lbl, cmd) in items {
                if ui.button(lbl).clicked() {
                    self.active_editor_mut().insert_command(cmd);
                    self.sync_raw_from_active(ctx);
                    ui.close_menu();
                }
            }
        });
        if self.active_editor().is_inside_matrix() {
            ui.separator();
            if ui.button("➕ Satır / Dal Ekle").clicked() {
                self.active_editor_mut().matrix_add_row();
                self.sync_raw_from_active(ctx);
                ui.close_menu();
            }
            if ui.button("➖ Satır / Dal Sil").clicked() {
                self.active_editor_mut().matrix_remove_row();
                self.sync_raw_from_active(ctx);
                ui.close_menu();
            }
            if ui.button("➕ Sütun Ekle").clicked() {
                self.active_editor_mut().matrix_add_col();
                self.sync_raw_from_active(ctx);
                ui.close_menu();
            }
            if ui.button("➖ Sütun Sil").clicked() {
                self.active_editor_mut().matrix_remove_col();
                self.sync_raw_from_active(ctx);
                ui.close_menu();
            }
        }
    }

    /// Collapsible categorized "Matematik Araçları" (Math Tools) panel matching Datenburg Definitions `sheet_input.css`.
    fn render_definitions_math_tools(&mut self, ctx: &egui::Context, ui: &mut Ui, pal: &StudioPalette) {
        enum ToolAction {
            Template(&'static str),
            Command(&'static str),
            Script(bool),
            Delimiter(DelimiterKind),
            Matrix(MatrixKind, usize, usize),
        }

        struct ToolSpec {
            preview: &'static str,
            tip: &'static str,
            font_px: f32,
            action: ToolAction,
        }

        let categories: &[(&str, &[ToolSpec])] = &[
            (
                "Calculus",
                &[
                    ToolSpec { preview: r"\int x\,dx", tip: "Belirsiz integral", font_px: 13.5, action: ToolAction::Template(r"\int \square \, dx") },
                    ToolSpec { preview: r"\int_{a}^{b} x\,dx", tip: "Belirli integral", font_px: 12.0, action: ToolAction::Template(r"\int_{\square}^{\square} \square \, dx") },
                    ToolSpec { preview: r"\iint x\,dA", tip: "Çift katlı integral", font_px: 12.5, action: ToolAction::Template(r"\iint \square \, dA") },
                    ToolSpec { preview: r"\iiint x\,dV", tip: "Üç katlı integral", font_px: 12.0, action: ToolAction::Template(r"\iiint \square \, dV") },
                    ToolSpec { preview: r"\oint x\,ds", tip: "Kapalı eğri integrali", font_px: 12.5, action: ToolAction::Template(r"\oint \square \, ds") },
                    ToolSpec { preview: r"\frac{d}{dx}x", tip: "Birinci türev", font_px: 12.5, action: ToolAction::Template(r"\frac{d}{dx}\left(\square\right)") },
                    ToolSpec { preview: r"\frac{d^{2}}{dx^{2}}x", tip: "İkinci türev", font_px: 11.5, action: ToolAction::Template(r"\frac{d^{2}}{dx^{2}}\left(\square\right)") },
                    ToolSpec { preview: r"\frac{d^{n}}{dx^{n}}x", tip: "n. derece türev", font_px: 11.5, action: ToolAction::Template(r"\frac{d^{\square}}{dx^{\square}}\left(\square\right)") },
                    ToolSpec { preview: r"\frac{\partial}{\partial x}x", tip: "Kısmi türev", font_px: 12.0, action: ToolAction::Template(r"\frac{\partial \square}{\partial x}") },
                    ToolSpec { preview: r"\frac{\partial^{2}}{\partial x^{2}}x", tip: "İkinci kısmi türev", font_px: 11.0, action: ToolAction::Template(r"\frac{\partial^{2} \square}{\partial x^{2}}") },
                    ToolSpec { preview: r"\lim_{x\to 0}x", tip: "Limit", font_px: 11.5, action: ToolAction::Template(r"\lim_{x \to 0} \square") },
                    ToolSpec { preview: r"\infty", tip: "Sonsuz", font_px: 16.5, action: ToolAction::Command("infty") },
                    ToolSpec { preview: r"\sum_{i=1}^{n}x", tip: "Toplam serisi", font_px: 11.5, action: ToolAction::Template(r"\sum_{i=1}^{n} \square") },
                    ToolSpec { preview: r"\prod_{i=1}^{n}x", tip: "Çarpım serisi", font_px: 11.5, action: ToolAction::Template(r"\prod_{i=1}^{n} \square") },
                    ToolSpec { preview: r"\nabla", tip: "Nabla / Gradyan", font_px: 15.5, action: ToolAction::Command("nabla") },
                    ToolSpec { preview: r"\nabla^{2}x", tip: "Laplasyen", font_px: 13.5, action: ToolAction::Template(r"\nabla^{2}\square") },
                ],
            ),
            (
                "Algebra",
                &[
                    ToolSpec { preview: r"\frac{x}{n}", tip: "Kesir (/)", font_px: 14.0, action: ToolAction::Command("frac") },
                    ToolSpec { preview: r"\sqrt{x}", tip: "Karekök", font_px: 15.0, action: ToolAction::Command("sqrt") },
                    ToolSpec { preview: r"\sqrt[n]{x}", tip: "n. dereceden kök", font_px: 14.0, action: ToolAction::Command("nthroot") },
                    ToolSpec { preview: r"x^{n}", tip: "Üs (^)", font_px: 15.5, action: ToolAction::Script(true) },
                    ToolSpec { preview: r"x_{n}", tip: "Alt indis (_)", font_px: 15.5, action: ToolAction::Script(false) },
                    ToolSpec { preview: r"x_{i}^{n}", tip: "Üs ve alt indis", font_px: 14.5, action: ToolAction::Template(r"\square_{\square}^{\square}") },
                    ToolSpec { preview: r"\left|x\right|", tip: "Mutlak değer", font_px: 15.0, action: ToolAction::Command("abs") },
                    ToolSpec { preview: r"x!", tip: "Faktöriyel", font_px: 15.0, action: ToolAction::Template(r"\square!") },
                    ToolSpec { preview: r"\binom{n}{k}", tip: "Binom katsayısı", font_px: 13.0, action: ToolAction::Command("binom") },
                    ToolSpec { preview: r"\pm", tip: "Artı-eksi", font_px: 16.0, action: ToolAction::Command("pm") },
                    ToolSpec { preview: r"\times", tip: "Çarpma", font_px: 16.0, action: ToolAction::Command("times") },
                    ToolSpec { preview: r"\cdot", tip: "Nokta çarpımı", font_px: 18.0, action: ToolAction::Command("cdot") },
                    ToolSpec { preview: r"\div", tip: "Bölme", font_px: 16.0, action: ToolAction::Command("div") },
                    ToolSpec { preview: r"\left\lfloor x\right\rfloor", tip: "Taban (floor)", font_px: 14.5, action: ToolAction::Command("floor") },
                ],
            ),
            (
                "Functions",
                &[
                    ToolSpec { preview: r"\sin(x)", tip: "Sinüs", font_px: 13.5, action: ToolAction::Command("sin") },
                    ToolSpec { preview: r"\cos(x)", tip: "Kosinüs", font_px: 13.5, action: ToolAction::Command("cos") },
                    ToolSpec { preview: r"\tan(x)", tip: "Tanjant", font_px: 13.5, action: ToolAction::Command("tan") },
                    ToolSpec { preview: r"\cot(x)", tip: "Kotanjant", font_px: 13.5, action: ToolAction::Command("cot") },
                    ToolSpec { preview: r"\arcsin(x)", tip: "Arksinüs", font_px: 12.0, action: ToolAction::Command("arcsin") },
                    ToolSpec { preview: r"\arccos(x)", tip: "Arkkosinüs", font_px: 12.0, action: ToolAction::Command("arccos") },
                    ToolSpec { preview: r"\arctan(x)", tip: "Arktanjant", font_px: 12.0, action: ToolAction::Command("arctan") },
                    ToolSpec { preview: r"\sinh(x)", tip: "Hiperbolik sinüs", font_px: 13.0, action: ToolAction::Command("sinh") },
                    ToolSpec { preview: r"\cosh(x)", tip: "Hiperbolik kosinüs", font_px: 13.0, action: ToolAction::Command("cosh") },
                    ToolSpec { preview: r"\tanh(x)", tip: "Hiperbolik tanjant", font_px: 13.0, action: ToolAction::Command("tanh") },
                    ToolSpec { preview: r"\ln(x)", tip: "Doğal logaritma", font_px: 13.5, action: ToolAction::Command("ln") },
                    ToolSpec { preview: r"\log_{n}(x)", tip: "Tabanlı logaritma", font_px: 12.5, action: ToolAction::Template(r"\log_{\square}\left(\square\right)") },
                    ToolSpec { preview: r"\exp(x)", tip: "Üstel fonksiyon", font_px: 13.0, action: ToolAction::Command("exp") },
                    ToolSpec { preview: r"e^{x}", tip: "e üssü x", font_px: 15.0, action: ToolAction::Template(r"e^{\square}") },
                    ToolSpec { preview: r"\min(x)", tip: "Minimum", font_px: 13.0, action: ToolAction::Command("min") },
                    ToolSpec { preview: r"\max(x)", tip: "Maksimum", font_px: 13.0, action: ToolAction::Command("max") },
                ],
            ),
            (
                "Brackets, Matrices & Piecewise",
                &[
                    ToolSpec { preview: r"\left(x\right)", tip: "Büyüyen parantez", font_px: 14.5, action: ToolAction::Delimiter(DelimiterKind::Paren) },
                    ToolSpec { preview: r"\left[x\right]", tip: "Köşeli parantez", font_px: 14.5, action: ToolAction::Delimiter(DelimiterKind::Bracket) },
                    ToolSpec { preview: r"\left\{x\right\}", tip: "Küme parantezi", font_px: 14.5, action: ToolAction::Delimiter(DelimiterKind::Brace) },
                    ToolSpec { preview: r"\left\|x\right\|", tip: "Norm", font_px: 14.5, action: ToolAction::Command("norm") },
                    ToolSpec { preview: r"\vec{v}", tip: "Vektör", font_px: 15.5, action: ToolAction::Command("vec") },
                    ToolSpec { preview: r"\bar{x}", tip: "Ortalama çizgisi", font_px: 15.5, action: ToolAction::Command("bar") },
                    ToolSpec { preview: r"\hat{x}", tip: "Şapka (tahmin/birim vektör)", font_px: 15.5, action: ToolAction::Command("hat") },
                    ToolSpec { preview: r"\begin{pmatrix}\square&\square\\\square&\square\end{pmatrix}", tip: "2×2 Parantezli Matris", font_px: 11.5, action: ToolAction::Matrix(MatrixKind::Paren, 2, 2) },
                    ToolSpec { preview: r"\begin{pmatrix}\square&\square&\square\\\square&\square&\square\\\square&\square&\square\end{pmatrix}", tip: "3×3 Parantezli Matris", font_px: 9.5, action: ToolAction::Matrix(MatrixKind::Paren, 3, 3) },
                    ToolSpec { preview: r"\begin{bmatrix}\square&\square\\\square&\square\end{bmatrix}", tip: "2×2 Köşeli Matris", font_px: 11.5, action: ToolAction::Matrix(MatrixKind::Bracket, 2, 2) },
                    ToolSpec { preview: r"\begin{vmatrix}\square&\square\\\square&\square\end{vmatrix}", tip: "2×2 Determinant", font_px: 11.5, action: ToolAction::Matrix(MatrixKind::Pipe, 2, 2) },
                    ToolSpec { preview: r"\begin{cases}0,&x<0\\1,&x\geq 0\end{cases}", tip: "Heaviside H(x) — 2 dal", font_px: 9.5, action: ToolAction::Template(r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}") },
                    ToolSpec { preview: r"\begin{cases}0,&x<0\\x,&0\leq x<2\\2,&x\geq 2\end{cases}", tip: "Parçalı f(x) — 3 dal", font_px: 8.5, action: ToolAction::Template(r"f(x) = \begin{cases} 0, & x < 0 \\ x, & 0 \leq x < 2 \\ 2, & x \geq 2 \end{cases}") },
                    ToolSpec { preview: r"\begin{align}a&=b\\c&=d\end{align}", tip: "Çok satırlı denklem (align)", font_px: 9.5, action: ToolAction::Template(r"\begin{align} f(x) &= x^{2} + 1 \\ f'(x) &= 2x \end{align}") },
                ],
            ),
            (
                "Symbols",
                &[
                    ToolSpec { preview: r"\pi", tip: "Pi", font_px: 15.5, action: ToolAction::Command("pi") },
                    ToolSpec { preview: r"\alpha", tip: "Alfa", font_px: 15.5, action: ToolAction::Command("alpha") },
                    ToolSpec { preview: r"\beta", tip: "Beta", font_px: 15.5, action: ToolAction::Command("beta") },
                    ToolSpec { preview: r"\gamma", tip: "Gama", font_px: 15.5, action: ToolAction::Command("gamma") },
                    ToolSpec { preview: r"\delta", tip: "Delta", font_px: 15.5, action: ToolAction::Command("delta") },
                    ToolSpec { preview: r"\varepsilon", tip: "Epsilon", font_px: 15.5, action: ToolAction::Command("epsilon") },
                    ToolSpec { preview: r"\theta", tip: "Teta", font_px: 15.5, action: ToolAction::Command("theta") },
                    ToolSpec { preview: r"\lambda", tip: "Lambda", font_px: 15.5, action: ToolAction::Command("lambda") },
                    ToolSpec { preview: r"\mu", tip: "Mü", font_px: 15.5, action: ToolAction::Command("mu") },
                    ToolSpec { preview: r"\nu", tip: "Nü", font_px: 15.5, action: ToolAction::Command("nu") },
                    ToolSpec { preview: r"\rho", tip: "Ro", font_px: 15.5, action: ToolAction::Command("rho") },
                    ToolSpec { preview: r"\sigma", tip: "Sigma", font_px: 15.5, action: ToolAction::Command("sigma") },
                    ToolSpec { preview: r"\tau", tip: "Tau", font_px: 15.5, action: ToolAction::Command("tau") },
                    ToolSpec { preview: r"\phi", tip: "Fi", font_px: 15.5, action: ToolAction::Command("phi") },
                    ToolSpec { preview: r"\omega", tip: "Omega", font_px: 15.5, action: ToolAction::Command("omega") },
                    ToolSpec { preview: r"\Delta", tip: "Büyük Delta", font_px: 15.5, action: ToolAction::Command("Delta") },
                    ToolSpec { preview: r"\Sigma", tip: "Büyük Sigma", font_px: 15.5, action: ToolAction::Command("Sigma") },
                    ToolSpec { preview: r"\Omega", tip: "Büyük Omega", font_px: 15.5, action: ToolAction::Command("Omega") },
                    ToolSpec { preview: r"\leq", tip: "Küçük eşit", font_px: 15.5, action: ToolAction::Command("leq") },
                    ToolSpec { preview: r"\geq", tip: "Büyük eşit", font_px: 15.5, action: ToolAction::Command("geq") },
                    ToolSpec { preview: r"\neq", tip: "Eşit değil", font_px: 15.5, action: ToolAction::Command("neq") },
                    ToolSpec { preview: r"\approx", tip: "Yaklaşık eşit", font_px: 15.5, action: ToolAction::Command("approx") },
                    ToolSpec { preview: r"\in", tip: "Elemanıdır", font_px: 15.5, action: ToolAction::Command("in") },
                    ToolSpec { preview: r"\mathbb{R}", tip: "Reel sayılar", font_px: 15.5, action: ToolAction::Command("mathbbR") },
                ],
            ),
        ];

        let mut changed = false;
        egui::Frame::NONE
            .fill(pal.shell_bg)
            .stroke(Stroke::new(1.0, pal.panel_border))
            .corner_radius(CornerRadius::same(4))
            .inner_margin(egui::Margin::same(8))
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new("Math Tools")
                            .strong()
                            .size(12.0)
                            .color(pal.fg),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.label(
                            RichText::new("`/` kesir • `^` üs • `_` indis • `Tab` sonraki kutu • `Enter` yeni dal")
                                .small()
                                .color(pal.fg_muted),
                        );
                    });
                });
                ui.add_space(4.0);

                for (cat_idx, &(cat_name, tools)) in categories.iter().enumerate() {
                    let is_open = &mut self.open_tool_groups[cat_idx];
                    definitions_category_header(ui, cat_name, is_open, pal);
                    if *is_open {
                        ui.add_space(4.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = egui::vec2(5.0, 5.0);
                            let tile_sz = Vec2::new(60.0, 40.0);
                            for spec in tools {
                                if definitions_tool_tile(
                                    ui,
                                    spec.preview,
                                    spec.tip,
                                    tile_sz,
                                    spec.font_px,
                                    pal,
                                )
                                .clicked()
                                {
                                    match spec.action {
                                        ToolAction::Template(t) => {
                                            self.active_editor_mut().insert_template_latex(t);
                                        }
                                        ToolAction::Command(c) => {
                                            self.active_editor_mut().insert_command(c);
                                        }
                                        ToolAction::Script(sup) => {
                                            self.active_editor_mut().insert_script(sup);
                                        }
                                        ToolAction::Delimiter(d) => {
                                            self.active_editor_mut().insert_delimiter(d);
                                        }
                                        ToolAction::Matrix(k, r, c) => {
                                            self.active_editor_mut().insert_matrix(k, r, c);
                                        }
                                    }
                                    changed = true;
                                }
                            }
                        });
                        ui.add_space(6.0);
                    }
                }
            });

        if changed {
            self.sync_raw_from_active(ctx);
        }
    }

    fn render_inspector(&mut self, ctx: &egui::Context) {
        if self.mini_mode {
            return;
        }
        let pal = StudioPalette::from_dark_mode(self.dark_mode);
        egui::SidePanel::right("studio_inspector")
            .default_width(420.0)
            .min_width(350.0)
            .resizable(true)
            .frame(
                egui::Frame::side_top_panel(&ctx.style())
                    .fill(pal.shell_bg)
                    .stroke(Stroke::new(1.0, pal.panel_border))
                    .inner_margin(egui::Margin::symmetric(12, 10)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing = egui::vec2(4.0, 4.0);
                    ui.selectable_value(&mut self.inspector_tab, InspectorTab::CodeGen, "Kod");
                    ui.selectable_value(
                        &mut self.inspector_tab,
                        InspectorTab::CasAndGraph,
                        "CAS & Grafik",
                    );
                    ui.selectable_value(&mut self.inspector_tab, InspectorTab::Worksheet, "Sayfa");
                    ui.selectable_value(&mut self.inspector_tab, InspectorTab::Formats, "Yayın");
                    ui.selectable_value(&mut self.inspector_tab, InspectorTab::AstInspector, "AST");
                });
                ui.add_space(4.0);
                ui.separator();
                self.inspector_text_focused = false;

                ScrollArea::vertical().show(ui, |ui| match self.inspector_tab {
                    InspectorTab::CodeGen => self.render_codegen_panel(ctx, ui),
                    InspectorTab::CasAndGraph => self.render_cas_and_graph(ctx, ui),
                    InspectorTab::Worksheet => self.render_worksheet_panel(ctx, ui),
                    InspectorTab::Formats => self.render_formats_panel(ctx, ui),
                    InspectorTab::AstInspector => {
                        ui.label(RichText::new("Yapısal Matematik Ağacı (AST)").strong());
                        ui.label(
                            RichText::new(format!("İmleç: {:?}", self.active_editor().cursor()))
                                .monospace()
                                .small(),
                        );
                        ui.add_space(6.0);
                        let dump = format!("{:#?}", self.active_editor().root);
                        ui.add(
                            egui::TextEdit::multiline(&mut dump.as_str())
                                .font(FontId::monospace(11.5))
                                .desired_width(f32::INFINITY)
                                .desired_rows(28),
                        );
                    }
                });
            });
    }

    fn render_codegen_panel(&mut self, ctx: &egui::Context, ui: &mut Ui) {
        ui.label(
            RichText::new("Matematiksel İfadenin Bilgisayar Dillerine Anlık Çevirisi")
                .strong(),
        );
        ui.label(
            RichText::new("İfade, integral, toplam, matris veya parçalı fonksiyon yazın — tüm dillerde anında hazır kod üretilir.")
                .small()
                .weak(),
        );
        ui.add_space(8.0);

        let entries: Vec<(TargetLang, String)> = TargetLang::all_code_langs()
            .iter()
            .map(|&lang| (lang, generate_code(&self.active_editor().root, lang)))
            .collect();
        let mut copied_label: Option<&'static str> = None;

        for (lang, mut code) in entries {
            let rows = if code.len() > 64 { 3 } else { 1 };
            egui::Frame::group(ui.style())
                .corner_radius(CornerRadius::same(7))
                .inner_margin(egui::Margin::same(8))
                .show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.horizontal(|ui| {
                        let is_target = self.target_lang == lang;
                        ui.label(
                            RichText::new(lang.display_name()).strong().color(if is_target {
                                Color32::from_rgb(56, 152, 255)
                            } else {
                                ui.visuals().text_color()
                            }),
                        );
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.small_button("📋 Kopyala").clicked() {
                                ctx.copy_text(code.clone());
                                copied_label = Some(lang.display_name());
                            }
                            if !is_target && ui.small_button("Hedef Yap").clicked() {
                                self.target_lang = lang;
                            }
                        });
                    });
                    ui.add(
                        egui::TextEdit::multiline(&mut code)
                            .font(FontId::monospace(12.5))
                            .desired_width(f32::INFINITY)
                            .desired_rows(rows),
                    );
                });
            ui.add_space(5.0);
        }

        if let Some(lbl) = copied_label {
            self.set_status(ctx, format!("{} kodu panoya kopyalandı!", lbl));
        }
    }

    fn render_cas_and_graph(&mut self, ctx: &egui::Context, ui: &mut Ui) {
        let report = analyze_mathlist(&self.active_editor().root, &self.variables);

        egui::Frame::group(ui.style())
            .corner_radius(CornerRadius::same(8))
            .inner_margin(egui::Margin::same(10))
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.label(RichText::new("Canlı Hesaplama Sonucu").strong());
                ui.add_space(4.0);
                if let Some(det) = report.matrix_determinant {
                    ui.label(
                        RichText::new(format!("det(M) = {}", format_result(det)))
                            .font(FontId::monospace(18.0))
                            .strong()
                            .color(Color32::from_rgb(52, 211, 153)),
                    );
                } else if let Some(val) = report.numeric_value {
                    ui.label(
                        RichText::new(format!("= {}", format_result(val)))
                            .font(FontId::monospace(20.0))
                            .strong()
                            .color(Color32::from_rgb(52, 211, 153)),
                    );
                } else if let Some(err) = &report.error {
                    ui.label(RichText::new(err).small().weak());
                } else {
                    ui.label(RichText::new("Sayısal değer üretilemedi").small().weak());
                }
            });

        if !report.variables.is_empty() {
            ui.add_space(8.0);
            ui.label(RichText::new("Değişken Kaydırıcıları").strong());
            for var in &report.variables {
                let entry = self.variables.entry(var.clone()).or_insert(1.0);
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(format!("{} =", var))
                            .font(FontId::new(15.0, FontFamily::Name("math".into())))
                            .strong(),
                    );
                    ui.add(egui::Slider::new(entry, -10.0..=10.0).fixed_decimals(2));
                });
            }
        }

        if let Some(expr) = &report.expr {
            ui.add_space(8.0);
            ui.label(RichText::new("Sembolik CAS & Kalkülüs").strong());
            ui.horizontal_wrapped(|ui| {
                if ui.button("✨ Sadeleştir").clicked() {
                    let s = simplify(expr);
                    self.cas_output_latex =
                        Some(("Sadeleştirilmiş İfade".into(), expr_to_latex(&s)));
                    self.step_solution = None;
                }
                if ui.button("∂/∂x Türev").clicked() {
                    match differentiate(expr, "x") {
                        Ok(d) => {
                            self.cas_output_latex =
                                Some(("Sembolik Türev (d/dx)".into(), expr_to_latex(&d)));
                            self.step_solution = None;
                        }
                        Err(e) => self.set_status(ctx, e),
                    }
                }
                if ui.button("∫ İntegral").clicked() {
                    match symbolic_integrate(expr, "x") {
                        Ok(anti) => {
                            self.cas_output_latex = Some((
                                "Sembolik İntegral (∫ dx)".into(),
                                format!("{} + C", expr_to_latex(&anti)),
                            ));
                            self.step_solution = None;
                        }
                        Err(e) => self.set_status(ctx, e),
                    }
                }
                if ui.button("lim x→0").clicked() {
                    let lim = symbolic_limit(expr, "x", LimitPoint::Finite(0.0));
                    self.cas_output_latex = Some(("Limit (x → 0)".into(), lim.to_latex()));
                    self.step_solution = None;
                }
                if ui.button("lim x→∞").clicked() {
                    let lim = symbolic_limit(expr, "x", LimitPoint::PosInfinity);
                    self.cas_output_latex = Some(("Limit (x → ∞)".into(), lim.to_latex()));
                    self.step_solution = None;
                }
                if ui.button("Taylor (n=5)").clicked() {
                    match taylor_series(expr, "x", 0.0, 5) {
                        Ok(poly) => {
                            self.cas_output_latex = Some((
                                "Maclaurin / Taylor Serisi (n=5)".into(),
                                expr_to_latex(&poly),
                            ));
                            self.step_solution = None;
                        }
                        Err(e) => self.set_status(ctx, e),
                    }
                }
                if ui.button("∇f Gradyan").clicked() {
                    let var_refs: Vec<&str> = if report.variables.is_empty() {
                        vec!["x", "y"]
                    } else {
                        report.variables.iter().map(|s| s.as_str()).collect()
                    };
                    match gradient(expr, &var_refs) {
                        Ok(g) => {
                            self.cas_output_latex =
                                Some(("Gradyan Vektörü (∇f)".into(), gradient_to_latex(&g)));
                            self.step_solution = None;
                        }
                        Err(e) => self.set_status(ctx, e),
                    }
                }
                if ui.button("🎯 Kökler (x)").clicked() {
                    let roots = find_roots(expr, "x", &self.variables);
                    if roots.is_empty() {
                        self.cas_output_latex =
                            Some(("Kök Arama".into(), r"\text{Reel kök bulunamadı}".into()));
                    } else {
                        let joined = roots
                            .iter()
                            .map(|r| format_result(*r))
                            .collect::<Vec<_>>()
                            .join(",\\; ");
                        self.cas_output_latex = Some((
                            "Bulunan Kökler".into(),
                            format!("x \\in \\left\\{{ {} \\right\\}}", joined),
                        ));
                    }
                    self.step_solution = None;
                }
            });

            ui.add_space(6.0);
            ui.label(RichText::new("Adım Adım (Step-by-Step) Çözüm").strong());
            ui.horizontal_wrapped(|ui| {
                if ui.button("🪜 Adım Adım Türev").clicked() {
                    match differentiate_steps(expr, "x") {
                        Ok(sol) => self.step_solution = Some(sol),
                        Err(e) => self.set_status(ctx, e),
                    }
                }
                if ui.button("🪜 Adım Adım Sadeleştir").clicked() {
                    self.step_solution = Some(simplify_steps(expr));
                }
                if ui.button("🪜 Adım Adım Çöz (x)").clicked() {
                    match solve_equation_steps(expr, "x") {
                        Ok(sol) => self.step_solution = Some(sol),
                        Err(e) => self.set_status(ctx, e),
                    }
                }
            });

            // Complex & Engineering Units live preview
            let cvars: HashMap<String, Complex> = self
                .variables
                .iter()
                .map(|(k, &v)| (k.clone(), Complex::from_real(v)))
                .collect();
            if let Ok(z) = eval_complex(expr, &cvars) {
                if !z.is_real() {
                    ui.add_space(6.0);
                    egui::Frame::group(ui.style())
                        .corner_radius(CornerRadius::same(7))
                        .inner_margin(egui::Margin::same(8))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.label(RichText::new("Karmaşık Sayı Sonucu (ℂ)").strong().small());
                            ui.label(
                                RichText::new(format!("{}   |   {}", z.format_latex(), z.format_polar_latex()))
                                    .monospace()
                                    .color(Color32::from_rgb(167, 139, 250)),
                            );
                        });
                }
            }

            let qvars: HashMap<String, Quantity> = self
                .variables
                .iter()
                .map(|(k, &v)| (k.clone(), Quantity::dimensionless(v)))
                .collect();
            if let Ok(q) = eval_quantity(expr, &qvars) {
                if !q.dimension.is_dimensionless() {
                    ui.add_space(6.0);
                    egui::Frame::group(ui.style())
                        .corner_radius(CornerRadius::same(7))
                        .inner_margin(egui::Margin::same(8))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.label(RichText::new("Boyut / Birim Analizi (SI)").strong().small());
                            ui.label(
                                RichText::new(format!("= {}", q.format_pretty()))
                                    .monospace()
                                    .strong()
                                    .color(Color32::from_rgb(56, 189, 248)),
                            );
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Hedef birim:").small());
                                let r = ui.add(
                                    egui::TextEdit::singleline(&mut self.unit_convert_target)
                                        .desired_width(80.0),
                                );
                                if r.has_focus() {
                                    self.inspector_text_focused = true;
                                }
                                match q.convert_to(&self.unit_convert_target) {
                                    Ok(conv) => {
                                        ui.label(
                                            RichText::new(format!(
                                                "= {} {}",
                                                format_result(conv),
                                                self.unit_convert_target.trim()
                                            ))
                                            .monospace()
                                            .color(Color32::from_rgb(52, 211, 153)),
                                        );
                                    }
                                    Err(err) => {
                                        ui.label(RichText::new(err).small().weak());
                                    }
                                }
                            });
                        });
                }
            }

            if let Some(sol) = self.step_solution.clone() {
                ui.add_space(6.0);
                egui::Frame::group(ui.style())
                    .corner_radius(CornerRadius::same(8))
                    .inner_margin(egui::Margin::same(8))
                    .show(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(&sol.title).strong().small());
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("✕").clicked() {
                                    self.step_solution = None;
                                }
                                if ui.small_button("+ Sonucu Ekle").clicked() {
                                    self.add_cell(ctx, sol.title.clone(), &sol.result_latex);
                                }
                            });
                        });
                        for (idx, step) in sol.steps.iter().enumerate() {
                            ui.add_space(3.0);
                            ui.label(
                                RichText::new(format!("{}. {} — {}", idx + 1, step.rule, step.explanation))
                                    .small()
                                    .strong(),
                            );
                            ui.label(RichText::new(&step.latex).monospace().small().weak());
                        }
                    });
            }

            if let Some((label, ltx)) = self.cas_output_latex.clone() {
                ui.add_space(6.0);
                egui::Frame::group(ui.style())
                    .corner_radius(CornerRadius::same(8))
                    .inner_margin(egui::Margin::same(8))
                    .show(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(&label).strong().small());
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("+ Yeni Hücreye Ekle").clicked() {
                                    self.add_cell(ctx, label.clone(), &ltx);
                                }
                            });
                        });
                        let mut preview_ed = MathEditor::from_latex(&ltx);
                        let theme = CanvasTheme::from_dark_mode(self.dark_mode);
                        show_math_canvas(
                            ui,
                            "cas_preview",
                            &mut preview_ed,
                            22.0,
                            false,
                            false,
                            &theme,
                            52.0,
                        );
                    });
            }
        } else if self.active_editor().root.nodes.len() == 1 {
            // Matrix Linear Algebra Inspector!
            if let Node::Matrix { rows, .. } = &self.active_editor().root.nodes[0] {
                if let Ok(mat) = Matrix::from_mathlist_rows(rows, &self.variables) {
                    let analysis = mat.analyze();
                    ui.add_space(8.0);
                    egui::Frame::group(ui.style())
                        .corner_radius(CornerRadius::same(8))
                        .inner_margin(egui::Margin::same(10))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.label(
                                RichText::new(format!(
                                    "📐 Lineer Cebir Analizi ({}×{})",
                                    analysis.rows, analysis.cols
                                ))
                                .strong(),
                            );
                            ui.add_space(4.0);
                            let mut meta = format!("Rank = {}", analysis.rank);
                            if let Some(tr) = analysis.trace {
                                meta.push_str(&format!("  |  İz (tr) = {}", format_result(tr)));
                            }
                            if let Some(det) = analysis.determinant {
                                meta.push_str(&format!("  |  det = {}", format_result(det)));
                            }
                            ui.label(RichText::new(meta).monospace().small());

                            if !analysis.eigenvalues.is_empty() {
                                let eigs: Vec<String> = analysis
                                    .eigenvalues
                                    .iter()
                                    .map(|z| z.format_latex())
                                    .collect();
                                ui.label(
                                    RichText::new(format!("Özdeğerler λ: {}", eigs.join(", ")))
                                        .monospace()
                                        .small()
                                        .color(Color32::from_rgb(56, 189, 248)),
                                );
                            }

                            ui.add_space(6.0);
                            ui.horizontal_wrapped(|ui| {
                                if ui.small_button("+ Transpoz (Aᵀ)").clicked() {
                                    self.add_cell(ctx, "Transpoz Aᵀ", &analysis.transpose.to_latex());
                                }
                                if ui.small_button("+ RREF (Gauss-Jordan)").clicked() {
                                    self.add_cell(ctx, "RREF(A)", &analysis.rref.to_latex());
                                }
                                if let Some(ref inv) = analysis.inverse {
                                    if ui.small_button("+ Ters Matris (A⁻¹)").clicked() {
                                        self.add_cell(ctx, "Ters Matris A⁻¹", &inv.to_latex());
                                    }
                                }
                            });
                        });
                }
            }
        }

        ui.add_space(10.0);
        ui.separator();
        ui.label(RichText::new("📈 Canlı 2D Fonksiyon Grafiği").strong());
        ui.add_space(4.0);
        self.plotter
            .show(ui, report.expr.as_ref(), &self.variables, self.dark_mode);
    }

    fn render_worksheet_panel(&mut self, ctx: &egui::Context, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label(RichText::new("📓 Canlı Hesap Sayfası (Mathcad / SMath Modu)").strong());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("+ Satır").clicked() {
                    self.worksheet.add_row("Yeni", "", None);
                }
                if ui.small_button("Demo Yükle").clicked() {
                    self.worksheet = MathWorksheet::demo_engineering();
                    self.set_status(ctx, "Mühendislik demo hesap sayfası yüklendi!");
                }
            });
        });
        ui.label(
            RichText::new(
                "Üst satırdaki bir değişkeni (örn. v = 12 m/s) değiştirin; alttaki tüm bağlı formüller birimleriyle birlikte anında yeniden hesaplanır.",
            )
            .small()
            .weak(),
        );
        ui.add_space(6.0);

        let mut modified = false;
        let mut remove_idx: Option<usize> = None;
        let row_count = self.worksheet.rows.len();

        for idx in 0..row_count {
            let id = self.worksheet.rows[idx].id;
            ui.push_id(id, |ui| {
                egui::Frame::group(ui.style())
                    .corner_radius(CornerRadius::same(7))
                    .inner_margin(egui::Margin::same(7))
                    .show(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(format!("#{}", idx + 1)).monospace().small().weak());
                            let tr = ui.add(
                                egui::TextEdit::singleline(&mut self.worksheet.rows[idx].title)
                                    .frame(false)
                                    .desired_width(130.0)
                                    .hint_text("Başlık"),
                            );
                            if tr.has_focus() {
                                self.inspector_text_focused = true;
                            }
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if row_count > 1 && ui.small_button("🗑").clicked() {
                                    remove_idx = Some(idx);
                                }
                                let mut unit_buf = self.worksheet.rows[idx]
                                    .target_unit
                                    .clone()
                                    .unwrap_or_default();
                                let ur = ui.add(
                                    egui::TextEdit::singleline(&mut unit_buf)
                                        .desired_width(58.0)
                                        .hint_text("birim"),
                                );
                                if ur.has_focus() {
                                    self.inspector_text_focused = true;
                                }
                                if ur.changed() {
                                    self.worksheet.rows[idx].target_unit = if unit_buf.trim().is_empty() {
                                        None
                                    } else {
                                        Some(unit_buf)
                                    };
                                    modified = true;
                                }
                                ui.label(RichText::new("→").small().weak());
                            });
                        });

                        let ir = ui.add(
                            egui::TextEdit::singleline(&mut self.worksheet.rows[idx].input)
                                .font(FontId::monospace(13.0))
                                .desired_width(f32::INFINITY)
                                .hint_text("örn: E = 0.5 * m * v^2  veya  f(x) = x^2 + 1"),
                        );
                        if ir.has_focus() {
                            self.inspector_text_focused = true;
                        }
                        if ir.changed() {
                            modified = true;
                        }

                        let res_text = &self.worksheet.rows[idx].display_result;
                        if !res_text.is_empty() {
                            let is_err = res_text.starts_with("Hata:");
                            ui.label(
                                RichText::new(format!("⇒ {}", res_text))
                                    .monospace()
                                    .strong()
                                    .color(if is_err {
                                        Color32::from_rgb(248, 113, 113)
                                    } else {
                                        Color32::from_rgb(52, 211, 153)
                                    }),
                            );
                        }
                    });
                ui.add_space(4.0);
            });
        }

        if let Some(idx) = remove_idx {
            self.worksheet.remove_row(idx);
        } else if modified {
            self.worksheet.recalculate();
        }
    }

    fn render_formats_panel(&mut self, ctx: &egui::Context, ui: &mut Ui) {
        // Show active OpenType MATH font engine info
        let ot_font = OpenTypeMathFont::load_system_math_font();
        egui::Frame::group(ui.style())
            .corner_radius(CornerRadius::same(7))
            .inner_margin(egui::Margin::same(8))
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                if let Some(ref f) = ot_font {
                    ui.label(
                        RichText::new(format!(
                            "✒ OpenType MATH Motoru: {} ({})",
                            f.font_name(),
                            if f.has_math_table() {
                                "MATH tablosu aktif"
                            } else {
                                "Standart OpenType"
                            }
                        ))
                        .small()
                        .strong()
                        .color(Color32::from_rgb(52, 211, 153)),
                    );
                } else {
                    ui.label(RichText::new("✒ Varsayılan TeX Metrikleri Aktif").small().weak());
                }

                ui.add_space(4.0);
                ui.horizontal_wrapped(|ui| {
                    ui.checkbox(&mut self.png_transparent, "Şeffaf PNG");
                    ui.label(RichText::new("DPI:").small());
                    ui.selectable_value(&mut self.png_dpi, 150.0, "150");
                    ui.selectable_value(&mut self.png_dpi, 300.0, "300");
                    ui.selectable_value(&mut self.png_dpi, 600.0, "600");
                });

                ui.add_space(4.0);
                ui.horizontal_wrapped(|ui| {
                    if ui.button("🖼 Yüksek DPI PNG Kaydet").clicked() {
                        let root = &self.active_editor().root;
                        let layout = if let Some(ref f) = ot_font {
                            layout_math(root, f, 44.0, None, false)
                        } else {
                            layout_math(root, &DefaultMetrics, 44.0, None, false)
                        };
                        let bg = if self.png_transparent { None } else { Some("#ffffff") };
                        match render_png(&layout, ot_font.as_ref(), "#111827", bg, 18.0, self.png_dpi) {
                            Ok(bytes) => {
                                let _ = std::fs::create_dir_all("exports");
                                let fname = format!("exports/formula_{}.png", self.active_cell + 1);
                                match std::fs::write(&fname, &bytes) {
                                    Ok(()) => self.set_status(
                                        ctx,
                                        format!("PNG kaydedildi: {} ({:.0} DPI)", fname, self.png_dpi),
                                    ),
                                    Err(e) => self.set_status(ctx, format!("PNG yazma hatası: {}", e)),
                                }
                            }
                            Err(e) => self.set_status(ctx, e),
                        }
                    }
                    if ui.button("📄 Vektör PDF Kaydet").clicked() {
                        let root = &self.active_editor().root;
                        let layout = if let Some(ref f) = ot_font {
                            layout_math(root, f, 44.0, None, false)
                        } else {
                            layout_math(root, &DefaultMetrics, 44.0, None, false)
                        };
                        match render_pdf(&layout, ot_font.as_ref(), "#111827", Some("#ffffff"), 18.0) {
                            Ok(bytes) => {
                                let _ = std::fs::create_dir_all("exports");
                                let fname = format!("exports/formula_{}.pdf", self.active_cell + 1);
                                match std::fs::write(&fname, &bytes) {
                                    Ok(()) => {
                                        self.set_status(ctx, format!("Vektör PDF kaydedildi: {}", fname))
                                    }
                                    Err(e) => self.set_status(ctx, format!("PDF yazma hatası: {}", e)),
                                }
                            }
                            Err(e) => self.set_status(ctx, e),
                        }
                    }
                    if ui.button("📋 Zengin HTML+MathML").clicked() {
                        let html = to_clipboard_html_mathml(&self.active_editor().root);
                        ctx.copy_text(html);
                        self.set_status(ctx, "Zengin HTML+MathML panoya kopyalandı!");
                    }
                });
            });
        ui.add_space(8.0);

        ui.horizontal(|ui| {
            ui.label(RichText::new("LaTeX (Çift Yönlü Düzenlenebilir)").strong());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("Kopyala").clicked() {
                    ctx.copy_text(self.raw_latex_buf.clone());
                    self.set_status(ctx, "LaTeX kopyalandı!");
                }
            });
        });
        let resp = ui.add(
            egui::TextEdit::multiline(&mut self.raw_latex_buf)
                .font(FontId::monospace(13.0))
                .desired_width(f32::INFINITY)
                .desired_rows(4),
        );
        self.raw_latex_focused = resp.has_focus();
        if resp.changed() {
            let ltx = self.raw_latex_buf.clone();
            self.active_editor_mut().set_latex(&ltx);
        }

        ui.add_space(10.0);
        let root = &self.active_editor().root;
        let omml_code = to_omml(root);
        let mathml_code = to_mathml(root);
        let typst_code = to_typst(root);
        let ascii_code = to_asciimath(root);
        let svg_layout = if let Some(ref f) = ot_font {
            layout_math(root, f, 32.0, None, false)
        } else {
            layout_math(root, &DefaultMetrics, 32.0, None, false)
        };
        let svg_code = render_svg(&svg_layout, "#111827", Some("#ffffff"), 12.0);

        let mut copied: Option<String> = None;
        let mut copy_block = |title: &str, hint: &str, mut code: String, rows: usize| {
            ui.horizontal(|ui| {
                ui.label(RichText::new(title).strong());
                if !hint.is_empty() {
                    ui.label(RichText::new(hint).small().weak());
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("Kopyala").clicked() {
                        ctx.copy_text(code.clone());
                        copied = Some(title.to_string());
                    }
                });
            });
            ui.add(
                egui::TextEdit::multiline(&mut code)
                    .font(FontId::monospace(12.0))
                    .desired_width(f32::INFINITY)
                    .desired_rows(rows)
                    .interactive(true),
            );
            ui.add_space(8.0);
        };

        let lean_thm = rustmath_core::generate_lean4_theorem(
            &self.active_editor().root,
            "rustmath_thm",
        );
        copy_block(
            "Lean 4 / Mathlib Teorem",
            "Doğrudan Lean 4 derleyicisine yapıştırılabilir kanıt şablonu",
            lean_thm,
            4,
        );
        copy_block(
            "Microsoft Word (Native OMML)",
            "Word .docx / Office Math XML biçimi",
            omml_code,
            4,
        );
        copy_block(
            "Microsoft Word (MathML)",
            "Word'e doğrudan Ctrl+V ile denklem olarak yapışır",
            mathml_code,
            4,
        );
        copy_block("Typst Math", "", typst_code, 3);
        copy_block("AsciiMath", "", ascii_code, 2);
        copy_block("SVG Kaynak Kodu", "", svg_code, 4);

        if let Some(t) = copied {
            self.set_status(ctx, format!("{} panoya kopyalandı!", t));
        }
    }
}

impl eframe::App for RustMathApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let pal = StudioPalette::from_dark_mode(self.dark_mode);
        let mut visuals = if self.dark_mode {
            egui::Visuals::dark()
        } else {
            let mut v = egui::Visuals::light();
            // Warm parchment paper surface matching Datenburg Definitions (`sheet_input.css`)
            v.panel_fill = Color32::from_rgb(245, 243, 238);
            v.window_fill = Color32::from_rgb(252, 251, 248);
            v.extreme_bg_color = Color32::WHITE;
            v.faint_bg_color = Color32::from_rgb(239, 236, 229);
            v.widgets.noninteractive.fg_stroke.color = Color32::from_rgb(41, 37, 36);
            v.widgets.inactive.bg_fill = Color32::from_rgb(255, 255, 255);
            v.widgets.inactive.bg_stroke = Stroke::new(1.0, Color32::from_rgb(184, 178, 168));
            v.widgets.hovered.bg_fill = Color32::from_rgb(255, 251, 235);
            v.widgets.hovered.bg_stroke = Stroke::new(1.0, Color32::from_rgb(180, 83, 9));
            v.selection.bg_fill = Color32::from_rgb(253, 230, 138);
            v.selection.stroke = Stroke::new(1.0, Color32::from_rgb(180, 83, 9));
            v
        };
        visuals.widgets.inactive.corner_radius = CornerRadius::same(4);
        visuals.widgets.hovered.corner_radius = CornerRadius::same(4);
        visuals.widgets.active.corner_radius = CornerRadius::same(4);
        visuals.window_corner_radius = CornerRadius::same(6);
        visuals.menu_corner_radius = CornerRadius::same(6);
        ctx.set_visuals(visuals);

        self.render_top_bar(ctx);
        self.render_inspector(ctx);

        // Bottom Live Output Strip (always visible — super handy in Mini Mode!)
        egui::TopBottomPanel::bottom("status_bar")
            .frame(
                egui::Frame::side_top_panel(&ctx.style())
                    .fill(pal.shell_bg)
                    .stroke(Stroke::new(1.0, pal.panel_border))
                    .inner_margin(egui::Margin::symmetric(10, 6)),
            )
            .show(ctx, |ui| {
                let live_output = generate_code(&self.active_editor().root, self.target_lang);
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(format!("{}:", self.target_lang.display_name()))
                            .strong()
                            .small()
                            .color(pal.accent),
                    );
                    let preview = if live_output.chars().count() > 100 {
                        let truncated: String = live_output.chars().take(100).collect();
                        format!("{}…", truncated)
                    } else {
                        live_output
                    };
                    ui.label(RichText::new(preview).monospace().small().color(pal.fg));

                    if let Some((msg, until)) = &self.status_msg {
                        if ctx.input(|i| i.time) < *until {
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    ui.label(
                                        RichText::new(msg)
                                            .small()
                                            .strong()
                                            .color(Color32::from_rgb(22, 101, 52)),
                                    );
                                },
                            );
                        }
                    } else {
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(
                                RichText::new(format!(
                                    "LaTeX: {} karakter  |  {}",
                                    to_latex(&self.active_editor().root).len(),
                                    if self.active_editor().is_in_command_mode() {
                                        "Komut Modu (\\...)"
                                    } else {
                                        "Ctrl+Enter = Hedef Formatta Kopyala"
                                    }
                                ))
                                .small()
                                .color(pal.fg_muted),
                            );
                        });
                    }
                });
            });

        // Central Datenburg Definitions-style Paper Equation Workspace
        egui::CentralPanel::default()
            .frame(
                egui::Frame::central_panel(&ctx.style())
                    .fill(pal.shell_bg)
                    .inner_margin(egui::Margin::symmetric(16, 12)),
            )
            .show(ctx, |ui| {
                let theme = CanvasTheme::from_dark_mode(self.dark_mode);
                let font_size = (30.0 * self.zoom).clamp(18.0, 68.0);
                let mut delete_idx: Option<usize> = None;
                let mut duplicate_idx: Option<usize> = None;
                let mut active_modified = false;
                let mut quick_copy = false;
                let mut title_focused = false;

                if self.mini_mode {
                    // Sleek single-cell floating paper editor for cross-app formula input
                    let idx = self.active_cell;
                    let inter = show_math_canvas(
                        ui,
                        "mini_cell",
                        &mut self.cells[idx].editor,
                        font_size,
                        true,
                        !self.raw_latex_focused,
                        &theme,
                        (ui.available_height() - 40.0).max(96.0),
                    );
                    if inter.modified {
                        active_modified = true;
                    }
                    if inter.quick_copy_requested {
                        quick_copy = true;
                    }
                    ui.add_space(6.0);
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing = egui::vec2(4.0, 4.0);
                        if definitions_control_btn(ui, "A−", "Küçült", Vec2::new(26.0, 24.0), true, &pal).clicked() {
                            self.zoom = (self.zoom - 0.1).max(0.7);
                        }
                        if definitions_control_btn(ui, &format!("{}%", (self.zoom * 100.0).round() as i32), "100% sıfırla", Vec2::new(40.0, 24.0), true, &pal).clicked() {
                            self.zoom = 1.0;
                        }
                        if definitions_control_btn(ui, "A+", "Büyüt", Vec2::new(26.0, 24.0), true, &pal).clicked() {
                            self.zoom = (self.zoom + 0.1).min(2.0);
                        }
                        ui.add_space(4.0);
                        if definitions_control_btn(ui, "x₂", "Alt indis (_)", Vec2::new(28.0, 24.0), true, &pal).clicked() {
                            self.active_editor_mut().insert_script(false);
                            active_modified = true;
                        }
                        if definitions_control_btn(ui, "x²", "Üs (^)", Vec2::new(28.0, 24.0), true, &pal).clicked() {
                            self.active_editor_mut().insert_script(true);
                            active_modified = true;
                        }
                        ui.menu_button("☰", |ui| {
                            self.render_structures_menu(ctx, ui, &pal);
                        });
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if definitions_accent_btn(ui, "Uygula / Kopyala", "Hedef formatta panoya kopyala", false, 84.0, 24.0, &pal).clicked() {
                                quick_copy = true;
                            }
                            if definitions_control_btn(ui, "Temizle", "Denklemi temizle", Vec2::new(56.0, 24.0), true, &pal).clicked() {
                                self.active_editor_mut().clear();
                                active_modified = true;
                            }
                        });
                    });
                } else {
                    ScrollArea::vertical()
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            let idx = self.active_cell;
                            let cell_count = self.cells.len();

                            // --- ZONE 1: Compact Context Header (Green `+ Değişken ▾` + Cell Tabs + Live Value) ---
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing = egui::vec2(6.0, 4.0);

                                // Green `Add Parameter ▾` pill matching Datenburg Definitions
                                let param_resp = definitions_accent_btn(
                                    ui,
                                    "+ Değişken ▾",
                                    "Tanımlı değişken veya sabit ekle",
                                    true,
                                    96.0,
                                    26.0,
                                    &pal,
                                );
                                let param_menu_id = ui.make_persistent_id("definitions_add_param_menu");
                                if param_resp.clicked() {
                                    ui.memory_mut(|m| m.toggle_popup(param_menu_id));
                                }
                                egui::popup_below_widget(
                                    ui,
                                    param_menu_id,
                                    &param_resp,
                                    egui::PopupCloseBehavior::CloseOnClick,
                                    |ui| {
                                        ui.set_min_width(180.0);
                                        ui.label(RichText::new("Tanımlı Değişkenler").strong().small());
                                        let mut var_names: Vec<String> =
                                            self.variables.keys().cloned().collect();
                                        var_names.sort();
                                        for name in var_names {
                                            let val = self.variables.get(&name).copied().unwrap_or(0.0);
                                            if ui
                                                .button(format!("{}   (= {})", name, format_result(val)))
                                                .clicked()
                                            {
                                                self.active_editor_mut().paste_latex(&name);
                                                active_modified = true;
                                            }
                                        }
                                        ui.separator();
                                        ui.label(RichText::new("Hızlı Sabitler").strong().small());
                                        for (lbl, cmd) in [
                                            ("π  (pi)", "pi"),
                                            ("θ  (theta)", "theta"),
                                            ("σ  (sigma)", "sigma"),
                                            ("α  (alpha)", "alpha"),
                                            ("Δ  (Delta)", "Delta"),
                                        ] {
                                            if ui.button(lbl).clicked() {
                                                self.active_editor_mut().insert_command(cmd);
                                                active_modified = true;
                                            }
                                        }
                                    },
                                );

                                // Editable cell title
                                let title_resp = ui.add(
                                    egui::TextEdit::singleline(&mut self.cells[idx].title)
                                        .frame(false)
                                        .desired_width(210.0)
                                        .font(FontId::proportional(13.0)),
                                );
                                if title_resp.has_focus() {
                                    title_focused = true;
                                }

                                // Live numeric & exact rational result badge
                                let rep = analyze_mathlist(
                                    &self.cells[idx].editor.root,
                                    &self.variables,
                                );
                                let exact_rat = rep.expr.as_ref().and_then(|ex| {
                                    let rvars: HashMap<String, rustmath_core::Rational> = self
                                        .variables
                                        .iter()
                                        .filter_map(|(k, &v)| {
                                            rustmath_core::Rational::from_f64_exact(v)
                                                .map(|r| (k.clone(), r))
                                        })
                                        .collect();
                                    rustmath_core::eval_exact_rational(ex, &rvars)
                                });
                                if let Some(det) = rep.matrix_determinant {
                                    ui.label(
                                        RichText::new(format!("det = {}", format_result(det)))
                                            .monospace()
                                            .small()
                                            .strong()
                                            .color(Color32::from_rgb(22, 101, 52)),
                                    );
                                } else if let Some(rat) = exact_rat.filter(|r| !r.is_integer()) {
                                    ui.label(
                                        RichText::new(format!(
                                            "= {}  ({})",
                                            rat,
                                            format_result(rat.to_f64())
                                        ))
                                        .monospace()
                                        .small()
                                        .strong()
                                        .color(Color32::from_rgb(22, 101, 52)),
                                    );
                                } else if let Some(v) = rep.numeric_value {
                                    ui.label(
                                        RichText::new(format!("= {}", format_result(v)))
                                            .monospace()
                                            .small()
                                            .strong()
                                            .color(Color32::from_rgb(22, 101, 52)),
                                    );
                                }

                                // Cell switcher pills on the right
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    if definitions_control_btn(ui, "+", "Yeni denklem hücresi ekle", Vec2::new(24.0, 24.0), true, &pal).clicked() {
                                        let next_n = self.cells.len() + 1;
                                        self.add_cell(ctx, format!("Denklem {}", next_n), "");
                                    }
                                    if cell_count > 1
                                        && definitions_control_btn(ui, "🗑", "Aktif hücreyi sil", Vec2::new(26.0, 24.0), true, &pal).clicked()
                                    {
                                        delete_idx = Some(idx);
                                    }
                                    if definitions_control_btn(ui, "⧉", "Aktif hücreyi çoğalt", Vec2::new(26.0, 24.0), true, &pal).clicked() {
                                        duplicate_idx = Some(idx);
                                    }
                                    for c_i in (0..cell_count).rev() {
                                        let selected = c_i == self.active_cell;
                                        let lbl = format!("{}", c_i + 1);
                                        let btn_resp = if selected {
                                            definitions_accent_btn(ui, &lbl, &self.cells[c_i].title, false, 24.0, 24.0, &pal)
                                        } else {
                                            definitions_control_btn(ui, &lbl, &self.cells[c_i].title, Vec2::new(24.0, 24.0), true, &pal)
                                        };
                                        if btn_resp.clicked() && !selected {
                                            self.active_cell = c_i;
                                            self.cas_output_latex = None;
                                            self.sync_raw_from_active(ctx);
                                        }
                                    }
                                });
                            });

                            ui.add_space(6.0);

                            // --- ZONE 2: Clean White Paper Equation Input Box ---
                            let active_idx = self.active_cell;
                            let capture_kb = !self.raw_latex_focused
                                && !self.inspector_text_focused
                                && !title_focused;
                            let inter = show_math_canvas(
                                ui,
                                &format!("definitions_cell_{}", active_idx),
                                &mut self.cells[active_idx].editor,
                                font_size,
                                true,
                                capture_kb,
                                &theme,
                                136.0,
                            );
                            if inter.modified {
                                active_modified = true;
                            }
                            if inter.quick_copy_requested {
                                quick_copy = true;
                            }

                            ui.add_space(6.0);

                            // Live LaTeX diagnostics strip (with 1-click suggestion fix)
                            let live_diags = rustmath_core::diagnose_latex(&self.raw_latex_buf);
                            if let Some(first_diag) = live_diags.first() {
                                let is_err = first_diag.severity
                                    == rustmath_core::DiagnosticSeverity::Error;
                                let col = if is_err {
                                    Color32::from_rgb(220, 38, 38)
                                } else {
                                    Color32::from_rgb(180, 83, 9)
                                };
                                ui.horizontal(|ui| {
                                    ui.label(
                                        RichText::new(format!(
                                            "{} {}",
                                            if is_err { "⚠" } else { "ℹ" },
                                            first_diag.message
                                        ))
                                        .size(11.5)
                                        .color(col),
                                    );
                                    if let Some(ref sug) = first_diag.suggestion {
                                        if sug.starts_with('\\')
                                            && first_diag.start < first_diag.end
                                            && first_diag.end <= self.raw_latex_buf.len()
                                            && ui.small_button(format!("Düzelt → {}", sug)).clicked()
                                        {
                                            self.raw_latex_buf.replace_range(
                                                first_diag.start..first_diag.end,
                                                sug,
                                            );
                                            let parsed = rustmath_core::parse_auto(&self.raw_latex_buf);
                                            self.active_editor_mut().root = parsed;
                                            active_modified = true;
                                        }
                                    }
                                });
                            }

                            // --- ZONE 3: Compact Definitions Control Strip directly below Equation Box ---
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing = egui::vec2(4.0, 4.0);

                                // Font scale controls: [A−] [100%] [A+]
                                if definitions_control_btn(ui, "A−", "Yazı boyutunu küçült", Vec2::new(28.0, 26.0), true, &pal).clicked() {
                                    self.zoom = (self.zoom - 0.1).max(0.7);
                                }
                                let pct_str = format!("{}%", (self.zoom * 100.0).round() as i32);
                                if definitions_control_btn(ui, &pct_str, "Varsayılan boyuta dön (100%)", Vec2::new(42.0, 26.0), true, &pal).clicked() {
                                    self.zoom = 1.0;
                                }
                                if definitions_control_btn(ui, "A+", "Yazı boyutunu büyüt", Vec2::new(28.0, 26.0), true, &pal).clicked() {
                                    self.zoom = (self.zoom + 0.1).min(2.0);
                                }

                                ui.add_space(6.0);

                                // Quick script & structures cluster: [x₂] [x²] [xᵢⁿ] [☰]
                                if definitions_control_btn(ui, "x₂", "Alt indis (_)", Vec2::new(30.0, 26.0), true, &pal).clicked() {
                                    self.active_editor_mut().insert_script(false);
                                    active_modified = true;
                                }
                                if definitions_control_btn(ui, "x²", "Üs (^)", Vec2::new(30.0, 26.0), true, &pal).clicked() {
                                    self.active_editor_mut().insert_script(true);
                                    active_modified = true;
                                }
                                if definitions_control_btn(ui, "xᵢⁿ", "Alt indis + Üs şablonu", Vec2::new(34.0, 26.0), true, &pal).clicked() {
                                    self.active_editor_mut().insert_template_latex(r"\square_{\square}^{\square}");
                                    active_modified = true;
                                }

                                ui.menu_button(
                                    RichText::new(" ☰ Yapılar ▾ ").size(11.5).strong(),
                                    |ui| {
                                        self.render_structures_menu(ctx, ui, &pal);
                                    },
                                );

                                // Quick Piecewise gallery trigger right in the control strip
                                ui.menu_button(
                                    RichText::new(" { Parçalı ▾ ").size(11.5).strong(),
                                    |ui| {
                                        self.render_piecewise_gallery(ctx, ui, &pal);
                                    },
                                );

                                // Right-aligned actions: [⤢] [Temizle] [Uygula] [↶ Geri Al] [Araçlar]
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    let tools_lbl = if self.show_math_tools { "Araçlar ▾" } else { "Araçlar ▸" };
                                    if definitions_control_btn(ui, tools_lbl, "Matematik Araçları panelini aç/kapat", Vec2::new(66.0, 26.0), true, &pal).clicked() {
                                        self.show_math_tools = !self.show_math_tools;
                                    }

                                    let can_undo = self.active_editor().can_undo();
                                    if definitions_control_btn(ui, "↶ Geri Al", "Geri Al (Ctrl+Z)", Vec2::new(66.0, 26.0), can_undo, &pal).clicked() {
                                        self.active_editor_mut().undo();
                                        active_modified = true;
                                    }

                                    if definitions_accent_btn(
                                        ui,
                                        "Uygula",
                                        "Hedef formatta panoya kopyala (Ctrl+Enter)",
                                        false,
                                        62.0,
                                        26.0,
                                        &pal,
                                    )
                                    .clicked()
                                    {
                                        quick_copy = true;
                                    }

                                    if definitions_control_btn(ui, "Temizle", "Denklemi temizle", Vec2::new(56.0, 26.0), true, &pal).clicked() {
                                        self.active_editor_mut().clear();
                                        active_modified = true;
                                    }

                                    if definitions_control_btn(ui, "⤢", "Boyutu sığdır (100%)", Vec2::new(28.0, 26.0), true, &pal).clicked() {
                                        self.zoom = 1.0;
                                    }
                                });
                            });

                            ui.add_space(10.0);

                            // --- ZONE 4: Collapsible Categorized "Math Tools" Paper Panel ---
                            if self.show_math_tools {
                                self.render_definitions_math_tools(ctx, ui, &pal);
                            }

                            ui.add_space(16.0);
                        });
                }

                if active_modified {
                    self.sync_raw_from_active(ctx);
                }
                if quick_copy {
                    self.copy_in_target_format(ctx, true);
                }
                if let Some(idx) = duplicate_idx {
                    let title = format!("{} (Kopya)", self.cells[idx].title);
                    let ltx = self.cells[idx].editor.to_latex();
                    self.cells.insert(idx + 1, MathCell::new(title, &ltx));
                    self.active_cell = idx + 1;
                    self.sync_raw_from_active(ctx);
                }
                if let Some(idx) = delete_idx {
                    if self.cells.len() > 1 {
                        self.cells.remove(idx);
                        if self.active_cell >= self.cells.len() {
                            self.active_cell = self.cells.len() - 1;
                        }
                        self.sync_raw_from_active(ctx);
                    }
                }
            });
    }
}

fn format_result(v: f64) -> String {
    if !v.is_finite() {
        return format!("{}", v);
    }
    if (v - v.round()).abs() < 1e-10 && v.abs() < 1e12 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}
