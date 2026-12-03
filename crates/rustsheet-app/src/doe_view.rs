use std::collections::BTreeMap;

use egui::{Align2, Color32, CornerRadius, FontId, Pos2, Rect, Sense, Stroke, Ui, Vec2};
use rustsheet_core::{
    generate_doe_matrix, DoeConfig, DoeFactor, DoeMatrix, DoeMethod, DoeResponseColumn, FactorKind,
    NumericLevelMode, Workbook,
};

use crate::theme::{pill_button, SheetPalette};

/// State for the RustMech-style Experiment Matrix (Deney Matrisi / DoE / LHS) tab.
pub struct DoeTabState {
    pub config: DoeConfig,
    pub matrix: Option<DoeMatrix>,
    pub last_error: Option<String>,
    pub dirty: bool,
    // Inline "Add Parameter" inputs
    pub new_param_group: String,
    pub new_param_name: String,
    pub new_param_unit: String,
    pub new_param_kind: FactorKind,
    pub new_param_choices: String,
    // Inline "Add Response" inputs
    pub new_resp_name: String,
    pub new_resp_unit: String,
    pub new_resp_formula: String,
    // Design-space 2D scatter preview axes
    pub plot_x_idx: usize,
    pub plot_y_idx: usize,
    // Show Rename rule panel
    pub show_rename_panel: bool,
}

impl Default for DoeTabState {
    fn default() -> Self {
        let config = DoeConfig::preset_rustmech_tpms();
        let matrix = generate_doe_matrix(&config).ok();
        Self {
            config,
            matrix,
            last_error: None,
            dirty: false,
            new_param_group: "Yapı (Structure)".into(),
            new_param_name: String::new(),
            new_param_unit: String::new(),
            new_param_kind: FactorKind::Float,
            new_param_choices: "Tip A, Tip B, Tip C".into(),
            new_resp_name: String::new(),
            new_resp_unit: String::new(),
            new_resp_formula: String::new(),
            plot_x_idx: 0,
            plot_y_idx: 1,
            show_rename_panel: false,
        }
    }
}

impl DoeTabState {
    pub fn regenerate(&mut self) {
        match generate_doe_matrix(&self.config) {
            Ok(mat) => {
                self.matrix = Some(mat);
                self.last_error = None;
                self.dirty = false;
            }
            Err(e) => {
                self.last_error = Some(e);
            }
        }
    }
}

/// Actions sent back to the main app when user exports the generated matrix into the workbook.
#[derive(Default)]
pub struct DoeTabAction {
    pub switch_to_sheet: bool,
    pub status_message: Option<String>,
}

/// Render the RustMech-style 3-panel Experiment Matrix Studio (Parameters | Variable Settings | Matrix Preview).
pub fn show_doe_tab(
    ui: &mut Ui,
    pal: &SheetPalette,
    wb: &mut Workbook,
    state: &mut DoeTabState,
) -> DoeTabAction {
    let mut action = DoeTabAction::default();

    // ── Top Operation & Method Bar (mirrors RustMech DoENavigation + Presets + Rename + Apply) ──
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new("Yöntem:").strong());
        for &method in DoeMethod::ALL {
            let active = state.config.method == method;
            if pill_button(ui, pal, method.short_label(), active, None)
                .on_hover_text(format!("{}\n{}", method.label_tr(), method.description_tr()))
                .clicked()
            {
                state.config.method = method;
                state.dirty = true;
                state.regenerate();
            }
        }

        ui.separator();
        ui.menu_button("📋 Hazır Şablonlar ▾", |ui| {
            if ui.button("RustMech — TPMS / Kafes (Mekanik)").clicked() {
                state.config = DoeConfig::preset_rustmech_tpms();
                state.regenerate();
                ui.close_menu();
            }
            if ui.button("RustMech — Akış & Termal (CFD / CHT — LHS)").clicked() {
                state.config = DoeConfig::preset_rustmech_cfd();
                state.regenerate();
                ui.close_menu();
            }
            if ui.button("Proses Optimizasyonu (RSM / CCD)").clicked() {
                state.config = DoeConfig::preset_process_rsm();
                state.regenerate();
                ui.close_menu();
            }
        });

        if pill_button(ui, pal, "🏷 Adlandırma (Rename)", state.show_rename_panel, None).clicked() {
            state.show_rename_panel = !state.show_rename_panel;
        }

        // Live estimated run count badge
        match state.config.estimated_runs() {
            Ok(n) => {
                ui.label(
                    egui::RichText::new(format!("  •  Tahmini: {n} deney"))
                        .strong()
                        .color(pal.blue),
                );
            }
            Err(e) => {
                ui.label(egui::RichText::new(format!("  ⚠ {e}")).color(pal.red));
            }
        }

        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if pill_button(ui, pal, "📊 Excel Sayfasına Aktar", false, Some(pal.green)).clicked() {
                state.regenerate();
                if let Some(mat) = &state.matrix {
                    let sheet = mat.to_sheet(
                        state.config.sheet_name.clone(),
                        state.config.add_summary_formulas,
                    );
                    let sheet_idx = wb.add_existing_sheet(sheet);
                    let created_name = wb.sheets[sheet_idx].name.clone();
                    action.switch_to_sheet = true;
                    action.status_message = Some(format!(
                        "'{}' sayfası {} deney satırı ve özet formülleriyle oluşturuldu.",
                        created_name,
                        mat.rows.len()
                    ));
                }
            }
            if pill_button(ui, pal, "⚡ Matrisi Oluştur", false, Some(pal.blue)).clicked() {
                state.regenerate();
            }
        });
    });

    // Optional collapsible Rename / Sample Naming Rule strip (just like RustMech Rename dialog)
    if state.show_rename_panel {
        egui::Frame::group(ui.style())
            .fill(pal.shell_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(egui::RichText::new("Örnek Adlandırma Kuralı:").strong());
                    ui.label("Ön Ek:");
                    if ui
                        .add(
                            egui::TextEdit::singleline(&mut state.config.test_prefix)
                                .desired_width(80.0)
                                .hint_text("ör. TPMS"),
                        )
                        .changed()
                    {
                        state.dirty = true;
                    }
                    ui.separator();
                    ui.label("Ada dahil parametreler (boş = tüm değişkenler):");
                    let all_names: Vec<String> = state
                        .config
                        .factors
                        .iter()
                        .filter(|f| f.varying)
                        .map(|f| f.name.clone())
                        .collect();
                    for name in all_names {
                        let mut included = state.config.naming_rule.contains(&name);
                        if ui.checkbox(&mut included, &name).changed() {
                            if included {
                                state.config.naming_rule.push(name);
                            } else {
                                state.config.naming_rule.retain(|n| n != &name);
                            }
                            state.dirty = true;
                            state.regenerate();
                        }
                    }
                    if !state.config.naming_rule.is_empty() && ui.small_button("Sıfırla").clicked() {
                        state.config.naming_rule.clear();
                        state.regenerate();
                    }
                });
                if let Some(mat) = &state.matrix {
                    let preview: Vec<&str> =
                        mat.rows.iter().take(4).map(|r| r.sample_name.as_str()).collect();
                    ui.horizontal(|ui| {
                        ui.label(
                            egui::RichText::new(format!("Önizleme: {}", preview.join("  |  ")))
                                .monospace()
                                .color(pal.text_muted),
                        );
                        if mat.has_duplicate_names {
                            ui.label(
                                egui::RichText::new(" ⚠ Bazı örnek adları tekrarlanıyor!")
                                    .color(pal.red)
                                    .strong(),
                            );
                        }
                    });
                }
            });
    }

    if let Some(err) = &state.last_error {
        ui.label(egui::RichText::new(format!("Hata: {err}")).color(pal.red).strong());
    }

    ui.separator();

    // ── Main 3-Panel Split (RustMech layout: Parameters | Variable Settings | Matrix Preview) ──
    let avail_w = ui.available_width();
    let avail_h = ui.available_height().max(320.0);
    let left_w = (avail_w * 0.29).clamp(270.0, 380.0);
    let mid_w = (avail_w * 0.28).clamp(260.0, 370.0);
    let right_w = (avail_w - left_w - mid_w - 20.0).max(280.0);

    ui.horizontal_top(|ui| {
        // ═══════════════════════════════════════════════════════════
        // PANEL 1 (LEFT): Grouped Parameters & Fixed Values + Outputs
        // ═══════════════════════════════════════════════════════════
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(left_w);
                ui.set_min_height(avail_h - 10.0);
                ui.set_max_height(avail_h - 10.0);
                ui.label(
                    egui::RichText::new("1. Parametreler & Sabit Değerler")
                        .strong()
                        .size(13.0),
                );
                ui.label(
                    egui::RichText::new("Değişken kutusunu (✓) işaretleyerek matrise dahil edin.")
                        .size(11.0)
                        .color(pal.text_muted),
                );
                ui.separator();

                egui::ScrollArea::vertical()
                    .id_salt("doe_params_scroll")
                    .show(ui, |ui| {
                        // Group indices preserving order
                        let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                        for (idx, f) in state.config.factors.iter().enumerate() {
                            groups.entry(f.group.clone()).or_default().push(idx);
                        }
                        let mut remove_factor = None;
                        let mut changed = false;

                        for (group_name, indices) in groups {
                            egui::CollapsingHeader::new(egui::RichText::new(&group_name).strong())
                                .default_open(true)
                                .show(ui, |ui| {
                                    for fi in indices {
                                        let f = &mut state.config.factors[fi];
                                        ui.horizontal(|ui| {
                                            if ui
                                                .checkbox(&mut f.varying, "")
                                                .on_hover_text("Değişken (Matriste tara)")
                                                .changed()
                                            {
                                                changed = true;
                                            }
                                            let lbl = f.header_label();
                                            ui.add_sized(
                                                [110.0, 20.0],
                                                egui::Label::new(
                                                    egui::RichText::new(lbl).strong(),
                                                )
                                                .truncate(),
                                            );
                                            ui.add_enabled_ui(!f.varying, |ui| {
                                                if f.kind == FactorKind::Categorical {
                                                    egui::ComboBox::from_id_salt(("doe_fix_c", fi))
                                                        .width(86.0)
                                                        .selected_text(&f.fixed_value)
                                                        .show_ui(ui, |ui| {
                                                            for ch in &f.choices {
                                                                if ui
                                                                    .selectable_value(
                                                                        &mut f.fixed_value,
                                                                        ch.clone(),
                                                                        ch,
                                                                    )
                                                                    .changed()
                                                                {
                                                                    changed = true;
                                                                }
                                                            }
                                                        });
                                                } else if ui
                                                    .add(
                                                        egui::TextEdit::singleline(
                                                            &mut f.fixed_value,
                                                        )
                                                        .desired_width(68.0),
                                                    )
                                                    .changed()
                                                {
                                                    changed = true;
                                                }
                                            });
                                            if ui
                                                .small_button("✕")
                                                .on_hover_text("Parametreyi sil")
                                                .clicked()
                                            {
                                                remove_factor = Some(fi);
                                            }
                                        });
                                    }
                                });
                        }

                        if let Some(rm) = remove_factor {
                            state.config.factors.remove(rm);
                            changed = true;
                        }
                        if changed {
                            state.dirty = true;
                            state.regenerate();
                        }

                        ui.add_space(6.0);
                        egui::CollapsingHeader::new("+ Yeni Parametre Ekle")
                            .default_open(false)
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.label("Grup:");
                                    ui.add(
                                        egui::TextEdit::singleline(&mut state.new_param_group)
                                            .desired_width(140.0),
                                    );
                                });
                                ui.horizontal(|ui| {
                                    ui.label("Ad:");
                                    ui.add(
                                        egui::TextEdit::singleline(&mut state.new_param_name)
                                            .desired_width(100.0)
                                            .hint_text("ör. Sıcaklık"),
                                    );
                                    ui.label("Birim:");
                                    ui.add(
                                        egui::TextEdit::singleline(&mut state.new_param_unit)
                                            .desired_width(48.0)
                                            .hint_text("°C"),
                                    );
                                });
                                ui.horizontal(|ui| {
                                    ui.label("Tip:");
                                    egui::ComboBox::from_id_salt("doe_new_kind")
                                        .selected_text(state.new_param_kind.label_tr())
                                        .show_ui(ui, |ui| {
                                            for k in [
                                                FactorKind::Float,
                                                FactorKind::Int,
                                                FactorKind::Categorical,
                                            ] {
                                                ui.selectable_value(
                                                    &mut state.new_param_kind,
                                                    k,
                                                    k.label_tr(),
                                                );
                                            }
                                        });
                                });
                                if state.new_param_kind == FactorKind::Categorical {
                                    ui.horizontal(|ui| {
                                        ui.label("Seçenekler:");
                                        ui.text_edit_singleline(&mut state.new_param_choices);
                                    });
                                }
                                if ui.button("Parametre Ekle").clicked()
                                    && !state.new_param_name.trim().is_empty()
                                {
                                    let grp = if state.new_param_group.trim().is_empty() {
                                        "Özel".to_string()
                                    } else {
                                        state.new_param_group.trim().to_string()
                                    };
                                    let factor = match state.new_param_kind {
                                        FactorKind::Float => DoeFactor::numeric(
                                            grp,
                                            state.new_param_name.trim(),
                                            state.new_param_unit.trim(),
                                            10.0,
                                            5.0,
                                            15.0,
                                            3,
                                            true,
                                        ),
                                        FactorKind::Int => DoeFactor::integer(
                                            grp,
                                            state.new_param_name.trim(),
                                            state.new_param_unit.trim(),
                                            2,
                                            1,
                                            4,
                                            3,
                                            true,
                                        ),
                                        FactorKind::Categorical => {
                                            let opts: Vec<&str> = state
                                                .new_param_choices
                                                .split(',')
                                                .map(str::trim)
                                                .filter(|s| !s.is_empty())
                                                .collect();
                                            let fallback = ["A", "B"];
                                            DoeFactor::categorical(
                                                grp,
                                                state.new_param_name.trim(),
                                                if opts.is_empty() { &fallback } else { &opts },
                                                true,
                                            )
                                        }
                                    };
                                    state.config.factors.push(factor);
                                    state.new_param_name.clear();
                                    state.new_param_unit.clear();
                                    state.regenerate();
                                }
                            });

                        ui.add_space(6.0);
                        // Results / Response Columns (mirrors RustMech Results section)
                        egui::CollapsingHeader::new(
                            egui::RichText::new("Çıktı / Yanıt Sütunları (Results)").strong(),
                        )
                        .default_open(true)
                        .show(ui, |ui| {
                            let mut rm_resp = None;
                            for (ri, resp) in state.config.responses.iter_mut().enumerate() {
                                ui.horizontal(|ui| {
                                    ui.add(
                                        egui::TextEdit::singleline(&mut resp.name)
                                            .desired_width(110.0),
                                    );
                                    ui.add(
                                        egui::TextEdit::singleline(&mut resp.unit)
                                            .desired_width(48.0)
                                            .hint_text("birim"),
                                    );
                                    ui.add(
                                        egui::TextEdit::singleline(&mut resp.formula_template)
                                            .desired_width(68.0)
                                            .hint_text("=formül"),
                                    )
                                    .on_hover_text(
                                        "Opsiyonel Excel formül şablonu ({row} satır no olur, ör. =F{row}*G{row})",
                                    );
                                    if ui.small_button("✕").clicked() {
                                        rm_resp = Some(ri);
                                    }
                                });
                            }
                            if let Some(rm) = rm_resp {
                                state.config.responses.remove(rm);
                                state.regenerate();
                            }
                            ui.horizontal(|ui| {
                                ui.add(
                                    egui::TextEdit::singleline(&mut state.new_resp_name)
                                        .desired_width(105.0)
                                        .hint_text("Yeni çıktı adı"),
                                );
                                ui.add(
                                    egui::TextEdit::singleline(&mut state.new_resp_unit)
                                        .desired_width(48.0)
                                        .hint_text("birim"),
                                );
                                if ui.small_button("+ Ekle").clicked()
                                    && !state.new_resp_name.trim().is_empty()
                                {
                                    state.config.responses.push(DoeResponseColumn {
                                        name: state.new_resp_name.trim().to_string(),
                                        unit: state.new_resp_unit.trim().to_string(),
                                        formula_template: state.new_resp_formula.trim().to_string(),
                                    });
                                    state.new_resp_name.clear();
                                    state.new_resp_unit.clear();
                                    state.regenerate();
                                }
                            });
                        });
                    });
            });

        // ═══════════════════════════════════════════════════════════
        // PANEL 2 (MIDDLE): Variable Settings (RustMech Variations)
        // ═══════════════════════════════════════════════════════════
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(mid_w);
                ui.set_min_height(avail_h - 10.0);
                ui.set_max_height(avail_h - 10.0);
                ui.label(
                    egui::RichText::new("2. Değişken Seviyeleri & Tasarım")
                        .strong()
                        .size(13.0),
                );
                ui.label(
                    egui::RichText::new(state.config.method.label_tr())
                        .size(11.5)
                        .color(pal.blue),
                );
                ui.separator();

                egui::ScrollArea::vertical()
                    .id_salt("doe_vars_scroll")
                    .show(ui, |ui| {
                        let method = state.config.method;
                        let mut changed = false;
                        let mut any_varying = false;

                        for (fi, f) in state.config.factors.iter_mut().enumerate() {
                            if !f.varying {
                                continue;
                            }
                            any_varying = true;
                            egui::Frame::group(ui.style())
                                .fill(pal.grid_bg)
                                .stroke(Stroke::new(1.0, pal.border))
                                .show(ui, |ui| {
                                    ui.label(egui::RichText::new(f.header_label()).strong());
                                    if f.kind == FactorKind::Categorical {
                                        ui.horizontal_wrapped(|ui| {
                                            for (ci, choice) in f.choices.iter().enumerate() {
                                                if let Some(sel) = f.selected_choices.get_mut(ci) {
                                                    if ui.checkbox(sel, choice).changed() {
                                                        changed = true;
                                                    }
                                                }
                                            }
                                        });
                                    } else {
                                        let allow_list_mode = matches!(
                                            method,
                                            DoeMethod::FullFactorial
                                                | DoeMethod::TaguchiL4
                                                | DoeMethod::TaguchiL8
                                                | DoeMethod::TaguchiL9
                                        );
                                        if allow_list_mode {
                                            ui.horizontal(|ui| {
                                                if ui
                                                    .selectable_value(
                                                        &mut f.level_mode,
                                                        NumericLevelMode::Bounds,
                                                        "Min / Maks",
                                                    )
                                                    .changed()
                                                {
                                                    changed = true;
                                                }
                                                if ui
                                                    .selectable_value(
                                                        &mut f.level_mode,
                                                        NumericLevelMode::ExplicitList,
                                                        "Değer Listesi",
                                                    )
                                                    .changed()
                                                {
                                                    changed = true;
                                                }
                                            });
                                        }

                                        if allow_list_mode
                                            && f.level_mode == NumericLevelMode::ExplicitList
                                        {
                                            if ui
                                                .add(
                                                    egui::TextEdit::singleline(&mut f.explicit_list)
                                                        .hint_text("10, 20, 30 veya 0,5; 1,25"),
                                                )
                                                .on_hover_text(
                                                    "Virgülle ayırın. Ondalık virgül için noktalı virgül (;) kullanın.",
                                                )
                                                .changed()
                                            {
                                                changed = true;
                                            }
                                        } else {
                                            ui.horizontal(|ui| {
                                                ui.label("Min:");
                                                if ui
                                                    .add(
                                                        egui::DragValue::new(&mut f.min_val)
                                                            .speed(0.5),
                                                    )
                                                    .changed()
                                                {
                                                    changed = true;
                                                }
                                                ui.label("Maks:");
                                                if ui
                                                    .add(
                                                        egui::DragValue::new(&mut f.max_val)
                                                            .speed(0.5),
                                                    )
                                                    .changed()
                                                {
                                                    changed = true;
                                                }
                                                if method == DoeMethod::FullFactorial {
                                                    ui.label("Seviye:");
                                                    if ui
                                                        .add(
                                                            egui::DragValue::new(&mut f.num_levels)
                                                                .range(2..=25),
                                                        )
                                                        .changed()
                                                    {
                                                        changed = true;
                                                    }
                                                }
                                            });
                                        }
                                    }
                                    let _ = fi;
                                });
                        }

                        if !any_varying {
                            ui.label(
                                egui::RichText::new(
                                    "Sol panelden en az bir parametreyi 'Değişken' olarak işaretleyin.",
                                )
                                .color(pal.text_muted),
                            );
                        }

                        ui.add_space(6.0);
                        ui.separator();
                        ui.label(egui::RichText::new("Matris & Örnekleme Ayarları").strong());

                        ui.horizontal(|ui| {
                            ui.label("Hedef Sayfa Adı:");
                            ui.text_edit_singleline(&mut state.config.sheet_name);
                        });

                        if method == DoeMethod::LatinHypercube {
                            ui.horizontal(|ui| {
                                ui.label("LHS Örnek Sayısı:");
                                if ui
                                    .add(
                                        egui::DragValue::new(&mut state.config.lhs_samples)
                                            .range(2..=2000),
                                    )
                                    .changed()
                                {
                                    changed = true;
                                }
                            });
                        }

                        if matches!(method, DoeMethod::CentralComposite | DoeMethod::BoxBehnken) {
                            ui.horizontal(|ui| {
                                ui.label("Merkez Noktası:");
                                if ui
                                    .add(
                                        egui::DragValue::new(&mut state.config.center_runs)
                                            .range(1..=15),
                                    )
                                    .changed()
                                {
                                    changed = true;
                                }
                            });
                            if method == DoeMethod::CentralComposite
                                && ui
                                    .checkbox(
                                        &mut state.config.face_centered_ccd,
                                        "Yüzey Merkezli (α = 1.0)",
                                    )
                                    .changed()
                            {
                                changed = true;
                            }
                        }

                        ui.horizontal(|ui| {
                            ui.label("Tekrar:");
                            if ui
                                .add(
                                    egui::DragValue::new(&mut state.config.replicates)
                                        .range(1..=10),
                                )
                                .changed()
                            {
                                changed = true;
                            }
                            ui.label("Seed:");
                            if ui
                                .add(egui::DragValue::new(&mut state.config.seed).range(0..=999999))
                                .changed()
                            {
                                changed = true;
                            }
                        });

                        if ui
                            .checkbox(&mut state.config.randomize, "Deney sırasını karıştır (Randomize)")
                            .changed()
                        {
                            changed = true;
                        }
                        if ui
                            .checkbox(
                                &mut state.config.include_fixed_columns,
                                "Sabit parametreleri sütun olarak ekle",
                            )
                            .changed()
                        {
                            changed = true;
                        }
                        ui.checkbox(
                            &mut state.config.add_summary_formulas,
                            "Excel'e otomatik özet formülleri ekle (ORTALAMA/STDSAPMA/FARK)",
                        );

                        if changed {
                            state.dirty = true;
                            state.regenerate();
                        }
                    });
            });

        // ═══════════════════════════════════════════════════════════
        // PANEL 3 (RIGHT): Live Experiment Matrix Table + Design Space
        // ═══════════════════════════════════════════════════════════
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(right_w);
                ui.set_min_height(avail_h - 10.0);
                ui.set_max_height(avail_h - 10.0);

                ui.horizontal(|ui| {
                    let count = state.matrix.as_ref().map(|m| m.rows.len()).unwrap_or(0);
                    ui.label(
                        egui::RichText::new(format!("3. Deney Matrisi Önizleme ({count} Satır)"))
                            .strong()
                            .size(13.0),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if let Some(mat) = &state.matrix {
                            if ui.small_button("💾 CSV Kaydet").clicked() {
                                let csv = mat.to_csv();
                                let path = "deney_matrisi.csv";
                                match std::fs::write(path, csv) {
                                    Ok(_) => {
                                        action.status_message =
                                            Some(format!("Deney matrisi kaydedildi: {path}"));
                                    }
                                    Err(e) => {
                                        action.status_message = Some(format!("CSV hatası: {e}"));
                                    }
                                }
                            }
                            if ui.small_button("📋 Kopyala").clicked() {
                                ui.ctx().copy_text(mat.to_csv().replace(',', "\t"));
                                action.status_message =
                                    Some("Deney matrisi TSV olarak panoya kopyalandı.".into());
                            }
                        }
                    });
                });
                ui.separator();

                let Some(mat) = &state.matrix else {
                    ui.centered_and_justified(|ui| {
                        ui.label("Matrisi oluşturmak için değişkenleri ayarlayın.");
                    });
                    return;
                };

                let table_h = (avail_h * 0.56).max(160.0);

                // Virtualized preview table
                egui::ScrollArea::both()
                    .id_salt("doe_preview_table")
                    .max_height(table_h)
                    .show(ui, |ui| {
                        egui::Grid::new("doe_matrix_grid")
                            .striped(true)
                            .min_col_width(54.0)
                            .spacing([8.0, 3.0])
                            .show(ui, |ui| {
                                ui.label(egui::RichText::new("Run").strong());
                                ui.label(egui::RichText::new("Std").strong());
                                ui.label(egui::RichText::new("Deney Adı").strong());
                                for hdr in &mat.factor_headers {
                                    ui.label(egui::RichText::new(hdr).strong().color(pal.text));
                                }
                                for rhdr in &mat.response_headers {
                                    ui.label(egui::RichText::new(rhdr).strong().color(pal.blue));
                                }
                                ui.end_row();

                                let max_preview = mat.rows.len().min(300);
                                for row in &mat.rows[..max_preview] {
                                    ui.label(egui::RichText::new(row.run_order.to_string()).monospace());
                                    ui.label(egui::RichText::new(row.std_order.to_string()).monospace().color(pal.text_muted));
                                    ui.label(egui::RichText::new(&row.sample_name).monospace());
                                    for val in &row.values {
                                        ui.label(val.as_display());
                                    }
                                    for _ in &mat.response_headers {
                                        ui.label(egui::RichText::new("—").color(pal.text_muted));
                                    }
                                    ui.end_row();
                                }
                            });
                        if mat.rows.len() > 300 {
                            ui.label(
                                egui::RichText::new(format!(
                                    "... ve {} satır daha (Excel'e aktarınca tamamı yazılır).",
                                    mat.rows.len() - 300
                                ))
                                .color(pal.text_muted),
                            );
                        }
                    });

                ui.separator();
                // 2D Design Space Verification Scatter Plot (awesome for verifying LHS / CCD / BBD!)
                let numeric_cols: Vec<(usize, String)> = mat
                    .factor_headers
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| {
                        mat.rows
                            .first()
                            .and_then(|r| r.values.get(i))
                            .is_some_and(|v| v.as_f64().is_some())
                    })
                    .map(|(i, h)| (i, h.clone()))
                    .collect();

                if numeric_cols.len() >= 2 {
                    if state.plot_x_idx >= numeric_cols.len() {
                        state.plot_x_idx = 0;
                    }
                    if state.plot_y_idx >= numeric_cols.len() || state.plot_y_idx == state.plot_x_idx
                    {
                        state.plot_y_idx = (state.plot_x_idx + 1) % numeric_cols.len();
                    }

                    ui.horizontal(|ui| {
                        ui.label(egui::RichText::new("Tasarım Uzayı (2D Önizleme):").strong().size(11.5));
                        egui::ComboBox::from_id_salt("doe_px")
                            .width(105.0)
                            .selected_text(&numeric_cols[state.plot_x_idx].1)
                            .show_ui(ui, |ui| {
                                for (i, (_, lbl)) in numeric_cols.iter().enumerate() {
                                    ui.selectable_value(&mut state.plot_x_idx, i, lbl);
                                }
                            });
                        ui.label("vs");
                        egui::ComboBox::from_id_salt("doe_py")
                            .width(105.0)
                            .selected_text(&numeric_cols[state.plot_y_idx].1)
                            .show_ui(ui, |ui| {
                                for (i, (_, lbl)) in numeric_cols.iter().enumerate() {
                                    ui.selectable_value(&mut state.plot_y_idx, i, lbl);
                                }
                            });
                    });

                    let xi = numeric_cols[state.plot_x_idx].0;
                    let yi = numeric_cols[state.plot_y_idx].0;
                    let pts: Vec<(f64, f64)> = mat
                        .rows
                        .iter()
                        .filter_map(|r| Some((r.values[xi].as_f64()?, r.values[yi].as_f64()?)))
                        .collect();
                    let plot_h = (ui.available_height() - 6.0).clamp(110.0, 220.0);
                    draw_design_space_plot(
                        ui,
                        pal,
                        &pts,
                        &numeric_cols[state.plot_x_idx].1,
                        &numeric_cols[state.plot_y_idx].1,
                        plot_h,
                    );
                }
            });
    });

    action
}

fn draw_design_space_plot(
    ui: &mut Ui,
    pal: &SheetPalette,
    pts: &[(f64, f64)],
    x_label: &str,
    y_label: &str,
    height: f32,
) {
    let avail = Vec2::new(ui.available_width().max(180.0), height);
    let (rect, _) = ui.allocate_exact_size(avail, Sense::hover());
    let p = ui.painter_at(rect);
    p.rect(
        rect,
        CornerRadius::same(4),
        pal.grid_bg,
        Stroke::new(1.0, pal.border),
        egui::StrokeKind::Inside,
    );
    if pts.is_empty() {
        return;
    }

    let mut x0 = f64::INFINITY;
    let mut x1 = f64::NEG_INFINITY;
    let mut y0 = f64::INFINITY;
    let mut y1 = f64::NEG_INFINITY;
    for &(x, y) in pts {
        x0 = x0.min(x);
        x1 = x1.max(x);
        y0 = y0.min(y);
        y1 = y1.max(y);
    }
    let dx = (x1 - x0).max(1e-6);
    let dy = (y1 - y0).max(1e-6);
    let inner = Rect::from_min_max(
        Pos2::new(rect.left() + 44.0, rect.top() + 14.0),
        Pos2::new(rect.right() - 16.0, rect.bottom() - 24.0),
    );
    p.rect_stroke(inner, CornerRadius::ZERO, Stroke::new(0.8, pal.grid_line), egui::StrokeKind::Inside);

    for &(x, y) in pts {
        let tx = ((x - x0) / dx) as f32;
        let ty = ((y - y0) / dy) as f32;
        let sx = inner.left() + 6.0 + tx * (inner.width() - 12.0).max(1.0);
        let sy = inner.bottom() - 6.0 - ty * (inner.height() - 12.0).max(1.0);
        p.circle_filled(Pos2::new(sx, sy), 3.6, pal.blue);
        p.circle_stroke(Pos2::new(sx, sy), 3.6, Stroke::new(0.9, Color32::WHITE));
    }

    p.text(
        Pos2::new(inner.center().x, rect.bottom() - 6.0),
        Align2::CENTER_BOTTOM,
        x_label,
        FontId::proportional(10.5),
        pal.text_muted,
    );
    p.text(
        Pos2::new(rect.left() + 6.0, rect.top() + 6.0),
        Align2::LEFT_TOP,
        y_label,
        FontId::proportional(10.5),
        pal.text_muted,
    );
}
