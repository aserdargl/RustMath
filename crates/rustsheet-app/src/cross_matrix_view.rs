use egui::{Color32, RichText, Stroke, Ui};
use rustsheet_core::{CellRange, CrossMatrix, FlattenOrder, Workbook};

use crate::theme::{pill_button, SheetPalette};

pub struct CrossMatrixState {
    pub matrix: CrossMatrix,
    pub order: FlattenOrder,
    pub skip_empty: bool,
    pub add_summary_formulas: bool,
}

impl Default for CrossMatrixState {
    fn default() -> Self {
        Self {
            matrix: CrossMatrix::engineering_example(),
            order: FlattenOrder::ByXThenY,
            skip_empty: true,
            add_summary_formulas: true,
        }
    }
}

#[derive(Default)]
pub struct CrossMatrixAction {
    pub switch_to_sheet: bool,
    pub switch_to_chart: Option<usize>,
    pub status_message: Option<String>,
}

pub fn show_cross_matrix_workspace(
    ui: &mut Ui,
    pal: &SheetPalette,
    wb: &mut Workbook,
    grid_selection: CellRange,
    state: &mut CrossMatrixState,
) -> CrossMatrixAction {
    let mut action = CrossMatrixAction::default();
    state.matrix.ensure_grid_shape();

    // ── Top quick toolbar ─────────────────────────────────────────
    ui.horizontal_wrapped(|ui| {
        ui.menu_button("📋 Şablon / İçe Aktar ▾", |ui| {
            if ui.button("Mühendislik Örneği (Katı Oranı × Hücre Boyutu)").clicked() {
                state.matrix = CrossMatrix::engineering_example();
                ui.close_menu();
            }
            if ui.button("Koordinat Şablonu (3×3: x1y1, x1y2…)").clicked() {
                state.matrix = CrossMatrix::coordinate_template(3, 3);
                ui.close_menu();
            }
            if ui.button("Koordinat Şablonu (4×4: x1y1…x4y4)").clicked() {
                state.matrix = CrossMatrix::coordinate_template(4, 4);
                ui.close_menu();
            }
            ui.separator();
            if ui
                .button(format!(
                    "📥 Aktif Excel Seçiminden Matris Oku ({})",
                    grid_selection.to_a1()
                ))
                .clicked()
            {
                match CrossMatrix::from_sheet_range(wb.active(), grid_selection) {
                    Ok(m) => {
                        state.matrix = m;
                        action.status_message =
                            Some("Excel seçimi 2D çapraz matrise aktarıldı.".into());
                    }
                    Err(e) => action.status_message = Some(e),
                }
                ui.close_menu();
            }
        });

        ui.separator();
        if pill_button(ui, pal, "+ Satır (X)", false, None).clicked() {
            state.matrix.add_x_row(None);
        }
        if pill_button(ui, pal, "+ Sütun (Y)", false, None).clicked() {
            state.matrix.add_y_col(None);
        }
        if pill_button(ui, pal, "🏷 Boşları x1y1 Doldur", false, None)
            .on_hover_text("Boş matris hücrelerini x1y1, x1y2... koordinat kodlarıyla doldurur")
            .clicked()
        {
            state.matrix.fill_coordinate_labels(false);
        }
        if pill_button(ui, pal, "🧹 Temizle", false, None).clicked() {
            state.matrix.clear_cells();
        }

        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if pill_button(ui, pal, "📈 Seri + Grafik Çiz", false, Some(pal.blue))
                .on_hover_text("Her X için Y serilerini (veya Y için X) Excel'e yazar ve canlı çoklu seri grafik çizer")
                .clicked()
            {
                let base_name = match state.order {
                    FlattenOrder::ByXThenY => format!("{} (X→Y Serileri)", state.matrix.title),
                    FlattenOrder::ByYThenX => format!("{} (Y→X Serileri)", state.matrix.title),
                };
                let sheet = state.matrix.to_matrix_sheet(base_name, state.order);
                let sheet_idx = wb.add_existing_sheet(sheet);
                let created_name = wb.sheets[sheet_idx].name.clone();
                let chart_spec = state
                    .matrix
                    .build_chart_for_matrix_sheet(&created_name, state.order);
                wb.charts.push(chart_spec);
                let chart_idx = wb.charts.len() - 1;
                action.switch_to_chart = Some(chart_idx);
                action.status_message = Some(format!(
                    "'{}' sayfası ve canlı çoklu seri grafiği oluşturuldu.",
                    created_name
                ));
            }
            if pill_button(ui, pal, "📊 Liste Olarak Excel'e Aktar", false, Some(pal.green))
                .on_hover_text("Matrisi seçili sırayla düz liste (X | Y | Koordinat | Sonuç) olarak yeni Excel sayfasına aktarır")
                .clicked()
            {
                let suffix = match state.order {
                    FlattenOrder::ByXThenY => "X-Y Liste",
                    FlattenOrder::ByYThenX => "Y-X Liste",
                };
                let sheet = state.matrix.to_list_sheet(
                    format!("{} ({suffix})", state.matrix.title),
                    state.order,
                    state.skip_empty,
                    state.add_summary_formulas,
                );
                let idx = wb.add_existing_sheet(sheet);
                let sname = wb.sheets[idx].name.clone();
                let count = state.matrix.flatten(state.order, state.skip_empty).len();
                action.switch_to_sheet = true;
                action.status_message = Some(format!(
                    "'{}' sayfası {} satırlık liste ve özet formülleriyle oluşturuldu.",
                    sname, count
                ));
            }
        });
    });

    // ── Variable Name & Unit Metadata Strip ───────────────────────
    egui::Frame::group(ui.style())
        .fill(pal.shell_bg)
        .stroke(Stroke::new(1.0, pal.border))
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("Satır (X):").strong().color(pal.blue));
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.x_name)
                        .desired_width(110.0)
                        .hint_text("X adı"),
                );
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.x_unit)
                        .desired_width(48.0)
                        .hint_text("birim"),
                );
                ui.separator();

                ui.label(RichText::new("Sütun (Y):").strong().color(pal.green));
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.y_name)
                        .desired_width(110.0)
                        .hint_text("Y adı"),
                );
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.y_unit)
                        .desired_width(48.0)
                        .hint_text("birim"),
                );
                ui.separator();

                ui.label(RichText::new("Sonuç (Z):").strong().color(pal.accent));
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.result_name)
                        .desired_width(115.0)
                        .hint_text("Sonuç adı"),
                );
                ui.add(
                    egui::TextEdit::singleline(&mut state.matrix.result_unit)
                        .desired_width(48.0)
                        .hint_text("birim"),
                );
            });
        });

    ui.add_space(4.0);

    // ── Main 2-Panel Split: Interactive 2D X×Y Matrix | Live Flattened List ──
    let avail_w = ui.available_width();
    let avail_h = ui.available_height().max(300.0);
    let left_w = (avail_w * 0.54).clamp(380.0, 760.0);
    let right_w = (avail_w - left_w - 14.0).max(320.0);

    ui.horizontal_top(|ui| {
        // ═════════════════════════════════════════════════════════
        // LEFT: Interactive 2D Cross-Matrix Editor (X rows × Y cols)
        // ═════════════════════════════════════════════════════════
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(left_w);
                ui.set_min_height(avail_h - 10.0);
                ui.set_max_height(avail_h - 10.0);

                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(format!(
                            "1. Deney Matrisi ({} X × {} Y)",
                            state.matrix.x_values.len(),
                            state.matrix.y_values.len()
                        ))
                        .strong()
                        .size(13.0),
                    );
                    ui.label(
                        RichText::new("— Satıra X, sütuna Y, kesişimlere sonuç/deney girin")
                            .size(11.0)
                            .color(pal.text_muted),
                    );
                });
                ui.separator();

                let mut remove_row = None;
                let mut remove_col = None;

                egui::ScrollArea::both()
                    .id_salt("cross_matrix_editor_scroll")
                    .show(ui, |ui| {
                        egui::Grid::new("cross_matrix_edit_grid")
                            .spacing([5.0, 5.0])
                            .show(ui, |ui| {
                                // Corner header: X \ Y
                                ui.label(
                                    RichText::new(format!(
                                        "{} \\ {}",
                                        state.matrix.x_header(),
                                        state.matrix.y_header()
                                    ))
                                    .strong()
                                    .color(pal.accent),
                                );

                                // Column headers (Y values)
                                let col_count = state.matrix.y_values.len();
                                for c in 0..col_count {
                                    ui.horizontal(|ui| {
                                        ui.add(
                                            egui::TextEdit::singleline(&mut state.matrix.y_values[c])
                                                .desired_width(72.0)
                                                .font(egui::FontId::proportional(12.0))
                                                .hint_text(format!("y{}", c + 1)),
                                        );
                                        if col_count > 1
                                            && ui
                                                .small_button("✕")
                                                .on_hover_text("Y sütununu sil")
                                                .clicked()
                                        {
                                            remove_col = Some(c);
                                        }
                                    });
                                }
                                ui.label(RichText::new("Ort.").strong().color(pal.text_muted));
                                ui.end_row();

                                // Rows (X values + interior cells)
                                let row_count = state.matrix.x_values.len();
                                for r in 0..row_count {
                                    ui.horizontal(|ui| {
                                        ui.add(
                                            egui::TextEdit::singleline(&mut state.matrix.x_values[r])
                                                .desired_width(84.0)
                                                .font(egui::FontId::proportional(12.0))
                                                .hint_text(format!("x{}", r + 1)),
                                        );
                                        if row_count > 1
                                            && ui
                                                .small_button("✕")
                                                .on_hover_text("X satırını sil")
                                                .clicked()
                                        {
                                            remove_row = Some(r);
                                        }
                                    });

                                    let mut row_sum = 0.0;
                                    let mut row_num_cnt = 0usize;
                                    for c in 0..col_count {
                                        let cell = &mut state.matrix.cells[r][c];
                                        if let Ok(n) = cell.trim().replace(',', ".").parse::<f64>() {
                                            if n.is_finite() {
                                                row_sum += n;
                                                row_num_cnt += 1;
                                            }
                                        }
                                        ui.add(
                                            egui::TextEdit::singleline(cell)
                                                .desired_width(88.0)
                                                .font(egui::FontId::monospace(12.0))
                                                .hint_text(format!("x{}y{}", r + 1, c + 1)),
                                        );
                                    }

                                    if row_num_cnt > 0 {
                                        ui.label(
                                            RichText::new(format!("{:.2}", row_sum / row_num_cnt as f64))
                                                .monospace()
                                                .color(pal.green),
                                        );
                                    } else {
                                        ui.label(RichText::new("—").color(pal.text_muted));
                                    }
                                    ui.end_row();
                                }
                            });
                    });

                if let Some(r) = remove_row {
                    state.matrix.remove_x_row(r);
                }
                if let Some(c) = remove_col {
                    state.matrix.remove_y_col(c);
                }
            });

        // ═════════════════════════════════════════════════════════
        // RIGHT: Live Flattened / Grouped List View ("Her X için Y sonuçları")
        // ═════════════════════════════════════════════════════════
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(right_w);
                ui.set_min_height(avail_h - 10.0);
                ui.set_max_height(avail_h - 10.0);

                let entries = state.matrix.flatten(state.order, state.skip_empty);
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(format!("2. Liste Görünümü ({} Kayıt)", entries.len()))
                            .strong()
                            .size(13.0),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("📋 Kopyala (TSV)").clicked() {
                            let tsv = state
                                .matrix
                                .flattened_to_tsv(state.order, state.skip_empty);
                            ui.ctx().copy_text(tsv);
                            action.status_message =
                                Some("Liste Excel TSV formatında panoya kopyalandı.".into());
                        }
                    });
                });

                ui.horizontal_wrapped(|ui| {
                    if pill_button(
                        ui,
                        pal,
                        "Her X için Y (X → Y)",
                        state.order == FlattenOrder::ByXThenY,
                        None,
                    )
                    .clicked()
                    {
                        state.order = FlattenOrder::ByXThenY;
                    }
                    if pill_button(
                        ui,
                        pal,
                        "Her Y için X (Y → X)",
                        state.order == FlattenOrder::ByYThenX,
                        None,
                    )
                    .clicked()
                    {
                        state.order = FlattenOrder::ByYThenX;
                    }
                    ui.checkbox(&mut state.skip_empty, "Boşları atla");
                    ui.checkbox(&mut state.add_summary_formulas, "Özet formülleri");
                });
                ui.separator();

                let (h1, h2) = match state.order {
                    FlattenOrder::ByXThenY => (state.matrix.x_header(), state.matrix.y_header()),
                    FlattenOrder::ByYThenX => (state.matrix.y_header(), state.matrix.x_header()),
                };

                egui::ScrollArea::both()
                    .id_salt("cross_matrix_list_scroll")
                    .show(ui, |ui| {
                        egui::Grid::new("cross_matrix_flat_grid")
                            .striped(true)
                            .min_col_width(48.0)
                            .spacing([12.0, 4.0])
                            .show(ui, |ui| {
                                ui.label(RichText::new("#").strong());
                                ui.label(RichText::new(&h1).strong().color(pal.blue));
                                ui.label(RichText::new(&h2).strong().color(pal.green));
                                ui.label(RichText::new("Koordinat").strong().color(pal.text_muted));
                                ui.label(
                                    RichText::new(state.matrix.result_header())
                                        .strong()
                                        .color(pal.accent),
                                );
                                ui.end_row();

                                let mut prev_group: Option<String> = None;
                                for e in &entries {
                                    let (g_val, sub_val) = match state.order {
                                        FlattenOrder::ByXThenY => (&e.x_label, &e.y_label),
                                        FlattenOrder::ByYThenX => (&e.y_label, &e.x_label),
                                    };
                                    let is_new_group = prev_group.as_deref() != Some(g_val.as_str());
                                    prev_group = Some(g_val.clone());

                                    ui.label(RichText::new(e.index.to_string()).monospace().color(pal.text_muted));
                                    if is_new_group {
                                        ui.label(RichText::new(g_val).strong().color(pal.blue));
                                    } else {
                                        ui.label(RichText::new(g_val).color(Color32::from_gray(135)));
                                    }
                                    ui.label(sub_val);
                                    ui.label(RichText::new(&e.coord_tag).monospace().color(pal.text_muted));
                                    ui.label(RichText::new(&e.result).monospace().strong());
                                    ui.end_row();
                                }
                            });
                    });
            });
    });

    action
}
