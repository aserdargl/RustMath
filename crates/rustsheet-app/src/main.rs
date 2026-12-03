mod chart_view;
mod cross_matrix_view;
mod doe_view;
mod grid_view;
mod theme;

use eframe::egui;
use egui::{RichText, Stroke};
use rustsheet_core::{
    format_number, ChartSpec, DatenburgTablePayload, NumberFormat, Sheet, Workbook,
    FUNCTION_CATALOG,
};

use crate::chart_view::{draw_chart_canvas, show_charts_tab, ChartViewport};
use crate::cross_matrix_view::{show_cross_matrix_workspace, CrossMatrixState};
use crate::doe_view::{show_doe_tab, DoeTabState};
use crate::grid_view::{show_spreadsheet_grid, GridState};
use crate::theme::{configure_fonts, pill_button, SheetPalette};

const WORKBOOK_FILE: &str = "rustsheet_workbook.json";
const DATENBURG_EXPORT_FILE: &str = "rustsheet_datenburg_table.json";
const STORAGE_DARK_KEY: &str = "rustsheet/dark_mode";
const STORAGE_TAB_KEY: &str = "rustsheet/main_tab";
const STORAGE_PANEL_KEY: &str = "rustsheet/live_chart_panel";

fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("RustSheet — Datenburg Hesap Tablosu, Grafik & Deney Matrisi")
            .with_inner_size([1480.0, 900.0])
            .with_min_inner_size([900.0, 520.0])
            .with_maximized(true),
        persist_window: true,
        ..Default::default()
    };

    // Optional CLI:
    //   `rustsheet-app <workbook.json | data.csv | datenburg_table.json>`
    //   `rustsheet-app <input.json> --datenburg-out <output.json>`
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut startup_path: Option<String> = None;
    let mut datenburg_out_path: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--datenburg-out" {
            if let Some(p) = args.get(i + 1) {
                datenburg_out_path = Some(p.clone());
                i += 2;
                continue;
            }
        } else if startup_path.is_none() {
            startup_path = Some(args[i].clone());
        }
        i += 1;
    }

    eframe::run_native(
        "RustSheet",
        options,
        Box::new(move |cc| {
            configure_fonts(&cc.egui_ctx);
            Ok(Box::new(RustSheetApp::new(cc, startup_path, datenburg_out_path)))
        }),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MainTab {
    Sheet,
    Charts,
    Doe,
}

impl MainTab {
    fn to_index(self) -> u8 {
        match self {
            MainTab::Sheet => 0,
            MainTab::Charts => 1,
            MainTab::Doe => 2,
        }
    }
    fn from_index(i: u8) -> Self {
        match i {
            1 => MainTab::Charts,
            2 => MainTab::Doe,
            _ => MainTab::Sheet,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DoeSubMode {
    CrossMatrix,
    AutoDoe,
}

struct RustSheetApp {
    wb: Workbook,
    grid: GridState,
    tab: MainTab,
    doe_mode: DoeSubMode,
    dark: bool,
    formula_buf: String,
    formula_focused: bool,
    last_active_cell: (usize, usize, usize),
    active_chart: usize,
    chart_viewport: ChartViewport,
    live_panel_viewport: ChartViewport,
    show_live_chart_panel: bool,
    show_function_browser: bool,
    function_filter: String,
    cross_matrix: CrossMatrixState,
    doe: DoeTabState,
    renaming_sheet: Option<(usize, String)>,
    file_path_buf: String,
    datenburg_out_path: String,
    status: Option<(String, f64)>,
}

impl RustSheetApp {
    fn new(
        cc: &eframe::CreationContext<'_>,
        startup_path: Option<String>,
        datenburg_out_path: Option<String>,
    ) -> Self {
        let (dark, tab, live_panel) = match cc.storage {
            Some(st) => (
                st.get_string(STORAGE_DARK_KEY).as_deref() == Some("1"),
                MainTab::from_index(
                    st.get_string(STORAGE_TAB_KEY)
                        .and_then(|s| s.parse().ok())
                        .unwrap_or(0),
                ),
                st.get_string(STORAGE_PANEL_KEY).as_deref() != Some("0"),
            ),
            None => (false, MainTab::Sheet, true),
        };

        let mut app = Self {
            wb: Workbook::engineering_demo(),
            grid: GridState::default(),
            tab,
            doe_mode: DoeSubMode::CrossMatrix,
            dark,
            formula_buf: String::new(),
            formula_focused: false,
            last_active_cell: (usize::MAX, 0, 0),
            active_chart: 0,
            chart_viewport: ChartViewport::default(),
            live_panel_viewport: ChartViewport::default(),
            show_live_chart_panel: live_panel,
            show_function_browser: false,
            function_filter: String::new(),
            cross_matrix: CrossMatrixState::default(),
            doe: DoeTabState::default(),
            renaming_sheet: None,
            file_path_buf: WORKBOOK_FILE.into(),
            datenburg_out_path: datenburg_out_path.unwrap_or_else(|| DATENBURG_EXPORT_FILE.into()),
            status: None,
        };
        if let Some(path) = startup_path {
            app.file_path_buf = path.clone();
            app.open_path(&path, 0.0);
        }
        app
    }

    fn set_status(&mut self, msg: impl Into<String>, now: f64) {
        self.status = Some((msg.into(), now));
    }

    fn sync_formula_bar(&mut self) {
        let key = (self.wb.active_sheet, self.grid.active.row, self.grid.active.col);
        if key != self.last_active_cell && !self.formula_focused {
            self.formula_buf = self
                .wb
                .active()
                .get_raw(self.grid.active.row, self.grid.active.col)
                .to_string();
            self.last_active_cell = key;
        }
        if self.grid.editing {
            self.formula_buf = self.grid.edit_buf.clone();
        }
    }

    fn save_workbook(&mut self, now: f64) {
        let path = self.file_path_buf.trim().to_string();
        let path = if path.is_empty() { WORKBOOK_FILE.to_string() } else { path };
        let result = if path.to_lowercase().ends_with(".csv") {
            std::fs::write(&path, self.wb.active().to_csv()).map_err(|e| e.to_string())
        } else {
            self.wb
                .to_json_pretty()
                .map_err(|e| e.to_string())
                .and_then(|json| std::fs::write(&path, json).map_err(|e| e.to_string()))
        };
        match result {
            Ok(_) => self.set_status(format!("Kaydedildi: {path}"), now),
            Err(e) => self.set_status(format!("Kaydetme hatası: {e}"), now),
        }
    }

    fn open_path(&mut self, path: &str, now: f64) {
        let text = match std::fs::read_to_string(path) {
            Ok(t) => t,
            Err(e) => {
                self.set_status(format!("Dosya okunamadı: {e}"), now);
                return;
            }
        };
        let lower = path.to_lowercase();
        let stem = std::path::Path::new(path)
            .file_stem()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "İçe Aktarılan".into());

        if lower.ends_with(".csv") || lower.ends_with(".tsv") || lower.ends_with(".txt") {
            let delim = if lower.ends_with(".csv") && !text.lines().next().unwrap_or("").contains('\t') {
                if text.lines().next().unwrap_or("").contains(';') { ';' } else { ',' }
            } else {
                '\t'
            };
            let sheet = Sheet::from_delimited(stem, &text, delim);
            self.wb.add_existing_sheet(sheet);
            self.set_status(format!("Tablo içe aktarıldı: {path}"), now);
            return;
        }
        if let Ok(wb) = Workbook::from_json(&text) {
            self.wb = wb;
            self.active_chart = 0;
            self.grid = GridState::default();
            self.last_active_cell = (usize::MAX, 0, 0);
            self.set_status(format!("Çalışma kitabı açıldı: {path}"), now);
            return;
        }
        match serde_json::from_str::<DatenburgTablePayload>(&text) {
            Ok(payload) => {
                self.wb.import_datenburg_payload(payload);
                self.set_status(format!("Datenburg tablosu içe aktarıldı: {path}"), now);
            }
            Err(e) => self.set_status(format!("Tanınmayan dosya biçimi: {e}"), now),
        }
    }

    fn export_datenburg(&mut self, now: f64) {
        let payload = self.wb.active_to_datenburg_payload();
        let out_file = self.datenburg_out_path.clone();
        match serde_json::to_string_pretty(&payload)
            .map_err(|e| e.to_string())
            .and_then(|j| std::fs::write(&out_file, j).map_err(|e| e.to_string()))
        {
            Ok(_) => self.set_status(
                format!(
                    "Datenburg tablosu yazıldı: {out_file} ({} sütun, {} satır)",
                    payload.columns.len(),
                    payload.rows
                ),
                now,
            ),
            Err(e) => self.set_status(format!("Datenburg dışa aktarma hatası: {e}"), now),
        }
    }

    fn create_chart_from_selection(&mut self, now: f64) {
        match ChartSpec::from_selection(&self.wb, self.grid.selection()) {
            Ok(spec) => {
                self.wb.push_undo();
                self.wb.charts.push(spec);
                self.active_chart = self.wb.charts.len() - 1;
                self.chart_viewport.reset();
                self.live_panel_viewport.reset();
                self.show_live_chart_panel = true;
                self.set_status("Seçimden canlı grafik oluşturuldu (hücreler değişince güncellenir).", now);
            }
            Err(e) => self.set_status(e, now),
        }
    }

    fn insert_quick_formula(&mut self, func: &str, now: f64) {
        // Excel AutoSum behaviour: put =FUNC(range) below a vertical selection,
        // or into the active cell using the numeric block directly above it.
        let sel = self.grid.selection().normalized();
        let (target, range) = if sel.row_count() > 1 {
            let target = rustsheet_core::CellCoord::new(sel.end.row + 1, sel.start.col);
            let range = rustsheet_core::CellRange::new(
                sel.start,
                rustsheet_core::CellCoord::new(sel.end.row, sel.start.col),
            );
            (target, range)
        } else {
            let col = sel.start.col;
            let mut top = sel.start.row;
            while top > 0
                && matches!(
                    self.wb.active().get_value(top - 1, col),
                    rustsheet_core::CellValue::Number(_)
                )
            {
                top -= 1;
            }
            if top == sel.start.row {
                self.set_status("Hızlı formül için üstte sayısal veri yok; bir aralık seçin.", now);
                return;
            }
            (
                sel.start,
                rustsheet_core::CellRange::new(
                    rustsheet_core::CellCoord::new(top, col),
                    rustsheet_core::CellCoord::new(sel.start.row - 1, col),
                ),
            )
        };
        let formula = format!("={func}({})", range.to_a1());
        self.wb.set_cell(target.row, target.col, formula.clone());
        self.grid.select_single(target, &self.wb);
        self.last_active_cell = (usize::MAX, 0, 0);
        self.set_status(format!("{} hücresine {formula} eklendi.", target.to_a1()), now);
    }

    // ── UI sections ─────────────────────────────────────────────

    fn top_toolbar(&mut self, ui: &mut egui::Ui, pal: &SheetPalette, now: f64) {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new("RustSheet").strong().size(16.0).color(pal.accent));
            ui.separator();
            for (tab, label) in [
                (MainTab::Sheet, "▦ Hesap Tablosu"),
                (MainTab::Charts, "📈 Grafikler"),
                (MainTab::Doe, "🧪 Deney Matrisi (DoE)"),
            ] {
                if pill_button(ui, pal, label, self.tab == tab, None).clicked() {
                    if self.tab == MainTab::Sheet {
                        self.grid.commit_edit(&mut self.wb);
                    }
                    self.tab = tab;
                }
            }
            ui.separator();
            ui.add(
                egui::TextEdit::singleline(&mut self.file_path_buf)
                    .desired_width(200.0)
                    .hint_text("dosya.json / .csv"),
            )
            .on_hover_text("Açılacak/kaydedilecek dosya yolu (.json çalışma kitabı, .csv/.tsv tablo, Datenburg JSON)");
            if pill_button(ui, pal, "📂 Aç", false, None).clicked() {
                let p = self.file_path_buf.clone();
                self.open_path(&p, now);
            }
            if pill_button(ui, pal, "💾 Kaydet", false, None).clicked() {
                self.save_workbook(now);
            }
            if pill_button(ui, pal, "⇪ Datenburg'a Gönder", false, Some(pal.green))
                .on_hover_text(format!(
                    "Aktif sayfayı birim + X/Y/Z eksen rolleriyle {DATENBURG_EXPORT_FILE} olarak yazar"
                ))
                .clicked()
            {
                self.export_datenburg(now);
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if pill_button(ui, pal, if self.dark { "☀ Açık" } else { "🌙 Koyu" }, false, None)
                    .clicked()
                {
                    self.dark = !self.dark;
                }
                if pill_button(ui, pal, "↷", false, None).on_hover_text("Yinele (Ctrl+Y)").clicked() {
                    self.wb.redo();
                    self.last_active_cell = (usize::MAX, 0, 0);
                }
                if pill_button(ui, pal, "↶", false, None).on_hover_text("Geri Al (Ctrl+Z)").clicked() {
                    self.wb.undo();
                    self.last_active_cell = (usize::MAX, 0, 0);
                }
            });
        });
    }

    fn formula_bar(&mut self, ui: &mut egui::Ui, pal: &SheetPalette, now: f64) {
        ui.horizontal(|ui| {
            let sel = self.grid.selection();
            ui.add_sized(
                [86.0, 24.0],
                egui::Label::new(RichText::new(sel.to_a1()).monospace().strong().color(pal.blue)),
            );
            if pill_button(ui, pal, "fx", self.show_function_browser, None)
                .on_hover_text("Fonksiyon tarayıcısı")
                .clicked()
            {
                self.show_function_browser = !self.show_function_browser;
            }
            for (label, func, tip) in [
                ("Σ Topla", "SUM", "Otomatik TOPLA (AutoSum)"),
                ("Δ Fark", "DIFF", "FARK: aralıkta Maks − Min"),
                ("x̄ Ort.", "AVERAGE", "ORTALAMA"),
                ("Min", "MIN", "MİN"),
                ("Maks", "MAX", "MAK"),
            ] {
                if pill_button(ui, pal, label, false, None).on_hover_text(tip).clicked() {
                    self.grid.commit_edit(&mut self.wb);
                    self.insert_quick_formula(func, now);
                }
            }
            ui.separator();
            let resp = ui.add(
                egui::TextEdit::singleline(&mut self.formula_buf)
                    .font(egui::FontId::monospace(13.0))
                    .desired_width(f32::INFINITY)
                    .hint_text("Değer veya formül girin — ör. =TOPLA(B2:B13), =FARK(C2, D2), =EĞER(C2>24; \"Akma\"; \"Elastik\")"),
            );
            self.formula_focused = resp.has_focus();
            if resp.changed() && self.grid.editing {
                self.grid.edit_buf = self.formula_buf.clone();
            }
            let enter = resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            let escape = ui.input(|i| i.key_pressed(egui::Key::Escape));
            if enter {
                let (r, c) = (self.grid.active.row, self.grid.active.col);
                self.grid.editing = false;
                self.wb.set_cell(r, c, self.formula_buf.clone());
                let next = rustsheet_core::CellCoord::new((r + 1).min(self.wb.active().rows - 1), c);
                self.grid.select_single(next, &self.wb);
                self.last_active_cell = (usize::MAX, 0, 0);
            } else if escape && resp.lost_focus() {
                self.last_active_cell = (usize::MAX, 0, 0);
            }
        });

        if self.show_function_browser {
            egui::Frame::group(ui.style())
                .fill(pal.shell_bg)
                .stroke(Stroke::new(1.0, pal.border))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Fonksiyonlar").strong());
                        ui.add(
                            egui::TextEdit::singleline(&mut self.function_filter)
                                .desired_width(160.0)
                                .hint_text("ara: topla, eğim, trapz…"),
                        );
                        ui.label(
                            RichText::new("Türkçe ve İngilizce adlar eşdeğerdir. Argüman ayırıcı: ',' veya ';'")
                                .color(pal.text_muted)
                                .size(11.0),
                        );
                    });
                    let filter = self.function_filter.to_lowercase();
                    egui::ScrollArea::vertical().max_height(150.0).show(ui, |ui| {
                        egui::Grid::new("fx_grid").striped(true).spacing([12.0, 3.0]).show(ui, |ui| {
                            for doc in FUNCTION_CATALOG {
                                if !filter.is_empty()
                                    && !doc.name.to_lowercase().contains(&filter)
                                    && !doc.tr_alias.to_lowercase().contains(&filter)
                                    && !doc.description.to_lowercase().contains(&filter)
                                {
                                    continue;
                                }
                                ui.label(RichText::new(doc.category).color(pal.text_muted));
                                ui.label(RichText::new(format!("{} / {}", doc.tr_alias, doc.name)).strong());
                                if ui
                                    .link(RichText::new(doc.syntax).monospace())
                                    .on_hover_text("Formül çubuğuna ekle")
                                    .clicked()
                                {
                                    self.formula_buf = doc.syntax.to_string();
                                }
                                ui.label(doc.description);
                                ui.end_row();
                            }
                        });
                    });
                });
        }
    }

    fn sheet_tabs(&mut self, ui: &mut egui::Ui, pal: &SheetPalette) {
        ui.horizontal(|ui| {
            let mut switch_to = None;
            let mut delete_idx = None;
            for i in 0..self.wb.sheets.len() {
                if let Some((ri, buf)) = &mut self.renaming_sheet {
                    if *ri == i {
                        let r = ui.add(egui::TextEdit::singleline(buf).desired_width(120.0));
                        r.request_focus();
                        if r.lost_focus() {
                            let new_name = buf.clone();
                            self.wb.rename_sheet(i, &new_name);
                            self.renaming_sheet = None;
                        }
                        continue;
                    }
                }
                let name = self.wb.sheets[i].name.clone();
                let resp = pill_button(ui, pal, &name, self.wb.active_sheet == i, None);
                if resp.clicked() {
                    switch_to = Some(i);
                }
                if resp.double_clicked() {
                    self.renaming_sheet = Some((i, name.clone()));
                }
                resp.context_menu(|ui| {
                    if ui.button("✎ Yeniden Adlandır").clicked() {
                        self.renaming_sheet = Some((i, name.clone()));
                        ui.close_menu();
                    }
                    if ui.button("🗑 Sayfayı Sil").clicked() {
                        delete_idx = Some(i);
                        ui.close_menu();
                    }
                });
            }
            if pill_button(ui, pal, "+", false, None).on_hover_text("Yeni sayfa").clicked() {
                let n = self.wb.sheets.len() + 1;
                self.wb.add_sheet(format!("Sayfa {n}"));
                self.grid = GridState::default();
            }
            if let Some(i) = switch_to {
                self.grid.commit_edit(&mut self.wb);
                self.wb.active_sheet = i;
                self.grid = GridState::default();
                self.last_active_cell = (usize::MAX, 0, 0);
            }
            if let Some(i) = delete_idx {
                self.wb.remove_sheet(i);
                self.grid = GridState::default();
            }
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui, pal: &SheetPalette, now: f64) {
        ui.horizontal(|ui| {
            if let Some((msg, t)) = &self.status {
                if now - t < 8.0 {
                    ui.label(RichText::new(msg).color(pal.green));
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let stats = self.wb.active().selection_stats(self.grid.selection());
                let f = |v: f64| format_number(v, NumberFormat::Auto);
                if stats.numeric_count > 0 {
                    ui.label(RichText::new(format!("Fark (Maks−Min): {}", f(stats.diff.unwrap_or(0.0)))).strong());
                    ui.separator();
                    ui.label(format!("Maks: {}", f(stats.max.unwrap_or(0.0))));
                    ui.label(format!("Min: {}", f(stats.min.unwrap_or(0.0))));
                    ui.separator();
                    ui.label(format!("Ortalama: {}", f(stats.average.unwrap_or(0.0))));
                    ui.separator();
                    ui.label(RichText::new(format!("Toplam: {}", f(stats.sum))).strong().color(pal.blue));
                    ui.separator();
                }
                ui.label(format!("Sayı: {}", stats.numeric_count));
            });
        });
    }
}

impl eframe::App for RustSheetApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let pal = SheetPalette::from_dark(self.dark);
        pal.apply_visuals(ctx);
        let now = ctx.input(|i| i.time);

        // Global shortcut: Ctrl+S
        if ctx.input(|i| i.modifiers.command && i.key_pressed(egui::Key::S)) {
            self.save_workbook(now);
        }

        egui::TopBottomPanel::top("rs_toolbar")
            .frame(egui::Frame::new().fill(pal.shell_bg).inner_margin(egui::Margin::symmetric(8, 5)))
            .show(ctx, |ui| self.top_toolbar(ui, &pal, now));

        egui::TopBottomPanel::bottom("rs_status")
            .frame(egui::Frame::new().fill(pal.shell_bg).inner_margin(egui::Margin::symmetric(8, 3)))
            .show(ctx, |ui| self.status_bar(ui, &pal, now));

        match self.tab {
            MainTab::Sheet => {
                self.sync_formula_bar();
                egui::TopBottomPanel::top("rs_formula")
                    .frame(egui::Frame::new().fill(pal.panel_bg).inner_margin(egui::Margin::symmetric(8, 4)))
                    .show(ctx, |ui| self.formula_bar(ui, &pal, now));

                egui::TopBottomPanel::bottom("rs_sheet_tabs")
                    .frame(egui::Frame::new().fill(pal.panel_bg).inner_margin(egui::Margin::symmetric(8, 3)))
                    .show(ctx, |ui| {
                        ui.horizontal(|ui| {
                            self.sheet_tabs(ui, &pal);
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if pill_button(ui, &pal, "📈 Seçimden Grafik", false, Some(pal.blue)).clicked() {
                                    self.create_chart_from_selection(now);
                                }
                                let lbl = if self.show_live_chart_panel { "Canlı Grafiği Gizle" } else { "Canlı Grafiği Göster" };
                                if pill_button(ui, &pal, lbl, self.show_live_chart_panel, None).clicked() {
                                    self.show_live_chart_panel = !self.show_live_chart_panel;
                                }
                            });
                        });
                    });

                if self.show_live_chart_panel && !self.wb.charts.is_empty() {
                    egui::SidePanel::right("rs_live_chart")
                        .resizable(true)
                        .default_width(460.0)
                        .min_width(300.0)
                        .frame(egui::Frame::new().fill(pal.panel_bg).inner_margin(egui::Margin::same(6)))
                        .show(ctx, |ui| {
                            if self.active_chart >= self.wb.charts.len() {
                                self.active_chart = self.wb.charts.len() - 1;
                            }
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Canlı Grafik").strong());
                                egui::ComboBox::from_id_salt("live_chart_pick")
                                    .selected_text(self.wb.charts[self.active_chart].title.clone())
                                    .show_ui(ui, |ui| {
                                        for i in 0..self.wb.charts.len() {
                                            let t = self.wb.charts[i].title.clone();
                                            if ui.selectable_value(&mut self.active_chart, i, t).clicked() {
                                                self.live_panel_viewport.reset();
                                            }
                                        }
                                    });
                                if ui.small_button("Düzenle →").clicked() {
                                    self.tab = MainTab::Charts;
                                }
                            });
                            let spec = self.wb.charts[self.active_chart].clone();
                            let h = ui.available_height() - 8.0;
                            draw_chart_canvas(ui, &pal, &self.wb, &spec, &mut self.live_panel_viewport, h);
                        });
                }

                egui::CentralPanel::default()
                    .frame(egui::Frame::new().fill(pal.grid_bg))
                    .show(ctx, |ui| {
                        let action = show_spreadsheet_grid(ui, &pal, &mut self.wb, &mut self.grid, self.formula_focused);
                        if action.create_chart_from_selection {
                            self.create_chart_from_selection(now);
                        }
                        if let Some(msg) = action.status_message {
                            self.set_status(msg, now);
                        }
                    });
            }
            MainTab::Charts => {
                egui::CentralPanel::default()
                    .frame(egui::Frame::new().fill(pal.panel_bg).inner_margin(egui::Margin::same(8)))
                    .show(ctx, |ui| {
                        let mut msg = None;
                        show_charts_tab(ui, &pal, &mut self.wb, &mut self.active_chart, &mut self.chart_viewport, &mut msg);
                        if let Some(m) = msg {
                            self.set_status(m, now);
                        }
                    });
            }
            MainTab::Doe => {
                egui::CentralPanel::default()
                    .frame(egui::Frame::new().fill(pal.panel_bg).inner_margin(egui::Margin::same(8)))
                    .show(ctx, |ui| {
                        ui.horizontal(|ui| {
                            if pill_button(
                                ui,
                                &pal,
                                "⊞ Çapraz Matris (X × Y → Liste)",
                                self.doe_mode == DoeSubMode::CrossMatrix,
                                None,
                            )
                            .clicked()
                            {
                                self.doe_mode = DoeSubMode::CrossMatrix;
                            }
                            if pill_button(
                                ui,
                                &pal,
                                "⚙ Otomatik DoE / LHS (RustMech)",
                                self.doe_mode == DoeSubMode::AutoDoe,
                                None,
                            )
                            .clicked()
                            {
                                self.doe_mode = DoeSubMode::AutoDoe;
                            }
                        });
                        ui.separator();

                        match self.doe_mode {
                            DoeSubMode::CrossMatrix => {
                                let act = show_cross_matrix_workspace(
                                    ui,
                                    &pal,
                                    &mut self.wb,
                                    self.grid.selection(),
                                    &mut self.cross_matrix,
                                );
                                if let Some(m) = act.status_message {
                                    self.set_status(m, now);
                                }
                                if let Some(ci) = act.switch_to_chart {
                                    self.active_chart = ci;
                                    self.chart_viewport.reset();
                                    self.tab = MainTab::Charts;
                                } else if act.switch_to_sheet {
                                    self.tab = MainTab::Sheet;
                                    self.grid = GridState::default();
                                    self.last_active_cell = (usize::MAX, 0, 0);
                                }
                            }
                            DoeSubMode::AutoDoe => {
                                let action = show_doe_tab(ui, &pal, &mut self.wb, &mut self.doe);
                                if let Some(m) = action.status_message {
                                    self.set_status(m, now);
                                }
                                if action.switch_to_sheet {
                                    self.tab = MainTab::Sheet;
                                    self.grid = GridState::default();
                                    self.last_active_cell = (usize::MAX, 0, 0);
                                }
                            }
                        }
                    });
            }
        }
    }

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        storage.set_string(STORAGE_DARK_KEY, if self.dark { "1".into() } else { "0".into() });
        storage.set_string(STORAGE_TAB_KEY, self.tab.to_index().to_string());
        storage.set_string(STORAGE_PANEL_KEY, if self.show_live_chart_panel { "1".into() } else { "0".into() });
    }
}
