use egui::{Align2, Color32, CornerRadius, FontId, Key, Pos2, Rect, Sense, Stroke, Ui, Vec2};
use rustsheet_core::{
    col_to_letters, AxisRole, CellAlign, CellCoord, CellRange, CellValue, Workbook,
};

use crate::theme::SheetPalette;

pub const ROW_HEADER_W: f32 = 46.0;
pub const COL_HEADER_H: f32 = 25.0;

/// Actions returned from the grid to the parent app shell.
#[derive(Debug, Default)]
pub struct GridAction {
    pub create_chart_from_selection: bool,
    pub status_message: Option<String>,
}

/// Interactive spreadsheet grid state (selection, inline edit, column resize, fill handle).
pub struct GridState {
    pub active: CellCoord,
    pub anchor: CellCoord,
    pub editing: bool,
    pub edit_buf: String,
    pub request_edit_focus: bool,
    pub drag_selecting: bool,
    pub fill_dragging: bool,
    pub fill_target: Option<CellCoord>,
    pub resizing_col: Option<usize>,
    pub resize_start_x: f32,
    pub resize_orig_w: f32,
}

impl Default for GridState {
    fn default() -> Self {
        Self {
            active: CellCoord::new(1, 2),
            anchor: CellCoord::new(1, 2),
            editing: false,
            edit_buf: String::new(),
            request_edit_focus: false,
            drag_selecting: false,
            fill_dragging: false,
            fill_target: None,
            resizing_col: None,
            resize_start_x: 0.0,
            resize_orig_w: 100.0,
        }
    }
}

impl GridState {
    pub fn selection(&self) -> CellRange {
        CellRange::new(self.anchor, self.active)
    }

    pub fn select_single(&mut self, coord: CellCoord, wb: &Workbook) {
        self.active = coord;
        self.anchor = coord;
        self.editing = false;
        self.edit_buf = wb.active().get_raw(coord.row, coord.col).to_string();
    }

    pub fn begin_edit(&mut self, wb: &Workbook, initial_char: Option<String>) {
        self.editing = true;
        self.request_edit_focus = true;
        self.edit_buf = match initial_char {
            Some(ch) => ch,
            None => wb.active().get_raw(self.active.row, self.active.col).to_string(),
        };
    }

    pub fn commit_edit(&mut self, wb: &mut Workbook) {
        if self.editing {
            let new_raw = self.edit_buf.clone();
            let old_raw = wb.active().get_raw(self.active.row, self.active.col);
            if new_raw != old_raw {
                wb.set_cell(self.active.row, self.active.col, new_raw);
            }
            self.editing = false;
        }
    }

    pub fn cancel_edit(&mut self, wb: &Workbook) {
        self.editing = false;
        self.edit_buf = wb.active().get_raw(self.active.row, self.active.col).to_string();
    }
}

/// Render the virtualized Excel grid inside the available space.
pub fn show_spreadsheet_grid(
    ui: &mut Ui,
    pal: &SheetPalette,
    wb: &mut Workbook,
    state: &mut GridState,
    formula_bar_focused: bool,
) -> GridAction {
    let mut action = GridAction::default();
    let sheet_rows = wb.active().rows;
    let sheet_cols = wb.active().cols;
    let row_h = wb.active().row_height;

    // Clamp selection to sheet dimensions
    state.active.row = state.active.row.min(sheet_rows.saturating_sub(1));
    state.active.col = state.active.col.min(sheet_cols.saturating_sub(1));
    state.anchor.row = state.anchor.row.min(sheet_rows.saturating_sub(1));
    state.anchor.col = state.anchor.col.min(sheet_cols.saturating_sub(1));

    // Handle keyboard shortcuts when neither formula bar nor inline editor is focused
    if !formula_bar_focused && !state.editing && !ui.ctx().wants_keyboard_input() {
        handle_grid_keyboard(ui, wb, state, &mut action);
    }

    // Compute cumulative column X offsets
    let mut col_x: Vec<f32> = Vec::with_capacity(sheet_cols + 1);
    let mut acc_x = ROW_HEADER_W;
    col_x.push(acc_x);
    for c in 0..sheet_cols {
        acc_x += wb.active().col_width(c);
        col_x.push(acc_x);
    }
    let total_w = acc_x + 24.0;
    let total_h = COL_HEADER_H + (sheet_rows as f32) * row_h + 24.0;

    egui::ScrollArea::both()
        .id_salt(("rustsheet_grid_scroll", wb.active_sheet))
        .auto_shrink([false, false])
        .show_viewport(ui, |ui, viewport| {
            let (canvas_rect, resp) =
                ui.allocate_exact_size(Vec2::new(total_w, total_h), Sense::click_and_drag());
            let origin = canvas_rect.min;

            // Visible row & column bounds for virtualization
            let vis_top = viewport.min.y;
            let vis_bot = viewport.max.y;
            let vis_left = viewport.min.x;
            let vis_right = viewport.max.x;

            let first_row = (((vis_top - COL_HEADER_H) / row_h).floor().max(0.0) as usize)
                .min(sheet_rows.saturating_sub(1));
            let last_row = (((vis_bot - COL_HEADER_H) / row_h).ceil().max(0.0) as usize)
                .min(sheet_rows.saturating_sub(1));

            let first_col = col_x
                .partition_point(|&x| x < vis_left)
                .saturating_sub(1)
                .min(sheet_cols.saturating_sub(1));
            let last_col = col_x
                .partition_point(|&x| x <= vis_right)
                .min(sheet_cols.saturating_sub(1));

            let p = ui.painter_at(Rect::from_min_max(
                Pos2::new(origin.x + vis_left, origin.y + vis_top),
                Pos2::new(origin.x + vis_right, origin.y + vis_bot),
            ));

            // Background
            p.rect_filled(
                Rect::from_min_max(
                    Pos2::new(origin.x + vis_left, origin.y + vis_top),
                    Pos2::new(origin.x + vis_right, origin.y + vis_bot),
                ),
                CornerRadius::ZERO,
                pal.grid_bg,
            );

            let sel = state.selection().normalized();
            let header_y = origin.y + vis_top; // sticky column header at top of viewport
            let row_hdr_x = origin.x + vis_left; // sticky row header at left of viewport

            // Helper: map screen Pos2 -> cell coord
            let pos_to_cell = |pos: Pos2| -> Option<CellCoord> {
                let lx = pos.x - origin.x;
                let ly = pos.y - origin.y;
                if lx < ROW_HEADER_W || ly < COL_HEADER_H {
                    return None;
                }
                let r = ((ly - COL_HEADER_H) / row_h).floor() as usize;
                let c = col_x.partition_point(|&x| x <= lx).saturating_sub(1);
                if r < sheet_rows && c < sheet_cols {
                    Some(CellCoord::new(r, c))
                } else {
                    None
                }
            };

            // 1. Paint visible data cells
            let mut hover_error_tip: Option<(Pos2, String)> = None;
            let hover_pos = resp.hover_pos();

            for r in first_row..=last_row {
                let cy0 = origin.y + COL_HEADER_H + (r as f32) * row_h;
                let cy1 = cy0 + row_h;
                for c in first_col..=last_col {
                    let cx0 = origin.x + col_x[c];
                    let cx1 = origin.x + col_x[c + 1];
                    let cell_rect = Rect::from_min_max(Pos2::new(cx0, cy0), Pos2::new(cx1, cy1));

                    let cell_opt = wb.active().get(r, c);
                    // Custom cell background
                    if let Some(cell) = cell_opt {
                        if let Some([br, bg, bb]) = cell.style.bg_rgb {
                            let bg_col = if pal.dark {
                                Color32::from_rgb(br / 3, bg / 3, bb / 3)
                            } else {
                                Color32::from_rgb(br, bg, bb)
                            };
                            p.rect_filled(cell_rect, CornerRadius::ZERO, bg_col);
                        }
                    }

                    // Selection highlight tint
                    if sel.contains(CellCoord::new(r, c)) {
                        p.rect_filled(cell_rect, CornerRadius::ZERO, pal.selection_fill);
                    }

                    // Grid lines
                    p.line_segment(
                        [Pos2::new(cx0, cy1), Pos2::new(cx1, cy1)],
                        Stroke::new(0.8, pal.grid_line),
                    );
                    p.line_segment(
                        [Pos2::new(cx1, cy0), Pos2::new(cx1, cy1)],
                        Stroke::new(0.8, pal.grid_line),
                    );

                    // Cell content (skip active cell while inline editor is open)
                    if !(state.editing && state.active == CellCoord::new(r, c)) {
                        if let Some(cell) = cell_opt {
                            let txt = cell.display_text();
                            if !txt.is_empty() {
                                let is_error = matches!(cell.value, CellValue::Error(_));
                                let is_num = matches!(cell.value, CellValue::Number(_));
                                let fg = if is_error {
                                    pal.red
                                } else if let Some([fr, fg, fb]) = cell.style.fg_rgb {
                                    if pal.dark {
                                        pal.text
                                    } else {
                                        Color32::from_rgb(fr, fg, fb)
                                    }
                                } else {
                                    pal.text
                                };
                                let font = if cell.style.bold {
                                    FontId::proportional(12.5)
                                } else {
                                    FontId::proportional(12.0)
                                };
                                let align = match cell.style.align {
                                    CellAlign::Left => Align2::LEFT_CENTER,
                                    CellAlign::Center => Align2::CENTER_CENTER,
                                    CellAlign::Right => Align2::RIGHT_CENTER,
                                    CellAlign::Auto => {
                                        if is_num {
                                            Align2::RIGHT_CENTER
                                        } else {
                                            Align2::LEFT_CENTER
                                        }
                                    }
                                };
                                let tx = match align {
                                    Align2::LEFT_CENTER => cx0 + 5.0,
                                    Align2::CENTER_CENTER => cell_rect.center().x,
                                    _ => cx1 - 6.0,
                                };
                                let cell_painter = ui.painter_at(cell_rect.shrink(1.0));
                                cell_painter.text(
                                    Pos2::new(tx, cell_rect.center().y),
                                    align,
                                    txt,
                                    font,
                                    fg,
                                );
                                // Subtle blue formula indicator dot at top-left
                                if cell.is_formula() && !is_error {
                                    cell_painter.rect_filled(
                                        Rect::from_min_size(
                                            Pos2::new(cx0 + 1.0, cy0 + 1.0),
                                            Vec2::splat(3.5),
                                        ),
                                        CornerRadius::ZERO,
                                        pal.blue,
                                    );
                                }
                                if let CellValue::Error(err) = &cell.value {
                                    // Red error corner badge
                                    cell_painter.add(egui::Shape::convex_polygon(
                                        vec![
                                            Pos2::new(cx1 - 7.0, cy0),
                                            Pos2::new(cx1, cy0),
                                            Pos2::new(cx1, cy0 + 7.0),
                                        ],
                                        pal.red,
                                        Stroke::NONE,
                                    ));
                                    if let Some(hp) = hover_pos {
                                        if cell_rect.contains(hp) {
                                            hover_error_tip = Some((hp, err.detail()));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // 2. Selection outer border & Excel fill handle dot
            let sel_rect = Rect::from_min_max(
                Pos2::new(
                    origin.x + col_x[sel.start.col],
                    origin.y + COL_HEADER_H + sel.start.row as f32 * row_h,
                ),
                Pos2::new(
                    origin.x + col_x[sel.end.col + 1],
                    origin.y + COL_HEADER_H + (sel.end.row + 1) as f32 * row_h,
                ),
            );
            p.rect_stroke(
                sel_rect,
                CornerRadius::ZERO,
                Stroke::new(2.0, pal.selection_stroke),
                egui::StrokeKind::Inside,
            );
            let handle_rect = Rect::from_center_size(sel_rect.right_bottom(), Vec2::splat(8.0));
            p.rect_filled(handle_rect, CornerRadius::same(1), pal.selection_stroke);
            p.rect_stroke(
                handle_rect,
                CornerRadius::same(1),
                Stroke::new(1.0, Color32::WHITE),
                egui::StrokeKind::Outside,
            );

            // Preview dashed rectangle while dragging fill handle
            if state.fill_dragging {
                if let Some(ft) = state.fill_target {
                    let preview_range = CellRange::new(sel.start, ft).normalized();
                    let pr = Rect::from_min_max(
                        Pos2::new(
                            origin.x + col_x[preview_range.start.col],
                            origin.y + COL_HEADER_H + preview_range.start.row as f32 * row_h,
                        ),
                        Pos2::new(
                            origin.x + col_x[preview_range.end.col + 1],
                            origin.y + COL_HEADER_H + (preview_range.end.row + 1) as f32 * row_h,
                        ),
                    );
                    p.rect_stroke(
                        pr,
                        CornerRadius::ZERO,
                        Stroke::new(1.6, pal.accent),
                        egui::StrokeKind::Inside,
                    );
                }
            }

            // 3. Sticky Column Headers (A, B, C + Datenburg X/Y/Z axis badges)
            let mut header_clicked_col: Option<usize> = None;
            let mut col_context_target: Option<usize> = None;
            for c in first_col..=last_col {
                let cx0 = origin.x + col_x[c];
                let cx1 = origin.x + col_x[c + 1];
                let hrect = Rect::from_min_max(
                    Pos2::new(cx0, header_y),
                    Pos2::new(cx1, header_y + COL_HEADER_H),
                );
                let is_sel_col = c >= sel.start.col && c <= sel.end.col;
                p.rect_filled(
                    hrect,
                    CornerRadius::ZERO,
                    if is_sel_col {
                        pal.header_active_bg
                    } else {
                        pal.header_bg
                    },
                );
                p.rect_stroke(
                    hrect,
                    CornerRadius::ZERO,
                    Stroke::new(0.8, pal.border),
                    egui::StrokeKind::Inside,
                );
                let letter = col_to_letters(c);
                let axis = wb.active().col_meta(c).axis;
                let label = if axis == AxisRole::None {
                    letter
                } else {
                    format!("{letter} [{}]", axis.label())
                };
                p.text(
                    hrect.center(),
                    Align2::CENTER_CENTER,
                    label,
                    FontId::proportional(11.5),
                    if axis != AxisRole::None {
                        pal.blue
                    } else {
                        pal.text
                    },
                );

                // Column resize border detection
                if let Some(hp) = hover_pos {
                    if hp.y >= hrect.top() && hp.y <= hrect.bottom() && (hp.x - cx1).abs() <= 4.5 {
                        ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
                        if ui.input(|i| i.pointer.primary_pressed()) {
                            state.resizing_col = Some(c);
                            state.resize_start_x = hp.x;
                            state.resize_orig_w = wb.active().col_width(c);
                        }
                    } else if hrect.contains(hp) && resp.clicked() {
                        header_clicked_col = Some(c);
                    } else if hrect.contains(hp) && resp.secondary_clicked() {
                        col_context_target = Some(c);
                    }
                }
            }

            // 4. Sticky Row Headers (1, 2, 3...)
            let mut row_clicked: Option<usize> = None;
            for r in first_row..=last_row {
                let cy0 = origin.y + COL_HEADER_H + (r as f32) * row_h;
                let cy1 = cy0 + row_h;
                let rrect = Rect::from_min_max(
                    Pos2::new(row_hdr_x, cy0),
                    Pos2::new(row_hdr_x + ROW_HEADER_W, cy1),
                );
                let is_sel_row = r >= sel.start.row && r <= sel.end.row;
                p.rect_filled(
                    rrect,
                    CornerRadius::ZERO,
                    if is_sel_row {
                        pal.header_active_bg
                    } else {
                        pal.header_bg
                    },
                );
                p.rect_stroke(
                    rrect,
                    CornerRadius::ZERO,
                    Stroke::new(0.8, pal.border),
                    egui::StrokeKind::Inside,
                );
                p.text(
                    rrect.center(),
                    Align2::CENTER_CENTER,
                    (r + 1).to_string(),
                    FontId::monospace(10.5),
                    pal.text_muted,
                );
                if let Some(hp) = hover_pos {
                    if rrect.contains(hp) && resp.clicked() {
                        row_clicked = Some(r);
                    }
                }
            }

            // 5. Sticky Top-Left Corner Box
            let corner_rect = Rect::from_min_size(
                Pos2::new(row_hdr_x, header_y),
                Vec2::new(ROW_HEADER_W, COL_HEADER_H),
            );
            p.rect_filled(corner_rect, CornerRadius::ZERO, pal.header_bg);
            p.rect_stroke(
                corner_rect,
                CornerRadius::ZERO,
                Stroke::new(0.8, pal.border),
                egui::StrokeKind::Inside,
            );

            // Handle active column resize drag
            if let Some(rc) = state.resizing_col {
                ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
                if ui.input(|i| i.pointer.primary_down()) {
                    if let Some(pos) = ui.input(|i| i.pointer.interact_pos()) {
                        let nw = state.resize_orig_w + (pos.x - state.resize_start_x);
                        wb.active_mut().set_col_width(rc, nw);
                    }
                } else {
                    state.resizing_col = None;
                }
            }

            // Pointer interactions on grid cells
            if state.resizing_col.is_none() {
                if let Some(c) = header_clicked_col {
                    state.commit_edit(wb);
                    let (used_r, _) = wb.active().used_extent();
                    state.anchor = CellCoord::new(0, c);
                    state.active = CellCoord::new(used_r.saturating_sub(1).max(0), c);
                    state.edit_buf = wb.active().get_raw(0, c).to_string();
                } else if let Some(r) = row_clicked {
                    state.commit_edit(wb);
                    let (_, used_c) = wb.active().used_extent();
                    state.anchor = CellCoord::new(r, 0);
                    state.active = CellCoord::new(r, used_c.saturating_sub(1).max(0));
                    state.edit_buf = wb.active().get_raw(r, 0).to_string();
                } else if resp.drag_started() {
                    if let Some(pos) = resp.interact_pointer_pos() {
                        if handle_rect.expand(4.0).contains(pos) {
                            state.commit_edit(wb);
                            state.fill_dragging = true;
                            state.fill_target = Some(sel.end);
                        } else if pos.y > header_y + COL_HEADER_H && pos.x > row_hdr_x + ROW_HEADER_W {
                            if let Some(coord) = pos_to_cell(pos) {
                                state.commit_edit(wb);
                                state.anchor = coord;
                                state.active = coord;
                                state.edit_buf = wb.active().get_raw(coord.row, coord.col).to_string();
                                state.drag_selecting = true;
                            }
                        }
                    }
                } else if resp.dragged() {
                    if let Some(pos) = resp.interact_pointer_pos() {
                        if let Some(coord) = pos_to_cell(pos) {
                            if state.fill_dragging {
                                state.fill_target = Some(coord);
                            } else if state.drag_selecting {
                                state.active = coord;
                            }
                        }
                    }
                } else if resp.drag_stopped() {
                    if state.fill_dragging {
                        if let Some(ft) = state.fill_target {
                            let target_range = CellRange::new(sel.start, ft).normalized();
                            if target_range.end.row > sel.end.row {
                                wb.fill_down(CellRange::new(
                                    sel.start,
                                    CellCoord::new(target_range.end.row, sel.end.col),
                                ));
                                state.anchor = sel.start;
                                state.active = CellCoord::new(target_range.end.row, sel.end.col);
                                action.status_message = Some("Formül / seri aşağı dolduruldu.".into());
                            } else if target_range.end.col > sel.end.col {
                                wb.fill_right(CellRange::new(
                                    sel.start,
                                    CellCoord::new(sel.end.row, target_range.end.col),
                                ));
                                state.anchor = sel.start;
                                state.active = CellCoord::new(sel.end.row, target_range.end.col);
                                action.status_message = Some("Formül / seri sağa dolduruldu.".into());
                            }
                        }
                    }
                    state.fill_dragging = false;
                    state.fill_target = None;
                    state.drag_selecting = false;
                } else if resp.double_clicked() {
                    if let Some(pos) = resp.interact_pointer_pos() {
                        if pos.y > header_y + COL_HEADER_H && pos.x > row_hdr_x + ROW_HEADER_W {
                            if let Some(coord) = pos_to_cell(pos) {
                                state.select_single(coord, wb);
                                state.begin_edit(wb, None);
                            }
                        }
                    }
                } else if resp.clicked() {
                    if let Some(pos) = resp.interact_pointer_pos() {
                        if pos.y > header_y + COL_HEADER_H && pos.x > row_hdr_x + ROW_HEADER_W {
                            if let Some(coord) = pos_to_cell(pos) {
                                state.commit_edit(wb);
                                if ui.input(|i| i.modifiers.shift) {
                                    state.active = coord;
                                } else {
                                    state.select_single(coord, wb);
                                }
                            }
                        }
                    }
                }
            }

            // Right-click context menu on grid
            resp.context_menu(|ui| {
                let target_col = col_context_target.unwrap_or(state.active.col);
                if ui.button("📋 Kopyala (TSV)").clicked() {
                    let tsv = wb.active().range_to_tsv(state.selection(), false);
                    ui.ctx().copy_text(tsv);
                    action.status_message = Some("Seçim panoya kopyalandı.".into());
                    ui.close_menu();
                }
                if ui.button("📈 Seçimden Grafik Oluştur").clicked() {
                    action.create_chart_from_selection = true;
                    ui.close_menu();
                }
                ui.separator();
                if ui.button("↓ Aşağı Doldur (Ctrl+D)").clicked() {
                    wb.fill_down(state.selection());
                    ui.close_menu();
                }
                if ui.button("→ Sağa Doldur (Ctrl+R)").clicked() {
                    wb.fill_right(state.selection());
                    ui.close_menu();
                }
                ui.separator();
                if ui
                    .button(format!("↑ Sütunu Sırala A→Z ({})", col_to_letters(target_col)))
                    .clicked()
                {
                    wb.push_undo();
                    wb.active_mut().sort_by_column(target_col, true);
                    wb.recalculate();
                    ui.close_menu();
                }
                if ui
                    .button(format!("↓ Sütunu Sırala Z→A ({})", col_to_letters(target_col)))
                    .clicked()
                {
                    wb.push_undo();
                    wb.active_mut().sort_by_column(target_col, false);
                    wb.recalculate();
                    ui.close_menu();
                }
                ui.separator();
                ui.menu_button("Datenburg Eksen Rolü", |ui| {
                    for (role, lbl) in [
                        (AxisRole::X, "X Ekseni"),
                        (AxisRole::Y, "Y Ekseni"),
                        (AxisRole::Z, "Z Ekseni"),
                        (AxisRole::None, "Rolü Temizle"),
                    ] {
                        if ui.button(lbl).clicked() {
                            let sheet = wb.active_mut();
                            sheet.ensure_size(sheet.rows, target_col + 1);
                            sheet.columns[target_col].axis = role;
                            ui.close_menu();
                        }
                    }
                });
                ui.separator();
                if ui.button("+ Üste Satır Ekle").clicked() {
                    wb.push_undo();
                    wb.active_mut().insert_row(state.active.row);
                    wb.recalculate();
                    ui.close_menu();
                }
                if ui.button("− Satırı Sil").clicked() {
                    wb.push_undo();
                    wb.active_mut().delete_row(state.active.row);
                    wb.recalculate();
                    ui.close_menu();
                }
                if ui.button("+ Sola Sütun Ekle").clicked() {
                    wb.push_undo();
                    wb.active_mut().insert_col(target_col);
                    wb.recalculate();
                    ui.close_menu();
                }
                if ui.button("− Sütunu Sil").clicked() {
                    wb.push_undo();
                    wb.active_mut().delete_col(target_col);
                    wb.recalculate();
                    ui.close_menu();
                }
                ui.separator();
                if ui.button("🗑 Seçimi Temizle").clicked() {
                    wb.clear_range(state.selection());
                    ui.close_menu();
                }
            });

            // 6. Active inline cell TextEdit overlay
            if state.editing {
                let ar = state.active.row;
                let ac = state.active.col;
                let edit_rect = Rect::from_min_max(
                    Pos2::new(origin.x + col_x[ac], origin.y + COL_HEADER_H + ar as f32 * row_h),
                    Pos2::new(
                        origin.x + col_x[ac + 1],
                        origin.y + COL_HEADER_H + (ar + 1) as f32 * row_h,
                    ),
                );
                let te_resp = ui.put(
                    edit_rect,
                    egui::TextEdit::singleline(&mut state.edit_buf)
                        .font(FontId::monospace(12.5))
                        .margin(egui::Margin::symmetric(4, 2)),
                );
                if state.request_edit_focus {
                    te_resp.request_focus();
                    state.request_edit_focus = false;
                }
                if ui.input(|i| i.key_pressed(Key::Enter)) {
                    state.commit_edit(wb);
                    let next_r = (state.active.row + 1).min(sheet_rows - 1);
                    state.select_single(CellCoord::new(next_r, state.active.col), wb);
                } else if ui.input(|i| i.key_pressed(Key::Tab)) {
                    state.commit_edit(wb);
                    let next_c = (state.active.col + 1).min(sheet_cols - 1);
                    state.select_single(CellCoord::new(state.active.row, next_c), wb);
                } else if ui.input(|i| i.key_pressed(Key::Escape)) {
                    state.cancel_edit(wb);
                }
            }

            // 7. Error tooltip popup if hovering an error cell
            if let Some((hp, detail)) = hover_error_tip {
                let g = p.layout_no_wrap(detail.clone(), FontId::proportional(11.5), Color32::WHITE);
                let tip_r = Rect::from_min_size(
                    Pos2::new(hp.x + 12.0, hp.y + 12.0),
                    Vec2::new(g.size().x + 14.0, 22.0),
                );
                p.rect_filled(tip_r, CornerRadius::same(4), pal.red);
                p.text(
                    tip_r.center(),
                    Align2::CENTER_CENTER,
                    detail,
                    FontId::proportional(11.5),
                    Color32::WHITE,
                );
            }
        });

    action
}

fn handle_grid_keyboard(
    ui: &mut Ui,
    wb: &mut Workbook,
    state: &mut GridState,
    action: &mut GridAction,
) {
    let rows = wb.active().rows;
    let cols = wb.active().cols;

    let (cmd, shift, mut move_delta, enter_pressed, f2_pressed, del_pressed, typed_text, pasted) =
        ui.input(|i| {
            let cmd = i.modifiers.command;
            let shift = i.modifiers.shift;
            let mut d = (0isize, 0isize);
            if i.key_pressed(Key::ArrowUp) {
                d.0 = -1;
            } else if i.key_pressed(Key::ArrowDown) {
                d.0 = 1;
            } else if i.key_pressed(Key::ArrowLeft) {
                d.1 = -1;
            } else if i.key_pressed(Key::ArrowRight) {
                d.1 = 1;
            } else if i.key_pressed(Key::Tab) {
                d.1 = if shift { -1 } else { 1 };
            }
            let enter = i.key_pressed(Key::Enter);
            let f2 = i.key_pressed(Key::F2);
            let del = i.key_pressed(Key::Delete) || i.key_pressed(Key::Backspace);
            let mut text = None;
            let mut paste_str = None;
            for ev in &i.events {
                match ev {
                    egui::Event::Text(s) if !cmd && !s.is_empty() && !s.chars().all(char::is_control) => {
                        text = Some(s.clone());
                    }
                    egui::Event::Paste(s) => {
                        paste_str = Some(s.clone());
                    }
                    _ => {}
                }
            }
            (cmd, shift, d, enter, f2, del, text, paste_str)
        });

    // Ctrl shortcuts
    if cmd {
        if ui.input(|i| i.key_pressed(Key::C)) {
            let tsv = wb.active().range_to_tsv(state.selection(), false);
            ui.ctx().copy_text(tsv);
            action.status_message = Some("Panoya kopyalandı (Excel TSV).".into());
            return;
        }
        if ui.input(|i| i.key_pressed(Key::X)) {
            let tsv = wb.active().range_to_tsv(state.selection(), true);
            ui.ctx().copy_text(tsv);
            wb.clear_range(state.selection());
            action.status_message = Some("Kesildi ve panoya kopyalandı.".into());
            return;
        }
        if ui.input(|i| i.key_pressed(Key::Z)) {
            if wb.undo() {
                state.edit_buf = wb.active().get_raw(state.active.row, state.active.col).to_string();
                action.status_message = Some("Geri alındı.".into());
            }
            return;
        }
        if ui.input(|i| i.key_pressed(Key::Y)) {
            if wb.redo() {
                state.edit_buf = wb.active().get_raw(state.active.row, state.active.col).to_string();
                action.status_message = Some("Yinelendi.".into());
            }
            return;
        }
        if ui.input(|i| i.key_pressed(Key::D)) {
            wb.fill_down(state.selection());
            action.status_message = Some("Aşağı dolduruldu.".into());
            return;
        }
        if ui.input(|i| i.key_pressed(Key::R)) {
            wb.fill_right(state.selection());
            action.status_message = Some("Sağa dolduruldu.".into());
            return;
        }
    }

    if let Some(pasted_text) = pasted {
        let range = wb.paste_tsv(state.active, &pasted_text);
        state.anchor = range.start;
        state.active = range.end;
        state.edit_buf = wb.active().get_raw(state.active.row, state.active.col).to_string();
        action.status_message = Some(format!(
            "{}×{} hücre yapıştırıldı.",
            range.row_count(),
            range.col_count()
        ));
        return;
    }

    if enter_pressed {
        if shift {
            move_delta = (-1, 0);
        } else {
            state.begin_edit(wb, None);
            return;
        }
    }

    if f2_pressed {
        state.begin_edit(wb, None);
        return;
    }

    if del_pressed {
        wb.clear_range(state.selection());
        state.edit_buf.clear();
        return;
    }

    if let Some(ch) = typed_text {
        state.begin_edit(wb, Some(ch));
        return;
    }

    if move_delta != (0, 0) {
        let nr = (state.active.row as isize + move_delta.0).clamp(0, rows as isize - 1) as usize;
        let nc = (state.active.col as isize + move_delta.1).clamp(0, cols as isize - 1) as usize;
        if shift {
            state.active = CellCoord::new(nr, nc);
        } else {
            state.select_single(CellCoord::new(nr, nc), wb);
        }
    }
}
