use serde::{Deserialize, Serialize};

use crate::cell::{col_to_letters, CellAlign, CellRange, CellStyle, NumberFormat};
use crate::chart::{ChartKind, ChartSeriesSpec, ChartSpec, CHART_PALETTE};
use crate::workbook::{header_cell_style, summary_cell_style, AxisRole, ColumnMeta, Sheet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum FlattenOrder {
    /// Group by each X value, iterating all Y values: (x1, y1), (x1, y2), ..., (x2, y1)...
    #[default]
    ByXThenY,
    /// Group by each Y value, iterating all X values: (y1, x1), (y1, x2), ..., (y2, x1)...
    ByYThenX,
}

impl FlattenOrder {
    pub fn label_tr(self) -> &'static str {
        match self {
            FlattenOrder::ByXThenY => "Her X için Y sonuçları (X → Y)",
            FlattenOrder::ByYThenX => "Her Y için X sonuçları (Y → X)",
        }
    }
}

/// One flattened record produced from cell `(row_idx, col_idx)` of a 2D `CrossMatrix`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FlattenedEntry {
    pub index: usize,
    pub row_idx: usize,
    pub col_idx: usize,
    pub x_label: String,
    pub y_label: String,
    /// Coordinate tag such as `x1y1`, `x1y2` (1-based).
    pub coord_tag: String,
    pub result: String,
}

/// Interactive 2D Experiment Matrix (`X` along rows, `Y` along columns, results/experiments in cells).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossMatrix {
    pub title: String,
    pub x_name: String,
    pub x_unit: String,
    pub y_name: String,
    pub y_unit: String,
    pub result_name: String,
    pub result_unit: String,
    /// Row headers (X variable levels: x1, x2, ...).
    pub x_values: Vec<String>,
    /// Column headers (Y variable levels: y1, y2, ...).
    pub y_values: Vec<String>,
    /// 2D cell grid indexed `[row_idx][col_idx]`.
    pub cells: Vec<Vec<String>>,
}

impl Default for CrossMatrix {
    fn default() -> Self {
        Self::engineering_example()
    }
}

impl CrossMatrix {
    /// Ready-to-use engineering example (X = Katı Oranı %, Y = Hücre Boyutu mm, Z = Elastik Modül MPa).
    pub fn engineering_example() -> Self {
        Self {
            title: "Çapraz Deney Matrisi".into(),
            x_name: "Katı Oranı".into(),
            x_unit: "%".into(),
            y_name: "Hücre Boyutu".into(),
            y_unit: "mm".into(),
            result_name: "Elastik Modül".into(),
            result_unit: "MPa".into(),
            x_values: vec!["15".into(), "25".into(), "35".into()],
            y_values: vec!["4".into(), "6".into(), "8".into()],
            cells: vec![
                vec!["120.5".into(), "110.2".into(), "98.4".into()],
                vec!["240.1".into(), "215.8".into(), "195.0".into()],
                vec!["385.0".into(), "350.4".into(), "312.7".into()],
            ],
        }
    }

    /// Coordinate-code example (`x1y1`, `x1y2`, ...) matching the user's mental model.
    pub fn coordinate_template(rows: usize, cols: usize) -> Self {
        let rows = rows.clamp(1, 100);
        let cols = cols.clamp(1, 100);
        let x_values: Vec<String> = (1..=rows).map(|r| format!("x{r}")).collect();
        let y_values: Vec<String> = (1..=cols).map(|c| format!("y{c}")).collect();
        let mut cells = Vec::with_capacity(rows);
        for r in 0..rows {
            let mut row = Vec::with_capacity(cols);
            for c in 0..cols {
                row.push(format!("x{}y{}", r + 1, c + 1));
            }
            cells.push(row);
        }
        Self {
            title: "Deney Matrisi (X × Y)".into(),
            x_name: "X Değişkeni".into(),
            x_unit: String::new(),
            y_name: "Y Değişkeni".into(),
            y_unit: String::new(),
            result_name: "Sonuç / Deney".into(),
            result_unit: String::new(),
            x_values,
            y_values,
            cells,
        }
    }

    pub fn x_header(&self) -> String {
        format_with_unit(&self.x_name, &self.x_unit)
    }

    pub fn y_header(&self) -> String {
        format_with_unit(&self.y_name, &self.y_unit)
    }

    pub fn result_header(&self) -> String {
        format_with_unit(&self.result_name, &self.result_unit)
    }

    pub fn ensure_grid_shape(&mut self) {
        if self.x_values.is_empty() {
            self.x_values.push("x1".into());
        }
        if self.y_values.is_empty() {
            self.y_values.push("y1".into());
        }
        let rows = self.x_values.len();
        let cols = self.y_values.len();
        self.cells.resize_with(rows, || vec![String::new(); cols]);
        for row in &mut self.cells {
            row.resize(cols, String::new());
        }
    }

    pub fn add_x_row(&mut self, label: Option<String>) {
        let next_idx = self.x_values.len() + 1;
        let lbl = label.unwrap_or_else(|| format!("x{next_idx}"));
        self.x_values.push(lbl);
        self.cells.push(vec![String::new(); self.y_values.len()]);
    }

    pub fn remove_x_row(&mut self, idx: usize) {
        if self.x_values.len() <= 1 || idx >= self.x_values.len() {
            return;
        }
        self.x_values.remove(idx);
        if idx < self.cells.len() {
            self.cells.remove(idx);
        }
    }

    pub fn add_y_col(&mut self, label: Option<String>) {
        let next_idx = self.y_values.len() + 1;
        let lbl = label.unwrap_or_else(|| format!("y{next_idx}"));
        self.y_values.push(lbl);
        self.ensure_grid_shape();
    }

    pub fn remove_y_col(&mut self, idx: usize) {
        if self.y_values.len() <= 1 || idx >= self.y_values.len() {
            return;
        }
        self.y_values.remove(idx);
        for row in &mut self.cells {
            if idx < row.len() {
                row.remove(idx);
            }
        }
    }

    /// Fill empty cells (or all cells if `overwrite`) with `x1y1`, `x1y2`... coordinate labels.
    pub fn fill_coordinate_labels(&mut self, overwrite: bool) {
        self.ensure_grid_shape();
        for r in 0..self.x_values.len() {
            for c in 0..self.y_values.len() {
                if overwrite || self.cells[r][c].trim().is_empty() {
                    self.cells[r][c] = format!("x{}y{}", r + 1, c + 1);
                }
            }
        }
    }

    /// Clear all interior matrix cells (keeping X/Y headers).
    pub fn clear_cells(&mut self) {
        for row in &mut self.cells {
            for cell in row {
                cell.clear();
            }
        }
    }

    /// Import a 2D cross-tab matrix from a selected Excel `Sheet` range:
    /// - Top-left cell `(r0, c0)` is optional corner label (`X \ Y`).
    /// - Top row `(r0, c0+1..=c1)` becomes `y_values`.
    /// - Left column `(r0+1..=r1, c0)` becomes `x_values`.
    /// - Interior cells `(r0+1..=r1, c0+1..=c1)` become `cells`.
    pub fn from_sheet_range(sheet: &Sheet, range: CellRange) -> Result<Self, String> {
        let r = range.normalized();
        if r.row_count() < 2 || r.col_count() < 2 {
            return Err("Çapraz matris okumak için en az 2×2 hücre aralığı seçin (üst satır Y, sol sütun X).".into());
        }
        let corner = sheet.get_display(r.start.row, r.start.col);
        let (x_name, y_name) = if let Some((l, right)) = corner.split_once('\\').or_else(|| corner.split_once('/')) {
            (l.trim().to_string(), right.trim().to_string())
        } else if !corner.trim().is_empty() {
            (corner.trim().to_string(), "Y Değişkeni".into())
        } else {
            ("X Değişkeni".into(), "Y Değişkeni".into())
        };

        let y_values: Vec<String> = ((r.start.col + 1)..=r.end.col)
            .enumerate()
            .map(|(i, c)| {
                let s = sheet.get_display(r.start.row, c);
                if s.trim().is_empty() {
                    format!("y{}", i + 1)
                } else {
                    s
                }
            })
            .collect();

        let mut x_values = Vec::new();
        let mut cells = Vec::new();
        for (i, row) in ((r.start.row + 1)..=r.end.row).enumerate() {
            let xl = sheet.get_display(row, r.start.col);
            x_values.push(if xl.trim().is_empty() {
                format!("x{}", i + 1)
            } else {
                xl
            });
            let mut row_vals = Vec::with_capacity(y_values.len());
            for col in (r.start.col + 1)..=r.end.col {
                row_vals.push(sheet.get_display(row, col));
            }
            cells.push(row_vals);
        }

        Ok(Self {
            title: format!("{} (Matris)", sheet.name),
            x_name,
            x_unit: String::new(),
            y_name,
            y_unit: String::new(),
            result_name: "Sonuç".into(),
            result_unit: String::new(),
            x_values,
            y_values,
            cells,
        })
    }

    /// Flatten / unpivot the 2D matrix into an ordered list ("her X için Y sonuçları" or "her Y için X sonuçları").
    pub fn flatten(&self, order: FlattenOrder, skip_empty: bool) -> Vec<FlattenedEntry> {
        let mut out = Vec::new();
        let mut idx = 1usize;
        match order {
            FlattenOrder::ByXThenY => {
                for (r, xv) in self.x_values.iter().enumerate() {
                    for (c, yv) in self.y_values.iter().enumerate() {
                        let val = self
                            .cells
                            .get(r)
                            .and_then(|row| row.get(c))
                            .cloned()
                            .unwrap_or_default();
                        if skip_empty && val.trim().is_empty() {
                            continue;
                        }
                        out.push(FlattenedEntry {
                            index: idx,
                            row_idx: r,
                            col_idx: c,
                            x_label: xv.clone(),
                            y_label: yv.clone(),
                            coord_tag: format!("x{}y{}", r + 1, c + 1),
                            result: val,
                        });
                        idx += 1;
                    }
                }
            }
            FlattenOrder::ByYThenX => {
                for (c, yv) in self.y_values.iter().enumerate() {
                    for (r, xv) in self.x_values.iter().enumerate() {
                        let val = self
                            .cells
                            .get(r)
                            .and_then(|row| row.get(c))
                            .cloned()
                            .unwrap_or_default();
                        if skip_empty && val.trim().is_empty() {
                            continue;
                        }
                        out.push(FlattenedEntry {
                            index: idx,
                            row_idx: r,
                            col_idx: c,
                            x_label: xv.clone(),
                            y_label: yv.clone(),
                            coord_tag: format!("x{}y{}", r + 1, c + 1),
                            result: val,
                        });
                        idx += 1;
                    }
                }
            }
        }
        out
    }

    /// Export flattened list directly into a live Excel `Sheet` with Datenburg X/Y/Z axis roles and summary formulas.
    pub fn to_list_sheet(
        &self,
        sheet_name: impl Into<String>,
        order: FlattenOrder,
        skip_empty: bool,
        add_summary: bool,
    ) -> Sheet {
        let entries = self.flatten(order, skip_empty);
        let total_rows = (entries.len() + 12).max(40);
        let mut sheet = Sheet::with_size(sheet_name, total_rows, 10);

        let (primary_name, primary_unit, primary_hdr, sec_name, sec_unit, sec_hdr) = match order {
            FlattenOrder::ByXThenY => (
                &self.x_name,
                &self.x_unit,
                self.x_header(),
                &self.y_name,
                &self.y_unit,
                self.y_header(),
            ),
            FlattenOrder::ByYThenX => (
                &self.y_name,
                &self.y_unit,
                self.y_header(),
                &self.x_name,
                &self.x_unit,
                self.x_header(),
            ),
        };

        let headers = [
            ("#", "", 52.0, AxisRole::None),
            (primary_name.as_str(), primary_unit.as_str(), 135.0, AxisRole::X),
            (sec_name.as_str(), sec_unit.as_str(), 135.0, AxisRole::None),
            ("Koordinat", "", 88.0, AxisRole::None),
            (
                self.result_name.as_str(),
                self.result_unit.as_str(),
                145.0,
                AxisRole::Y,
            ),
        ];
        let header_labels = [
            "#".to_string(),
            primary_hdr,
            sec_hdr,
            "Koordinat".to_string(),
            self.result_header(),
        ];

        for (c, (title, unit, w, axis)) in headers.iter().enumerate() {
            sheet.columns[c] = ColumnMeta {
                title: (*title).into(),
                unit: (*unit).into(),
                axis: *axis,
                width: *w,
            };
            sheet.set_styled(0, c, header_labels[c].clone(), header_cell_style());
        }

        for (i, e) in entries.iter().enumerate() {
            let r = i + 1;
            sheet.set_raw(r, 0, e.index.to_string());
            match order {
                FlattenOrder::ByXThenY => {
                    sheet.set_raw(r, 1, e.x_label.clone());
                    sheet.set_raw(r, 2, e.y_label.clone());
                }
                FlattenOrder::ByYThenX => {
                    sheet.set_raw(r, 1, e.y_label.clone());
                    sheet.set_raw(r, 2, e.x_label.clone());
                }
            }
            sheet.set_raw(r, 3, e.coord_tag.clone());
            sheet.set_raw(r, 4, e.result.clone());
        }

        if add_summary && !entries.is_empty() {
            let r1 = 2;
            let r2 = entries.len() + 1;
            let base = entries.len() + 2;
            let label_style = CellStyle {
                bold: true,
                italic: false,
                format: NumberFormat::Auto,
                align: CellAlign::Left,
                bg_rgb: Some([245, 241, 232]),
                fg_rgb: Some([41, 37, 36]),
            };
            for (off, (lbl, func)) in [
                ("TOPLAM", "SUM"),
                ("ORTALAMA", "AVERAGE"),
                ("STD SAPMA", "STDEV"),
                ("MİNİMUM", "MIN"),
                ("MAKSİMUM", "MAX"),
                ("FARK (MAK-MİN)", "DIFF"),
            ]
            .iter()
            .enumerate()
            {
                let rr = base + off;
                sheet.set_styled(rr, 3, *lbl, label_style.clone());
                sheet.set_styled(
                    rr,
                    4,
                    format!("=IFERROR({func}(E{r1}:E{r2}), \"\")"),
                    summary_cell_style(),
                );
            }
        }

        sheet
    }

    /// Export the 2D Cross-Matrix itself into a formatted Excel `Sheet` with live row & column summary formulas.
    /// When `order == ByXThenY`, rows are Y values and columns are X series (ideal for plotting "her X için Y sonuçları"!).
    /// When `order == ByYThenX`, rows are X values and columns are Y series (classic X-rows × Y-columns layout).
    pub fn to_matrix_sheet(&self, sheet_name: impl Into<String>, order: FlattenOrder) -> Sheet {
        match order {
            FlattenOrder::ByYThenX => {
                // Rows = X, Columns = Y
                let rows = self.x_values.len();
                let cols = self.y_values.len();
                let mut sheet = Sheet::with_size(sheet_name, (rows + 10).max(30), (cols + 5).max(10));
                sheet.columns[0] = ColumnMeta {
                    title: self.x_name.clone(),
                    unit: self.x_unit.clone(),
                    axis: AxisRole::X,
                    width: 130.0,
                };
                sheet.set_styled(
                    0,
                    0,
                    format!("{} \\ {}", self.x_header(), self.y_header()),
                    header_cell_style(),
                );
                for (c, yv) in self.y_values.iter().enumerate() {
                    let sc = c + 1;
                    let col_lbl = if self.y_unit.is_empty() {
                        format!("{}={}", self.y_name, yv)
                    } else {
                        format!("{}={} {}", self.y_name, yv, self.y_unit)
                    };
                    sheet.columns[sc] = ColumnMeta {
                        title: col_lbl.clone(),
                        unit: self.result_unit.clone(),
                        axis: AxisRole::Y,
                        width: 120.0,
                    };
                    sheet.set_styled(0, sc, col_lbl, header_cell_style());
                }
                let avg_col = cols + 1;
                let diff_col = cols + 2;
                sheet.set_styled(0, avg_col, "Satır Ort.", header_cell_style());
                sheet.set_styled(0, diff_col, "Satır Fark", header_cell_style());

                let first_c = col_to_letters(1);
                let last_c = col_to_letters(cols);
                for (r, xv) in self.x_values.iter().enumerate() {
                    let sr = r + 1;
                    let row1 = sr + 1;
                    sheet.set_styled(sr, 0, xv.clone(), header_cell_style());
                    for c in 0..cols {
                        let v = self.cells.get(r).and_then(|rw| rw.get(c)).cloned().unwrap_or_default();
                        sheet.set_raw(sr, c + 1, v);
                    }
                    sheet.set_styled(
                        sr,
                        avg_col,
                        format!("=IFERROR(AVERAGE({first_c}{row1}:{last_c}{row1}), \"\")"),
                        summary_cell_style(),
                    );
                    sheet.set_styled(
                        sr,
                        diff_col,
                        format!("=IFERROR(DIFF({first_c}{row1}:{last_c}{row1}), \"\")"),
                        summary_cell_style(),
                    );
                }
                // Column averages at bottom
                let sum_r = rows + 2;
                sheet.set_styled(sum_r, 0, "Sütun Ort.", summary_cell_style());
                for c in 0..cols {
                    let cl = col_to_letters(c + 1);
                    sheet.set_styled(
                        sum_r,
                        c + 1,
                        format!("=IFERROR(AVERAGE({cl}2:{cl}{}), \"\")", rows + 1),
                        summary_cell_style(),
                    );
                }
                sheet
            }
            FlattenOrder::ByXThenY => {
                // Transposed: Column A = Y values, Columns B.. = each X value as its own series!
                // Perfect for "her X değeri için Y sonuçları" side-by-side comparison & charting!
                let n_y = self.y_values.len();
                let n_x = self.x_values.len();
                let mut sheet = Sheet::with_size(sheet_name, (n_y + 10).max(30), (n_x + 5).max(10));
                sheet.columns[0] = ColumnMeta {
                    title: self.y_name.clone(),
                    unit: self.y_unit.clone(),
                    axis: AxisRole::X,
                    width: 130.0,
                };
                sheet.set_styled(0, 0, self.y_header(), header_cell_style());
                for (xi, xv) in self.x_values.iter().enumerate() {
                    let sc = xi + 1;
                    let col_lbl = if self.x_unit.is_empty() {
                        format!("{}={}", self.x_name, xv)
                    } else {
                        format!("{}={} {}", self.x_name, xv, self.x_unit)
                    };
                    sheet.columns[sc] = ColumnMeta {
                        title: col_lbl.clone(),
                        unit: self.result_unit.clone(),
                        axis: AxisRole::Y,
                        width: 125.0,
                    };
                    sheet.set_styled(0, sc, col_lbl, header_cell_style());
                }
                let avg_col = n_x + 1;
                let diff_col = n_x + 2;
                sheet.set_styled(0, avg_col, "Ortalama", header_cell_style());
                sheet.set_styled(0, diff_col, "Fark (Mak-Min)", header_cell_style());

                let first_c = col_to_letters(1);
                let last_c = col_to_letters(n_x);
                for (yi, yv) in self.y_values.iter().enumerate() {
                    let sr = yi + 1;
                    let row1 = sr + 1;
                    sheet.set_raw(sr, 0, yv.clone());
                    for xi in 0..n_x {
                        let v = self.cells.get(xi).and_then(|rw| rw.get(yi)).cloned().unwrap_or_default();
                        sheet.set_raw(sr, xi + 1, v);
                    }
                    sheet.set_styled(
                        sr,
                        avg_col,
                        format!("=IFERROR(AVERAGE({first_c}{row1}:{last_c}{row1}), \"\")"),
                        summary_cell_style(),
                    );
                    sheet.set_styled(
                        sr,
                        diff_col,
                        format!("=IFERROR(DIFF({first_c}{row1}:{last_c}{row1}), \"\")"),
                        summary_cell_style(),
                    );
                }
                let sum_r = n_y + 2;
                sheet.set_styled(sum_r, 0, "Seri Ort.", summary_cell_style());
                for xi in 0..n_x {
                    let cl = col_to_letters(xi + 1);
                    sheet.set_styled(
                        sum_r,
                        xi + 1,
                        format!("=IFERROR(AVERAGE({cl}2:{cl}{}), \"\")", n_y + 1),
                        summary_cell_style(),
                    );
                }
                sheet
            }
        }
    }

    /// Build a live multi-series `ChartSpec` bound to the sheet created by `to_matrix_sheet(sheet_name, order)`.
    pub fn build_chart_for_matrix_sheet(&self, sheet_name: &str, order: FlattenOrder) -> ChartSpec {
        let (n_rows, series_labels, x_lbl) = match order {
            FlattenOrder::ByXThenY => {
                let labels: Vec<String> = self
                    .x_values
                    .iter()
                    .map(|xv| {
                        if self.x_unit.is_empty() {
                            format!("{}={}", self.x_name, xv)
                        } else {
                            format!("{}={} {}", self.x_name, xv, self.x_unit)
                        }
                    })
                    .collect();
                (self.y_values.len(), labels, self.y_header())
            }
            FlattenOrder::ByYThenX => {
                let labels: Vec<String> = self
                    .y_values
                    .iter()
                    .map(|yv| {
                        if self.y_unit.is_empty() {
                            format!("{}={}", self.y_name, yv)
                        } else {
                            format!("{}={} {}", self.y_name, yv, self.y_unit)
                        }
                    })
                    .collect();
                (self.x_values.len(), labels, self.x_header())
            }
        };
        let r2 = (n_rows + 1).max(2);
        let series = series_labels
            .into_iter()
            .enumerate()
            .map(|(i, name)| {
                let col_l = col_to_letters(i + 1);
                ChartSeriesSpec {
                    name,
                    y_range: format!("{col_l}2:{col_l}{r2}"),
                    color: CHART_PALETTE[i % CHART_PALETTE.len()],
                    visible: true,
                }
            })
            .collect();
        ChartSpec {
            title: format!("{} — {}", self.title, order.label_tr()),
            sheet_name: sheet_name.to_string(),
            kind: ChartKind::Line,
            x_range: format!("A2:A{r2}"),
            series,
            x_label: x_lbl,
            y_label: self.result_header(),
            show_grid: true,
            show_legend: true,
            show_markers: true,
            log_x: false,
            log_y: false,
            trendline: crate::chart::TrendlineKind::None,
            histogram_bins: 10,
        }
    }

    pub fn flattened_to_tsv(&self, order: FlattenOrder, skip_empty: bool) -> String {
        let entries = self.flatten(order, skip_empty);
        let mut lines = Vec::with_capacity(entries.len() + 1);
        match order {
            FlattenOrder::ByXThenY => {
                lines.push(format!(
                    "#\t{}\t{}\tKoordinat\t{}",
                    self.x_header(),
                    self.y_header(),
                    self.result_header()
                ));
                for e in entries {
                    lines.push(format!(
                        "{}\t{}\t{}\t{}\t{}",
                        e.index, e.x_label, e.y_label, e.coord_tag, e.result
                    ));
                }
            }
            FlattenOrder::ByYThenX => {
                lines.push(format!(
                    "#\t{}\t{}\tKoordinat\t{}",
                    self.y_header(),
                    self.x_header(),
                    self.result_header()
                ));
                for e in entries {
                    lines.push(format!(
                        "{}\t{}\t{}\t{}\t{}",
                        e.index, e.y_label, e.x_label, e.coord_tag, e.result
                    ));
                }
            }
        }
        lines.join("\n")
    }
}

fn format_with_unit(name: &str, unit: &str) -> String {
    if unit.trim().is_empty() {
        name.trim().to_string()
    } else {
        format!("{} [{}]", name.trim(), unit.trim())
    }
}
