use std::collections::{BTreeMap, HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::cell::{
    adjust_formula_for_structure, col_to_letters, parse_literal_value, shift_formula_references,
    Cell, CellAlign, CellCoord, CellError, CellRange, CellStyle, CellValue, NumberFormat,
};
use crate::chart::ChartSpec;
use crate::formula::{collect_dependencies, eval_formula, parse_formula, FormulaExpr, ValueProvider};

pub const DEFAULT_ROWS: usize = 120;
pub const DEFAULT_COLS: usize = 26;
pub const DEFAULT_COL_WIDTH: f32 = 108.0;
pub const DEFAULT_ROW_HEIGHT: f32 = 24.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum AxisRole {
    #[default]
    None,
    X,
    Y,
    Z,
}

impl AxisRole {
    pub fn label(self) -> &'static str {
        match self {
            AxisRole::None => "",
            AxisRole::X => "X",
            AxisRole::Y => "Y",
            AxisRole::Z => "Z",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ColumnMeta {
    pub title: String,
    #[serde(default)]
    pub unit: String,
    #[serde(default)]
    pub axis: AxisRole,
    #[serde(default = "default_col_width")]
    pub width: f32,
}

fn default_col_width() -> f32 {
    DEFAULT_COL_WIDTH
}

impl ColumnMeta {
    pub fn default_for(col: usize) -> Self {
        Self {
            title: col_to_letters(col),
            unit: String::new(),
            axis: AxisRole::None,
            width: DEFAULT_COL_WIDTH,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sheet {
    pub name: String,
    pub rows: usize,
    pub cols: usize,
    /// Sparse cell storage keyed by `(row, col)`.
    #[serde(
        serialize_with = "serialize_cells",
        deserialize_with = "deserialize_cells"
    )]
    pub cells: BTreeMap<(usize, usize), Cell>,
    #[serde(default)]
    pub columns: Vec<ColumnMeta>,
    #[serde(default = "default_row_height")]
    pub row_height: f32,
    /// Freeze first row as table header visually.
    #[serde(default = "default_true")]
    pub freeze_header_row: bool,
}

fn default_row_height() -> f32 {
    DEFAULT_ROW_HEIGHT
}

fn default_true() -> bool {
    true
}

fn serialize_cells<S>(
    cells: &BTreeMap<(usize, usize), Cell>,
    serializer: S,
) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    let list: Vec<(usize, usize, &Cell)> = cells
        .iter()
        .map(|(&(r, c), cell)| (r, c, cell))
        .collect();
    list.serialize(serializer)
}

fn deserialize_cells<'de, D>(deserializer: D) -> Result<BTreeMap<(usize, usize), Cell>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let list: Vec<(usize, usize, Cell)> = Vec::deserialize(deserializer)?;
    Ok(list.into_iter().map(|(r, c, cell)| ((r, c), cell)).collect())
}

impl Sheet {
    pub fn new(name: impl Into<String>) -> Self {
        Self::with_size(name, DEFAULT_ROWS, DEFAULT_COLS)
    }

    pub fn with_size(name: impl Into<String>, rows: usize, cols: usize) -> Self {
        let columns = (0..cols).map(ColumnMeta::default_for).collect();
        Self {
            name: name.into(),
            rows: rows.max(1),
            cols: cols.max(1),
            cells: BTreeMap::new(),
            columns,
            row_height: DEFAULT_ROW_HEIGHT,
            freeze_header_row: true,
        }
    }

    pub fn ensure_size(&mut self, rows: usize, cols: usize) {
        if rows > self.rows {
            self.rows = rows;
        }
        if cols > self.cols {
            let old = self.cols;
            self.cols = cols;
            for c in old..cols {
                self.columns.push(ColumnMeta::default_for(c));
            }
        }
        while self.columns.len() < self.cols {
            let idx = self.columns.len();
            self.columns.push(ColumnMeta::default_for(idx));
        }
    }

    pub fn col_meta(&self, col: usize) -> ColumnMeta {
        self.columns
            .get(col)
            .cloned()
            .unwrap_or_else(|| ColumnMeta::default_for(col))
    }

    pub fn col_width(&self, col: usize) -> f32 {
        self.columns
            .get(col)
            .map(|c| c.width)
            .unwrap_or(DEFAULT_COL_WIDTH)
    }

    pub fn set_col_width(&mut self, col: usize, width: f32) {
        self.ensure_size(self.rows, col + 1);
        self.columns[col].width = width.clamp(44.0, 480.0);
    }

    pub fn get(&self, row: usize, col: usize) -> Option<&Cell> {
        self.cells.get(&(row, col))
    }

    pub fn get_value(&self, row: usize, col: usize) -> CellValue {
        self.cells
            .get(&(row, col))
            .map(|c| c.value.clone())
            .unwrap_or(CellValue::Empty)
    }

    pub fn get_raw(&self, row: usize, col: usize) -> &str {
        self.cells
            .get(&(row, col))
            .map(|c| c.raw.as_str())
            .unwrap_or("")
    }

    pub fn get_display(&self, row: usize, col: usize) -> String {
        self.cells
            .get(&(row, col))
            .map(Cell::display_text)
            .unwrap_or_default()
    }

    pub fn set_raw(&mut self, row: usize, col: usize, raw: impl Into<String>) {
        self.ensure_size(row + 1, col + 1);
        let raw = raw.into();
        if raw.is_empty() {
            if let Some(cell) = self.cells.get_mut(&(row, col)) {
                cell.raw.clear();
                cell.value = CellValue::Empty;
                if cell.style == CellStyle::default() {
                    self.cells.remove(&(row, col));
                }
            }
            return;
        }
        let style = self
            .cells
            .get(&(row, col))
            .map(|c| c.style.clone())
            .unwrap_or_default();
        let mut cell = Cell::from_raw(raw);
        cell.style = style;
        self.cells.insert((row, col), cell);
    }

    pub fn set_styled(
        &mut self,
        row: usize,
        col: usize,
        raw: impl Into<String>,
        style: CellStyle,
    ) {
        self.ensure_size(row + 1, col + 1);
        let mut cell = Cell::from_raw(raw);
        cell.style = style;
        self.cells.insert((row, col), cell);
    }

    pub fn set_style(&mut self, row: usize, col: usize, style: CellStyle) {
        self.ensure_size(row + 1, col + 1);
        let entry = self.cells.entry((row, col)).or_default();
        entry.style = style;
    }

    /// Bounding `(used_rows, used_cols)` of non-empty cells.
    pub fn used_extent(&self) -> (usize, usize) {
        let mut max_r = 0;
        let mut max_c = 0;
        let mut any = false;
        for (&(r, c), cell) in &self.cells {
            if !cell.raw.is_empty() {
                max_r = max_r.max(r);
                max_c = max_c.max(c);
                any = true;
            }
        }
        if any {
            (max_r + 1, max_c + 1)
        } else {
            (0, 0)
        }
    }

    /// Column header display label (uses row 0 text if non-empty, else column letter).
    pub fn column_header_label(&self, col: usize) -> String {
        if let Some(cell) = self.get(0, col) {
            let txt = cell.display_text();
            if !txt.trim().is_empty() && matches!(cell.value, CellValue::Text(_)) {
                return txt;
            }
        }
        if let Some(meta) = self.columns.get(col) {
            if !meta.title.is_empty() {
                return if meta.unit.is_empty() {
                    meta.title.clone()
                } else {
                    format!("{} [{}]", meta.title, meta.unit)
                };
            }
        }
        col_to_letters(col)
    }

    /// Compute Excel-style selection status bar statistics.
    pub fn selection_stats(&self, range: CellRange) -> SelectionStats {
        let mut stats = SelectionStats::default();
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for coord in range.iter() {
            if let Some(cell) = self.get(coord.row, coord.col) {
                if !cell.value.is_empty() {
                    stats.non_empty_count += 1;
                }
                if let CellValue::Number(n) = cell.value {
                    if n.is_finite() {
                        stats.numeric_count += 1;
                        stats.sum += n;
                        min = min.min(n);
                        max = max.max(n);
                    }
                }
            }
        }
        if stats.numeric_count > 0 {
            stats.average = Some(stats.sum / stats.numeric_count as f64);
            stats.min = Some(min);
            stats.max = Some(max);
            stats.diff = Some(max - min);
        }
        stats
    }

    /// Copy range as Excel-compatible TSV string (evaluated values, or formulas if `include_formulas`).
    pub fn range_to_tsv(&self, range: CellRange, include_formulas: bool) -> String {
        let r = range.normalized();
        let mut lines = Vec::with_capacity(r.row_count());
        for row in r.start.row..=r.end.row {
            let mut cols = Vec::with_capacity(r.col_count());
            for col in r.start.col..=r.end.col {
                let s = if include_formulas {
                    self.get_raw(row, col).to_string()
                } else {
                    self.get_display(row, col)
                };
                cols.push(s);
            }
            lines.push(cols.join("\t"));
        }
        lines.join("\n")
    }

    /// Export used sheet area to RFC-4180 CSV.
    pub fn to_csv(&self) -> String {
        let (rows, cols) = self.used_extent();
        if rows == 0 || cols == 0 {
            return String::new();
        }
        let mut out = String::new();
        for r in 0..rows {
            for c in 0..cols {
                if c > 0 {
                    out.push(',');
                }
                let val = self.get_display(r, c);
                if val.contains(',') || val.contains('"') || val.contains('\n') || val.contains('\r')
                {
                    out.push('"');
                    out.push_str(&val.replace('"', "\"\""));
                    out.push('"');
                } else {
                    out.push_str(&val);
                }
            }
            out.push('\n');
        }
        out
    }

    /// Import CSV or TSV text into a new Sheet.
    pub fn from_delimited(name: impl Into<String>, text: &str, delimiter: char) -> Self {
        let parsed = parse_delimited_rows(text, delimiter);
        let row_count = parsed.len().max(DEFAULT_ROWS);
        let col_count = parsed
            .iter()
            .map(|r| r.len())
            .max()
            .unwrap_or(0)
            .max(DEFAULT_COLS);
        let mut sheet = Sheet::with_size(name, row_count, col_count);
        for (r, row) in parsed.iter().enumerate() {
            for (c, val) in row.iter().enumerate() {
                if !val.is_empty() {
                    if r == 0 {
                        let style = header_cell_style();
                        sheet.set_styled(r, c, val.clone(), style);
                        // Auto-extract unit in brackets e.g. "Force [N]"
                        if let Some((title, unit)) = split_title_unit(val) {
                            sheet.columns[c].title = title;
                            sheet.columns[c].unit = unit;
                        }
                    } else {
                        sheet.set_raw(r, c, val.clone());
                    }
                }
            }
        }
        // Mark first 2-3 numeric columns as X, Y, Z automatically (Datenburg convention)
        let mut assigned = 0;
        for c in 0..sheet.cols.min(20) {
            if matches!(sheet.get_value(1, c), CellValue::Number(_)) {
                sheet.columns[c].axis = match assigned {
                    0 => AxisRole::X,
                    1 => AxisRole::Y,
                    2 => AxisRole::Z,
                    _ => AxisRole::None,
                };
                assigned += 1;
                if assigned >= 3 {
                    break;
                }
            }
        }
        sheet
    }

    /// Insert a blank row at `at` and shift cells & formula references down.
    pub fn insert_row(&mut self, at: usize) {
        self.rows += 1;
        let old = std::mem::take(&mut self.cells);
        for ((r, c), mut cell) in old {
            if cell.is_formula() {
                cell.raw = adjust_formula_for_structure(&cell.raw, true, at, 1);
            }
            let nr = if r >= at { r + 1 } else { r };
            self.cells.insert((nr, c), cell);
        }
    }

    /// Delete row `at` and shift cells & formula references up.
    pub fn delete_row(&mut self, at: usize) {
        if self.rows <= 1 {
            return;
        }
        self.rows -= 1;
        let old = std::mem::take(&mut self.cells);
        for ((r, c), mut cell) in old {
            if r == at {
                continue;
            }
            if cell.is_formula() {
                cell.raw = adjust_formula_for_structure(&cell.raw, true, at, -1);
            }
            let nr = if r > at { r - 1 } else { r };
            self.cells.insert((nr, c), cell);
        }
    }

    /// Insert a blank column at `at` and shift cells & formula references right.
    pub fn insert_col(&mut self, at: usize) {
        self.cols += 1;
        let idx = at.min(self.columns.len());
        self.columns.insert(idx, ColumnMeta::default_for(idx));
        let old = std::mem::take(&mut self.cells);
        for ((r, c), mut cell) in old {
            if cell.is_formula() {
                cell.raw = adjust_formula_for_structure(&cell.raw, false, at, 1);
            }
            let nc = if c >= at { c + 1 } else { c };
            self.cells.insert((r, nc), cell);
        }
    }

    /// Delete column `at` and shift cells & formula references left.
    pub fn delete_col(&mut self, at: usize) {
        if self.cols <= 1 {
            return;
        }
        self.cols -= 1;
        if at < self.columns.len() {
            self.columns.remove(at);
        }
        let old = std::mem::take(&mut self.cells);
        for ((r, c), mut cell) in old {
            if c == at {
                continue;
            }
            if cell.is_formula() {
                cell.raw = adjust_formula_for_structure(&cell.raw, false, at, -1);
            }
            let nc = if c > at { c - 1 } else { c };
            self.cells.insert((r, nc), cell);
        }
    }

    /// Sort data rows by `sort_col`. Automatically keeps row 0 fixed if it is a text header.
    pub fn sort_by_column(&mut self, sort_col: usize, ascending: bool) {
        let (used_rows, used_cols) = self.used_extent();
        if used_rows <= 1 {
            return;
        }
        let start_row = if matches!(self.get_value(0, sort_col), CellValue::Text(_)) {
            1
        } else {
            0
        };
        if used_rows <= start_row + 1 {
            return;
        }
        let mut row_indices: Vec<usize> = (start_row..used_rows).collect();
        row_indices.sort_by(|&ra, &rb| {
            let va = self.get_value(ra, sort_col);
            let vb = self.get_value(rb, sort_col);
            let ord = match (&va, &vb) {
                (CellValue::Empty, CellValue::Empty) => std::cmp::Ordering::Equal,
                (CellValue::Empty, _) => std::cmp::Ordering::Greater,
                (_, CellValue::Empty) => std::cmp::Ordering::Less,
                (CellValue::Number(a), CellValue::Number(b)) => {
                    a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal)
                }
                _ => va
                    .format_display(NumberFormat::Auto)
                    .to_lowercase()
                    .cmp(&vb.format_display(NumberFormat::Auto).to_lowercase()),
            };
            if ascending {
                ord
            } else {
                ord.reverse()
            }
        });

        let mut new_rows: Vec<Vec<Option<Cell>>> = Vec::with_capacity(row_indices.len());
        for &old_r in &row_indices {
            let mut row_cells = Vec::with_capacity(used_cols);
            for c in 0..used_cols {
                row_cells.push(self.cells.remove(&(old_r, c)));
            }
            new_rows.push(row_cells);
        }
        for (offset, row_cells) in new_rows.into_iter().enumerate() {
            let target_r = start_row + offset;
            for (c, maybe_cell) in row_cells.into_iter().enumerate() {
                if let Some(cell) = maybe_cell {
                    self.cells.insert((target_r, c), cell);
                }
            }
        }
    }
}

pub fn header_cell_style() -> CellStyle {
    CellStyle {
        bold: true,
        italic: false,
        format: NumberFormat::Auto,
        align: CellAlign::Center,
        bg_rgb: Some([237, 232, 220]),
        fg_rgb: Some([41, 37, 36]),
    }
}

pub fn summary_cell_style() -> CellStyle {
    CellStyle {
        bold: true,
        italic: false,
        format: NumberFormat::Fixed(4),
        align: CellAlign::Right,
        bg_rgb: Some([232, 244, 236]),
        fg_rgb: Some([20, 83, 45]),
    }
}

#[derive(Debug, Clone, Default)]
pub struct SelectionStats {
    pub non_empty_count: usize,
    pub numeric_count: usize,
    pub sum: f64,
    pub average: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub diff: Option<f64>,
}

/// Datenburg-friendly structured table transfer format (columns with units & axis roles + values).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DatenburgColumnPayload {
    pub title: String,
    pub unit: String,
    pub axis: String,
    pub values: Vec<serde_json::Value>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DatenburgTablePayload {
    pub name: String,
    pub rows: usize,
    pub columns: Vec<DatenburgColumnPayload>,
}

/// Complete multi-sheet workbook with charts, formula dependency recalculation, and undo/redo.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Workbook {
    pub version: u32,
    pub title: String,
    pub sheets: Vec<Sheet>,
    pub active_sheet: usize,
    #[serde(default)]
    pub charts: Vec<ChartSpec>,
    #[serde(skip)]
    undo_stack: Vec<WorkbookSnapshot>,
    #[serde(skip)]
    redo_stack: Vec<WorkbookSnapshot>,
}

#[derive(Debug, Clone)]
struct WorkbookSnapshot {
    sheets: Vec<Sheet>,
    active_sheet: usize,
    charts: Vec<ChartSpec>,
}

impl Default for Workbook {
    fn default() -> Self {
        Self::new("Datenburg Çalışma Kitabı")
    }
}

impl Workbook {
    pub fn new(title: impl Into<String>) -> Self {
        Self {
            version: 1,
            title: title.into(),
            sheets: vec![Sheet::new("Sayfa 1")],
            active_sheet: 0,
            charts: Vec::new(),
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
        }
    }

    pub fn active(&self) -> &Sheet {
        &self.sheets[self.active_sheet.min(self.sheets.len() - 1)]
    }

    pub fn active_mut(&mut self) -> &mut Sheet {
        let idx = self.active_sheet.min(self.sheets.len() - 1);
        &mut self.sheets[idx]
    }

    pub fn sheet_by_name(&self, name: &str) -> Option<&Sheet> {
        self.sheets
            .iter()
            .find(|s| s.name.eq_ignore_ascii_case(name))
    }

    pub fn push_undo(&mut self) {
        const MAX_UNDO: usize = 60;
        let snap = WorkbookSnapshot {
            sheets: self.sheets.clone(),
            active_sheet: self.active_sheet,
            charts: self.charts.clone(),
        };
        self.undo_stack.push(snap);
        if self.undo_stack.len() > MAX_UNDO {
            self.undo_stack.remove(0);
        }
        self.redo_stack.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.undo_stack.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo_stack.is_empty()
    }

    pub fn undo(&mut self) -> bool {
        let Some(prev) = self.undo_stack.pop() else {
            return false;
        };
        let curr = WorkbookSnapshot {
            sheets: std::mem::replace(&mut self.sheets, prev.sheets),
            active_sheet: std::mem::replace(&mut self.active_sheet, prev.active_sheet),
            charts: std::mem::replace(&mut self.charts, prev.charts),
        };
        self.redo_stack.push(curr);
        self.recalculate();
        true
    }

    pub fn redo(&mut self) -> bool {
        let Some(next) = self.redo_stack.pop() else {
            return false;
        };
        let curr = WorkbookSnapshot {
            sheets: std::mem::replace(&mut self.sheets, next.sheets),
            active_sheet: std::mem::replace(&mut self.active_sheet, next.active_sheet),
            charts: std::mem::replace(&mut self.charts, next.charts),
        };
        self.undo_stack.push(curr);
        self.recalculate();
        true
    }

    pub fn add_sheet(&mut self, name: impl Into<String>) -> usize {
        self.push_undo();
        let unique = self.unique_sheet_name(&name.into());
        self.sheets.push(Sheet::new(unique));
        self.active_sheet = self.sheets.len() - 1;
        self.active_sheet
    }

    pub fn add_existing_sheet(&mut self, mut sheet: Sheet) -> usize {
        self.push_undo();
        sheet.name = self.unique_sheet_name(&sheet.name);
        self.sheets.push(sheet);
        self.active_sheet = self.sheets.len() - 1;
        self.recalculate();
        self.active_sheet
    }

    pub fn remove_sheet(&mut self, idx: usize) -> bool {
        if self.sheets.len() <= 1 || idx >= self.sheets.len() {
            return false;
        }
        self.push_undo();
        self.sheets.remove(idx);
        if self.active_sheet >= self.sheets.len() {
            self.active_sheet = self.sheets.len() - 1;
        }
        self.recalculate();
        true
    }

    pub fn rename_sheet(&mut self, idx: usize, new_name: &str) {
        let trimmed = new_name.trim();
        if trimmed.is_empty() || idx >= self.sheets.len() {
            return;
        }
        self.push_undo();
        let old_name = self.sheets[idx].name.clone();
        self.sheets[idx].name = trimmed.to_string();
        for chart in &mut self.charts {
            if chart.sheet_name == old_name {
                chart.sheet_name = trimmed.to_string();
            }
        }
    }

    pub fn unique_sheet_name(&self, base: &str) -> String {
        let base = if base.trim().is_empty() {
            "Sayfa"
        } else {
            base.trim()
        };
        if !self.sheets.iter().any(|s| s.name.eq_ignore_ascii_case(base)) {
            return base.to_string();
        }
        let mut n = 2usize;
        loop {
            let candidate = format!("{base} ({n})");
            if !self
                .sheets
                .iter()
                .any(|s| s.name.eq_ignore_ascii_case(&candidate))
            {
                return candidate;
            }
            n += 1;
        }
    }

    /// Set a single cell on the active sheet with undo support and live recalculation.
    pub fn set_cell(&mut self, row: usize, col: usize, raw: impl Into<String>) {
        self.push_undo();
        self.active_mut().set_raw(row, col, raw);
        self.recalculate();
    }

    /// Clear a range of cells on the active sheet.
    pub fn clear_range(&mut self, range: CellRange) {
        self.push_undo();
        let sheet = self.active_mut();
        for coord in range.iter() {
            sheet.set_raw(coord.row, coord.col, "");
        }
        self.recalculate();
    }

    /// Fill down from the top row of `range` to every row below it, shifting relative formula refs.
    pub fn fill_down(&mut self, range: CellRange) {
        let r = range.normalized();
        if r.row_count() < 2 {
            return;
        }
        self.push_undo();
        let sheet = self.active_mut();
        for col in r.start.col..=r.end.col {
            let src_raw = sheet.get_raw(r.start.row, col).to_string();
            let src_style = sheet
                .get(r.start.row, col)
                .map(|c| c.style.clone())
                .unwrap_or_default();
            // Detect arithmetic progression if 2+ top rows are numeric and not formulas
            let num0 = sheet.get_value(r.start.row, col).as_number();
            let num1 = if r.row_count() >= 3 && !src_raw.starts_with('=') {
                sheet.get_value(r.start.row + 1, col).as_number()
            } else {
                None
            };
            let is_formula = src_raw.trim_start().starts_with('=');
            for row in (r.start.row + 1)..=r.end.row {
                let d_row = (row - r.start.row) as isize;
                let next_raw = if is_formula {
                    shift_formula_references(&src_raw, d_row, 0)
                } else if let (Some(a), Some(b)) = (num0, num1) {
                    if row == r.start.row + 1 {
                        continue;
                    }
                    let val = a + (b - a) * (d_row as f64);
                    crate::cell::format_number(val, NumberFormat::Auto)
                } else {
                    src_raw.clone()
                };
                sheet.set_styled(row, col, next_raw, src_style.clone());
            }
        }
        self.recalculate();
    }

    /// Fill right from the leftmost column of `range`, shifting relative formula refs.
    pub fn fill_right(&mut self, range: CellRange) {
        let r = range.normalized();
        if r.col_count() < 2 {
            return;
        }
        self.push_undo();
        let sheet = self.active_mut();
        for row in r.start.row..=r.end.row {
            let src_raw = sheet.get_raw(row, r.start.col).to_string();
            let src_style = sheet
                .get(row, r.start.col)
                .map(|c| c.style.clone())
                .unwrap_or_default();
            let is_formula = src_raw.trim_start().starts_with('=');
            for col in (r.start.col + 1)..=r.end.col {
                let d_col = (col - r.start.col) as isize;
                let next_raw = if is_formula {
                    shift_formula_references(&src_raw, 0, d_col)
                } else {
                    src_raw.clone()
                };
                sheet.set_styled(row, col, next_raw, src_style.clone());
            }
        }
        self.recalculate();
    }

    /// Paste TSV/CSV clipboard text starting at `anchor`.
    pub fn paste_tsv(&mut self, anchor: CellCoord, text: &str) -> CellRange {
        self.push_undo();
        let delimiter = if text.contains('\t') { '\t' } else { ',' };
        let rows = parse_delimited_rows(text, delimiter);
        let sheet = self.active_mut();
        let mut max_r = anchor.row;
        let mut max_c = anchor.col;
        for (dr, row_vals) in rows.iter().enumerate() {
            for (dc, val) in row_vals.iter().enumerate() {
                let r = anchor.row + dr;
                let c = anchor.col + dc;
                sheet.set_raw(r, c, val.clone());
                max_r = max_r.max(r);
                max_c = max_c.max(c);
            }
        }
        self.recalculate();
        CellRange::new(anchor, CellCoord::new(max_r, max_c))
    }

    /// Recalculate all formulas across all sheets using DFS with cycle detection.
    pub fn recalculate(&mut self) {
        // 1. Parse all non-formula literals immediately and parse formulas into ASTs
        let mut parsed_formulas: HashMap<(usize, CellCoord), Result<FormulaExpr, CellError>> =
            HashMap::new();
        let mut sheet_name_to_idx: HashMap<String, usize> = HashMap::new();

        for (si, sheet) in self.sheets.iter_mut().enumerate() {
            sheet_name_to_idx.insert(sheet.name.to_lowercase(), si);
            for (&(r, c), cell) in sheet.cells.iter_mut() {
                if cell.is_formula() {
                    parsed_formulas.insert((si, CellCoord::new(r, c)), parse_formula(&cell.raw));
                } else {
                    cell.value = parse_literal_value(&cell.raw);
                }
            }
        }

        // 2. Memoized DFS evaluation with visiting stack for cycle detection
        let mut evaluated: HashMap<(usize, CellCoord), CellValue> = HashMap::new();
        let mut visiting: HashSet<(usize, CellCoord)> = HashSet::new();
        let keys: Vec<(usize, CellCoord)> = parsed_formulas.keys().copied().collect();

        for key in keys {
            eval_node(
                key,
                &self.sheets,
                &sheet_name_to_idx,
                &parsed_formulas,
                &mut evaluated,
                &mut visiting,
            );
        }

        // 3. Write evaluated values back into sheets
        for ((si, coord), val) in evaluated {
            if let Some(cell) = self.sheets[si].cells.get_mut(&(coord.row, coord.col)) {
                cell.value = val;
            }
        }
    }

    /// Build a Datenburg-compatible structured JSON payload for the active sheet.
    pub fn active_to_datenburg_payload(&self) -> DatenburgTablePayload {
        let sheet = self.active();
        let (used_rows, used_cols) = sheet.used_extent();
        let has_header = used_rows > 0
            && (0..used_cols).any(|c| matches!(sheet.get_value(0, c), CellValue::Text(_)));
        let data_start = if has_header { 1 } else { 0 };
        let data_rows = used_rows.saturating_sub(data_start);

        let mut columns = Vec::with_capacity(used_cols);
        for c in 0..used_cols {
            let meta = sheet.col_meta(c);
            let raw_title = if has_header {
                let h = sheet.get_display(0, c);
                if h.trim().is_empty() {
                    meta.title.clone()
                } else {
                    h
                }
            } else {
                meta.title.clone()
            };
            let (title, unit) = if meta.unit.is_empty() {
                split_title_unit(&raw_title).unwrap_or((raw_title, String::new()))
            } else {
                (raw_title, meta.unit.clone())
            };
            let mut values = Vec::with_capacity(data_rows);
            for r in data_start..used_rows {
                let jv = match sheet.get_value(r, c) {
                    CellValue::Empty => serde_json::Value::Null,
                    CellValue::Number(n) => serde_json::Number::from_f64(n)
                        .map(serde_json::Value::Number)
                        .unwrap_or(serde_json::Value::Null),
                    CellValue::Bool(b) => serde_json::Value::Bool(b),
                    CellValue::Text(s) => serde_json::Value::String(s),
                    CellValue::Error(e) => serde_json::Value::String(e.to_string()),
                };
                values.push(jv);
            }
            columns.push(DatenburgColumnPayload {
                title,
                unit,
                axis: meta.axis.label().to_string(),
                values,
            });
        }
        DatenburgTablePayload {
            name: sheet.name.clone(),
            rows: data_rows,
            columns,
        }
    }

    /// Import a Datenburg JSON table payload as a new sheet.
    pub fn import_datenburg_payload(&mut self, payload: DatenburgTablePayload) -> usize {
        let rows = (payload.rows + 1).max(DEFAULT_ROWS);
        let cols = payload.columns.len().max(DEFAULT_COLS);
        let mut sheet = Sheet::with_size(payload.name, rows, cols);
        for (c, col) in payload.columns.iter().enumerate() {
            let header = if col.unit.is_empty() {
                col.title.clone()
            } else {
                format!("{} [{}]", col.title, col.unit)
            };
            sheet.columns[c].title = col.title.clone();
            sheet.columns[c].unit = col.unit.clone();
            sheet.columns[c].axis = match col.axis.to_uppercase().as_str() {
                "X" => AxisRole::X,
                "Y" => AxisRole::Y,
                "Z" => AxisRole::Z,
                _ => AxisRole::None,
            };
            sheet.set_styled(0, c, header, header_cell_style());
            for (r, v) in col.values.iter().enumerate() {
                let raw = match v {
                    serde_json::Value::Null => String::new(),
                    serde_json::Value::Bool(b) => if *b { "TRUE".into() } else { "FALSE".into() },
                    serde_json::Value::Number(n) => n.to_string(),
                    serde_json::Value::String(s) => s.clone(),
                    other => other.to_string(),
                };
                if !raw.is_empty() {
                    sheet.set_raw(r + 1, c, raw);
                }
            }
        }
        self.add_existing_sheet(sheet)
    }

    pub fn to_json_pretty(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn from_json(json: &str) -> Result<Self, serde_json::Error> {
        let mut wb: Workbook = serde_json::from_str(json)?;
        if wb.sheets.is_empty() {
            wb.sheets.push(Sheet::new("Sayfa 1"));
        }
        wb.recalculate();
        Ok(wb)
    }

    /// Rich engineering demo workbook showcasing live formulas, sum/diff, regression, integral & charts.
    pub fn engineering_demo() -> Self {
        let mut wb = Workbook::new("Datenburg — RustSheet");
        wb.sheets.clear();

        // Sheet 1: Mechanical Compression / Stress-Strain Experiment with live formulas
        let mut s1 = Sheet::with_size("Basma Deneyi", 80, 14);
        let headers = [
            ("Gerinim", "%", AxisRole::X, 105.0),
            ("Kuvvet", "N", AxisRole::None, 105.0),
            ("Gerilme", "MPa", AxisRole::Y, 115.0),
            ("Teorik Model", "MPa", AxisRole::Y, 120.0),
            ("Fark (Δ)", "MPa", AxisRole::None, 105.0),
            ("Sapma (%)", "%", AxisRole::None, 100.0),
            ("Durum", "", AxisRole::None, 95.0),
        ];
        for (c, (title, unit, axis, w)) in headers.iter().enumerate() {
            s1.columns[c] = ColumnMeta {
                title: (*title).into(),
                unit: (*unit).into(),
                axis: *axis,
                width: *w,
            };
            let label = if unit.is_empty() {
                (*title).to_string()
            } else {
                format!("{title} [{unit}]")
            };
            s1.set_styled(0, c, label, header_cell_style());
        }

        // Specimen cross-section parameter cell in I2 (Area = 100 mm^2)
        s1.set_styled(0, 8, "Numune Parametreleri", header_cell_style());
        s1.set_styled(0, 9, "Değer", header_cell_style());
        s1.columns[8].width = 165.0;
        s1.columns[9].width = 115.0;
        s1.set_raw(1, 8, "Kesit Alanı (mm²)");
        s1.set_raw(1, 9, "100");
        s1.set_raw(2, 8, "Elastik Modül (Eğim)");
        s1.set_styled(2, 9, "=SLOPE(C2:C8, A2:A8)*100", summary_cell_style());
        s1.set_raw(3, 8, "Belirlilik (R²)");
        s1.set_styled(3, 9, "=R2(C2:C8, A2:A8)", summary_cell_style());
        s1.set_raw(4, 8, "Enerji (TRAPZ)");
        s1.set_styled(4, 9, "=TRAPZ(A2:A13, C2:C13)", summary_cell_style());
        s1.set_raw(5, 8, "Maks. Gerilme");
        s1.set_styled(5, 9, "=MAX(C2:C13)", summary_cell_style());
        s1.set_raw(6, 8, "Gerilme Farkı (Mak-Min)");
        s1.set_styled(6, 9, "=FARK(C2:C13)", summary_cell_style());
        s1.set_raw(7, 8, "Toplam Kuvvet");
        s1.set_styled(7, 9, "=TOPLA(B2:B13)", summary_cell_style());
        s1.set_raw(8, 8, "Ortalama Sapma");
        s1.set_styled(8, 9, "=ORTALAMA(E2:E13)", summary_cell_style());

        let samples: &[(f64, f64)] = &[
            (0.0, 0.0),
            (0.5, 420.0),
            (1.0, 855.0),
            (1.5, 1270.0),
            (2.0, 1690.0),
            (2.5, 2080.0),
            (3.0, 2410.0),
            (3.5, 2630.0),
            (4.0, 2750.0),
            (5.0, 2820.0),
            (6.0, 2790.0),
            (7.5, 2650.0),
        ];

        for (i, &(strain, force)) in samples.iter().enumerate() {
            let r = i + 1;
            let row1 = r + 1;
            s1.set_raw(r, 0, format!("{strain}"));
            s1.set_raw(r, 1, format!("{force}"));
            s1.set_raw(r, 2, format!("=B{row1}/$J$2"));
            // Linear-hardening theoretical model
            s1.set_raw(r, 3, format!("=MIN(28, 8.4*A{row1})"));
            s1.set_raw(r, 4, format!("=FARK(C{row1}, D{row1})"));
            s1.set_raw(r, 5, format!("=EĞERHATA(ABS(E{row1})/D{row1}*100, 0)"));
            s1.set_raw(r, 6, format!("=EĞER(C{row1}>24, \"Akma\", \"Elastik\")"));
        }

        // Bottom summary row
        let sum_r = samples.len() + 2;
        s1.set_styled(sum_r, 0, "TOPLAM / ÖZET", summary_cell_style());
        s1.set_styled(sum_r, 1, "=TOPLA(B2:B13)", summary_cell_style());
        s1.set_styled(sum_r, 2, "=ORTALAMA(C2:C13)", summary_cell_style());
        s1.set_styled(sum_r, 3, "=ORTALAMA(D2:D13)", summary_cell_style());
        s1.set_styled(sum_r, 4, "=TOPLA(E2:E13)", summary_cell_style());
        s1.set_styled(sum_r, 5, "=MAX(F2:F13)", summary_cell_style());

        wb.sheets.push(s1);

        // Sheet 2: Quick Calculator Sheet
        let mut s2 = Sheet::with_size("Hızlı Hesap", 60, 12);
        s2.set_styled(0, 0, "Örnek", header_cell_style());
        s2.set_styled(0, 1, "Ölçüm 1", header_cell_style());
        s2.set_styled(0, 2, "Ölçüm 2", header_cell_style());
        s2.set_styled(0, 3, "Toplam", header_cell_style());
        s2.set_styled(0, 4, "Fark", header_cell_style());
        s2.set_styled(0, 5, "Yüzde Fark (%)", header_cell_style());
        for (i, (name, v1, v2)) in [
            ("Gyroid %20", 18.4, 19.7),
            ("Gyroid %30", 31.2, 33.5),
            ("Diamond %20", 21.8, 22.4),
            ("Diamond %30", 36.1, 38.9),
            ("Schwarz-P %20", 15.9, 16.8),
            ("Schwarz-P %30", 27.6, 29.1),
        ]
        .iter()
        .enumerate()
        {
            let r = i + 1;
            let row1 = r + 1;
            s2.set_raw(r, 0, *name);
            s2.set_raw(r, 1, format!("{v1}"));
            s2.set_raw(r, 2, format!("{v2}"));
            s2.set_raw(r, 3, format!("=B{row1}+C{row1}"));
            s2.set_raw(r, 4, format!("=C{row1}-B{row1}"));
            s2.set_raw(r, 5, format!("=YÜZDE_FARK(C{row1}, B{row1})"));
        }
        s2.set_styled(8, 0, "Toplam", summary_cell_style());
        s2.set_styled(8, 1, "=TOPLA(B2:B7)", summary_cell_style());
        s2.set_styled(8, 2, "=TOPLA(C2:C7)", summary_cell_style());
        s2.set_styled(8, 3, "=TOPLA(D2:D7)", summary_cell_style());
        s2.set_styled(8, 4, "=TOPLA(E2:E7)", summary_cell_style());
        s2.set_styled(8, 5, "=ORTALAMA(F2:F7)", summary_cell_style());
        wb.sheets.push(s2);

        // Prebuilt live chart bound to Sheet 1
        let chart = ChartSpec::from_columns(
            "Gerilme — Gerinim Eğrisi (Canlı)",
            "Basma Deneyi",
            0,
            &[2, 3],
            1,
            12,
        );
        wb.charts.push(chart);
        wb.active_sheet = 0;
        wb.recalculate();
        wb
    }
}

struct WorkbookEvalProvider<'a> {
    sheets: &'a [Sheet],
    current_sheet: usize,
    sheet_name_to_idx: &'a HashMap<String, usize>,
    evaluated: &'a HashMap<(usize, CellCoord), CellValue>,
}

impl<'a> ValueProvider for WorkbookEvalProvider<'a> {
    fn get_cell(&self, sheet_name: Option<&str>, coord: CellCoord) -> CellValue {
        let si = match sheet_name {
            Some(name) => match self.sheet_name_to_idx.get(&name.to_lowercase()) {
                Some(&idx) => idx,
                None => return CellValue::Error(CellError::Ref(format!("Sayfa yok: {name}"))),
            },
            None => self.current_sheet,
        };
        if let Some(v) = self.evaluated.get(&(si, coord)) {
            return v.clone();
        }
        self.sheets[si].get_value(coord.row, coord.col)
    }
}

fn eval_node(
    key: (usize, CellCoord),
    sheets: &[Sheet],
    sheet_name_to_idx: &HashMap<String, usize>,
    parsed_formulas: &HashMap<(usize, CellCoord), Result<FormulaExpr, CellError>>,
    evaluated: &mut HashMap<(usize, CellCoord), CellValue>,
    visiting: &mut HashSet<(usize, CellCoord)>,
) -> CellValue {
    if let Some(v) = evaluated.get(&key) {
        return v.clone();
    }
    if !visiting.insert(key) {
        return CellValue::Error(CellError::Cycle);
    }

    let val = match parsed_formulas.get(&key) {
        Some(Ok(expr)) => {
            let mut deps = Vec::new();
            collect_dependencies(expr, &sheets[key.0].name, &mut deps);
            let mut cycle_hit = false;
            for (dep_sheet_name, dep_coord) in deps {
                if let Some(&dep_si) = sheet_name_to_idx.get(&dep_sheet_name.to_lowercase()) {
                    let dep_key = (dep_si, dep_coord);
                    if visiting.contains(&dep_key) {
                        cycle_hit = true;
                        break;
                    }
                    if parsed_formulas.contains_key(&dep_key) && !evaluated.contains_key(&dep_key) {
                        let dep_val = eval_node(
                            dep_key,
                            sheets,
                            sheet_name_to_idx,
                            parsed_formulas,
                            evaluated,
                            visiting,
                        );
                        if matches!(dep_val, CellValue::Error(CellError::Cycle)) {
                            cycle_hit = true;
                            break;
                        }
                    }
                }
            }
            if cycle_hit {
                CellValue::Error(CellError::Cycle)
            } else {
                let provider = WorkbookEvalProvider {
                    sheets,
                    current_sheet: key.0,
                    sheet_name_to_idx,
                    evaluated,
                };
                eval_formula(expr, &provider)
            }
        }
        Some(Err(err)) => CellValue::Error(err.clone()),
        None => sheets[key.0].get_value(key.1.row, key.1.col),
    };

    visiting.remove(&key);
    evaluated.insert(key, val.clone());
    val
}

fn split_title_unit(header: &str) -> Option<(String, String)> {
    let trimmed = header.trim();
    if let (Some(open), Some(close)) = (trimmed.rfind('['), trimmed.rfind(']')) {
        if open < close && close == trimmed.len() - 1 {
            let title = trimmed[..open].trim().to_string();
            let unit = trimmed[open + 1..close].trim().to_string();
            if !title.is_empty() && !unit.is_empty() {
                return Some((title, unit));
            }
        }
    }
    None
}

/// Simple RFC-4180 aware CSV/TSV parser.
pub fn parse_delimited_rows(text: &str, delimiter: char) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    let mut row = Vec::new();
    let mut field = String::new();
    let mut in_quotes = false;
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0;

    while i < chars.len() {
        let ch = chars[i];
        if in_quotes {
            if ch == '"' {
                if i + 1 < chars.len() && chars[i + 1] == '"' {
                    field.push('"');
                    i += 2;
                } else {
                    in_quotes = false;
                    i += 1;
                }
            } else {
                field.push(ch);
                i += 1;
            }
        } else if ch == '"' && field.is_empty() {
            in_quotes = true;
            i += 1;
        } else if ch == delimiter {
            row.push(std::mem::take(&mut field));
            i += 1;
        } else if ch == '\r' {
            if i + 1 < chars.len() && chars[i + 1] == '\n' {
                i += 2;
            } else {
                i += 1;
            }
            row.push(std::mem::take(&mut field));
            rows.push(std::mem::take(&mut row));
        } else if ch == '\n' {
            row.push(std::mem::take(&mut field));
            rows.push(std::mem::take(&mut row));
            i += 1;
        } else {
            field.push(ch);
            i += 1;
        }
    }
    if !field.is_empty() || !row.is_empty() {
        row.push(field);
        rows.push(row);
    }
    // Strip trailing completely empty line
    if rows
        .last()
        .is_some_and(|r| r.len() == 1 && r[0].is_empty())
    {
        rows.pop();
    }
    rows
}
