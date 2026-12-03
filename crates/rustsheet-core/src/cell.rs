use serde::{Deserialize, Serialize};
use std::fmt;

/// Zero-based (row, col) cell coordinate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellCoord {
    pub row: usize,
    pub col: usize,
}

impl CellCoord {
    pub const fn new(row: usize, col: usize) -> Self {
        Self { row, col }
    }

    pub fn to_a1(self) -> String {
        format!("{}{}", col_to_letters(self.col), self.row + 1)
    }
}

/// Inclusive rectangular range of cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct CellRange {
    pub start: CellCoord,
    pub end: CellCoord,
}

impl CellRange {
    pub fn new(a: CellCoord, b: CellCoord) -> Self {
        Self {
            start: CellCoord::new(a.row.min(b.row), a.col.min(b.col)),
            end: CellCoord::new(a.row.max(b.row), a.col.max(b.col)),
        }
    }

    pub fn normalized(&self) -> Self {
        Self::new(self.start, self.end)
    }

    pub fn contains(&self, c: CellCoord) -> bool {
        let r = self.normalized();
        c.row >= r.start.row && c.row <= r.end.row && c.col >= r.start.col && c.col <= r.end.col
    }

    pub fn row_count(&self) -> usize {
        let r = self.normalized();
        r.end.row - r.start.row + 1
    }

    pub fn col_count(&self) -> usize {
        let r = self.normalized();
        r.end.col - r.start.col + 1
    }

    pub fn to_a1(&self) -> String {
        let r = self.normalized();
        if r.start == r.end {
            r.start.to_a1()
        } else {
            format!("{}:{}", r.start.to_a1(), r.end.to_a1())
        }
    }

    pub fn iter(&self) -> impl Iterator<Item = CellCoord> {
        let r = self.normalized();
        (r.start.row..=r.end.row)
            .flat_map(move |row| (r.start.col..=r.end.col).map(move |col| CellCoord::new(row, col)))
    }
}

/// Convert zero-based column index to Excel column letters (0 -> "A", 25 -> "Z", 26 -> "AA").
pub fn col_to_letters(mut col: usize) -> String {
    let mut chars = Vec::new();
    loop {
        chars.push((b'A' + (col % 26) as u8) as char);
        if col < 26 {
            break;
        }
        col = col / 26 - 1;
    }
    chars.into_iter().rev().collect()
}

/// Convert Excel column letters (case-insensitive) to zero-based index.
pub fn letters_to_col(s: &str) -> Option<usize> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_alphabetic()) {
        return None;
    }
    let mut acc: usize = 0;
    for b in s.bytes() {
        let upper = b.to_ascii_uppercase();
        acc = acc.checked_mul(26)?.checked_add((upper - b'A') as usize + 1)?;
    }
    acc.checked_sub(1)
}

/// Parsed A1 cell reference with optional `$` absolute markers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParsedCellRef {
    pub col: usize,
    pub row: usize,
    pub abs_col: bool,
    pub abs_row: bool,
}

impl ParsedCellRef {
    pub fn to_coord(self) -> CellCoord {
        CellCoord::new(self.row, self.col)
    }

    pub fn format(self) -> String {
        format!(
            "{}{}{}{}",
            if self.abs_col { "$" } else { "" },
            col_to_letters(self.col),
            if self.abs_row { "$" } else { "" },
            self.row + 1
        )
    }
}

/// Parse an A1 reference such as `B3`, `$A$1`, `$C4`, `AA12`.
pub fn parse_a1(s: &str) -> Option<ParsedCellRef> {
    let bytes = s.as_bytes();
    let mut i = 0;
    let abs_col = if bytes.get(i) == Some(&b'$') {
        i += 1;
        true
    } else {
        false
    };
    let col_start = i;
    while i < bytes.len() && bytes[i].is_ascii_alphabetic() {
        i += 1;
    }
    if i == col_start || i - col_start > 3 {
        return None;
    }
    let col = letters_to_col(&s[col_start..i])?;
    let abs_row = if bytes.get(i) == Some(&b'$') {
        i += 1;
        true
    } else {
        false
    };
    let row_start = i;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i == row_start || i != bytes.len() {
        return None;
    }
    let row_1: usize = s[row_start..i].parse().ok()?;
    if row_1 == 0 {
        return None;
    }
    Some(ParsedCellRef {
        col,
        row: row_1 - 1,
        abs_col,
        abs_row,
    })
}

/// Parse an A1 range string like `"A2:B15"` or `"B3"`.
pub fn parse_a1_range(s: &str) -> Option<CellRange> {
    let trimmed = s.trim();
    if let Some((left, right)) = trimmed.split_once(':') {
        let a = parse_a1(left.trim())?;
        let b = parse_a1(right.trim())?;
        Some(CellRange::new(a.to_coord(), b.to_coord()))
    } else {
        let a = parse_a1(trimmed)?;
        Some(CellRange::new(a.to_coord(), a.to_coord()))
    }
}

/// Shift relative references in a formula string by `(d_row, d_col)` when filling/copying.
/// Absolute (`$A`, `$1`) references stay fixed. String literals are preserved untouched.
pub fn shift_formula_references(formula: &str, d_row: isize, d_col: isize) -> String {
    if !formula.trim_start().starts_with('=') {
        return formula.to_string();
    }
    let chars: Vec<char> = formula.chars().collect();
    let mut out = String::with_capacity(formula.len() + 8);
    let mut i = 0;
    let mut in_string = false;
    let mut in_single_quote = false;

    while i < chars.len() {
        let ch = chars[i];
        if ch == '"' && !in_single_quote {
            in_string = !in_string;
            out.push(ch);
            i += 1;
            continue;
        }
        if ch == '\'' && !in_string {
            in_single_quote = !in_single_quote;
            out.push(ch);
            i += 1;
            continue;
        }
        if in_string || in_single_quote {
            out.push(ch);
            i += 1;
            continue;
        }

        // Potential cell reference starts at `$` or ASCII letter not preceded by identifier char
        let prev_is_ident = i > 0 && (chars[i - 1].is_ascii_alphanumeric() || chars[i - 1] == '_');
        if !prev_is_ident && (ch == '$' || ch.is_ascii_alphabetic()) {
            let mut j = i;
            if j < chars.len() && chars[j] == '$' {
                j += 1;
            }
            let letters_start = j;
            while j < chars.len() && chars[j].is_ascii_alphabetic() {
                j += 1;
            }
            let letters_end = j;
            if j < chars.len() && chars[j] == '$' {
                j += 1;
            }
            let digits_start = j;
            while j < chars.len() && chars[j].is_ascii_digit() {
                j += 1;
            }
            let digits_end = j;
            let next_is_call_or_ident = j < chars.len()
                && (chars[j] == '(' || chars[j].is_ascii_alphabetic() || chars[j] == '_' || chars[j] == '!');

            if letters_end > letters_start && digits_end > digits_start && !next_is_call_or_ident {
                let token: String = chars[i..j].iter().collect();
                if let Some(mut parsed) = parse_a1(&token) {
                    let new_row = if parsed.abs_row {
                        parsed.row as isize
                    } else {
                        parsed.row as isize + d_row
                    };
                    let new_col = if parsed.abs_col {
                        parsed.col as isize
                    } else {
                        parsed.col as isize + d_col
                    };
                    if new_row >= 0 && new_col >= 0 {
                        parsed.row = new_row as usize;
                        parsed.col = new_col as usize;
                        out.push_str(&parsed.format());
                    } else {
                        out.push_str("#REF!");
                    }
                    i = j;
                    continue;
                }
            }
        }

        out.push(ch);
        i += 1;
    }
    out
}

/// Adjust cell references in a formula after inserting or deleting a row/column at `at`.
pub fn adjust_formula_for_structure(
    formula: &str,
    row_axis: bool,
    at: usize,
    delta: isize,
) -> String {
    if !formula.trim_start().starts_with('=') {
        return formula.to_string();
    }
    let chars: Vec<char> = formula.chars().collect();
    let mut out = String::with_capacity(formula.len() + 8);
    let mut i = 0;
    let mut in_string = false;

    while i < chars.len() {
        let ch = chars[i];
        if ch == '"' {
            in_string = !in_string;
            out.push(ch);
            i += 1;
            continue;
        }
        if in_string {
            out.push(ch);
            i += 1;
            continue;
        }
        let prev_is_ident = i > 0 && (chars[i - 1].is_ascii_alphanumeric() || chars[i - 1] == '_');
        if !prev_is_ident && (ch == '$' || ch.is_ascii_alphabetic()) {
            let mut j = i;
            if j < chars.len() && chars[j] == '$' {
                j += 1;
            }
            let ls = j;
            while j < chars.len() && chars[j].is_ascii_alphabetic() {
                j += 1;
            }
            let le = j;
            if j < chars.len() && chars[j] == '$' {
                j += 1;
            }
            let ds = j;
            while j < chars.len() && chars[j].is_ascii_digit() {
                j += 1;
            }
            let de = j;
            let next_bad = j < chars.len()
                && (chars[j] == '(' || chars[j].is_ascii_alphabetic() || chars[j] == '_' || chars[j] == '!');
            if le > ls && de > ds && !next_bad {
                let token: String = chars[i..j].iter().collect();
                if let Some(mut parsed) = parse_a1(&token) {
                    let target = if row_axis { &mut parsed.row } else { &mut parsed.col };
                    if delta > 0 {
                        if *target >= at {
                            *target = (*target as isize + delta) as usize;
                        }
                        out.push_str(&parsed.format());
                    } else if delta < 0 {
                        if *target == at {
                            out.push_str("#REF!");
                        } else if *target > at {
                            *target = (*target as isize + delta).max(0) as usize;
                            out.push_str(&parsed.format());
                        } else {
                            out.push_str(&parsed.format());
                        }
                    } else {
                        out.push_str(&parsed.format());
                    }
                    i = j;
                    continue;
                }
            }
        }
        out.push(ch);
        i += 1;
    }
    out
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CellError {
    DivZero,
    Value(String),
    Ref(String),
    Name(String),
    Cycle,
    NotAvailable,
    Parse(String),
}

impl fmt::Display for CellError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CellError::DivZero => write!(f, "#DIV/0!"),
            CellError::Value(_) => write!(f, "#VALUE!"),
            CellError::Ref(_) => write!(f, "#REF!"),
            CellError::Name(_) => write!(f, "#NAME?"),
            CellError::Cycle => write!(f, "#CYCLE!"),
            CellError::NotAvailable => write!(f, "#N/A"),
            CellError::Parse(_) => write!(f, "#ERR!"),
        }
    }
}

impl CellError {
    pub fn detail(&self) -> String {
        match self {
            CellError::DivZero => "Sıfıra bölme hatası (#DIV/0!)".into(),
            CellError::Value(m) => format!("Değer hatası: {m}"),
            CellError::Ref(m) => format!("Geçersiz hücre başvurusu: {m}"),
            CellError::Name(m) => format!("Tanınmayan fonksiyon/ad: {m}"),
            CellError::Cycle => "Döngüsel başvuru tespit edildi (#CYCLE!)".into(),
            CellError::NotAvailable => "Değer bulunamadı (#N/A)".into(),
            CellError::Parse(m) => format!("Formül söz dizimi hatası: {m}"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub enum CellValue {
    #[default]
    Empty,
    Number(f64),
    Text(String),
    Bool(bool),
    Error(CellError),
}

impl CellValue {
    pub fn as_number(&self) -> Option<f64> {
        match self {
            CellValue::Number(n) if n.is_finite() => Some(*n),
            CellValue::Bool(b) => Some(if *b { 1.0 } else { 0.0 }),
            CellValue::Text(s) => s.trim().replace(',', ".").parse::<f64>().ok().filter(|n| n.is_finite()),
            _ => None,
        }
    }

    pub fn is_empty(&self) -> bool {
        matches!(self, CellValue::Empty)
    }

    pub fn format_display(&self, fmt_kind: NumberFormat) -> String {
        match self {
            CellValue::Empty => String::new(),
            CellValue::Text(s) => s.clone(),
            CellValue::Bool(b) => if *b { "TRUE".into() } else { "FALSE".into() },
            CellValue::Error(e) => e.to_string(),
            CellValue::Number(n) => format_number(*n, fmt_kind),
        }
    }
}

pub fn format_number(n: f64, fmt_kind: NumberFormat) -> String {
    if !n.is_finite() {
        return "#NUM!".into();
    }
    let v = if n.abs() < 1e-13 { 0.0 } else { n };
    match fmt_kind {
        NumberFormat::Auto => {
            if v != 0.0 && (v.abs() >= 1e9 || v.abs() < 1e-4) {
                format!("{v:.4e}")
            } else if (v - v.round()).abs() < 1e-10 && v.abs() < 1e15 {
                format!("{}", v.round() as i64)
            } else {
                let s = format!("{v:.6}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
        }
        NumberFormat::Fixed(d) => format!("{v:.prec$}", prec = d as usize),
        NumberFormat::Scientific(d) => format!("{v:.prec$e}", prec = d as usize),
        NumberFormat::Percent(d) => format!("{:.prec$}%", v * 100.0, prec = d as usize),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum NumberFormat {
    #[default]
    Auto,
    Fixed(u8),
    Scientific(u8),
    Percent(u8),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum CellAlign {
    #[default]
    Auto,
    Left,
    Center,
    Right,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Default)]
pub struct CellStyle {
    #[serde(default)]
    pub bold: bool,
    #[serde(default)]
    pub italic: bool,
    #[serde(default)]
    pub format: NumberFormat,
    #[serde(default)]
    pub align: CellAlign,
    #[serde(default)]
    pub bg_rgb: Option<[u8; 3]>,
    #[serde(default)]
    pub fg_rgb: Option<[u8; 3]>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Cell {
    /// Raw user input (e.g., `"=SUM(B2:B10)"`, `"42.5"`, `"Gyroid"`).
    pub raw: String,
    /// Last evaluated value.
    #[serde(default)]
    pub value: CellValue,
    /// Optional cell visual/numeric formatting.
    #[serde(default)]
    pub style: CellStyle,
}

impl Cell {
    pub fn from_raw(raw: impl Into<String>) -> Self {
        let raw = raw.into();
        let value = parse_literal_value(&raw);
        Self {
            raw,
            value,
            style: CellStyle::default(),
        }
    }

    pub fn is_formula(&self) -> bool {
        self.raw.trim_start().starts_with('=')
    }

    pub fn display_text(&self) -> String {
        self.value.format_display(self.style.format)
    }
}

/// Parse non-formula raw string into a typed `CellValue`.
pub fn parse_literal_value(raw: &str) -> CellValue {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return CellValue::Empty;
    }
    if trimmed.starts_with('=') {
        return CellValue::Empty; // Will be evaluated by formula engine
    }
    if trimmed.eq_ignore_ascii_case("true") || trimmed.eq_ignore_ascii_case("doğru") {
        return CellValue::Bool(true);
    }
    if trimmed.eq_ignore_ascii_case("false") || trimmed.eq_ignore_ascii_case("yanlış") {
        return CellValue::Bool(false);
    }
    // Try standard float first, then allow percentage suffix like "25%"
    if let Ok(n) = trimmed.parse::<f64>() {
        if n.is_finite() {
            return CellValue::Number(n);
        }
    }
    if let Some(pct) = trimmed.strip_suffix('%') {
        if let Ok(n) = pct.trim().parse::<f64>() {
            if n.is_finite() {
                return CellValue::Number(n / 100.0);
            }
        }
    }
    CellValue::Text(raw.to_string())
}
