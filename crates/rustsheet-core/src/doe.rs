use std::collections::HashSet;

use serde::{Deserialize, Serialize};

use crate::cell::{col_to_letters, CellAlign, CellStyle, NumberFormat};
use crate::workbook::{header_cell_style, summary_cell_style, AxisRole, ColumnMeta, Sheet};

pub const MAX_DOE_ROWS: usize = 10_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum DoeMethod {
    #[default]
    FullFactorial,
    LatinHypercube,
    TaguchiL4,
    TaguchiL8,
    TaguchiL9,
    CentralComposite,
    BoxBehnken,
}

impl DoeMethod {
    pub const ALL: &'static [DoeMethod] = &[
        DoeMethod::FullFactorial,
        DoeMethod::LatinHypercube,
        DoeMethod::TaguchiL4,
        DoeMethod::TaguchiL8,
        DoeMethod::TaguchiL9,
        DoeMethod::CentralComposite,
        DoeMethod::BoxBehnken,
    ];

    pub fn label_tr(self) -> &'static str {
        match self {
            DoeMethod::FullFactorial => "DoE — Tam Faktöriyel",
            DoeMethod::LatinHypercube => "LHS — Latin Hypercube",
            DoeMethod::TaguchiL4 => "Taguchi L4 (2 Seviye)",
            DoeMethod::TaguchiL8 => "Taguchi L8 (2 Seviye)",
            DoeMethod::TaguchiL9 => "Taguchi L9 (3 Seviye)",
            DoeMethod::CentralComposite => "RSM — Merkezi Bileşik (CCD)",
            DoeMethod::BoxBehnken => "RSM — Box-Behnken (BBD)",
        }
    }

    pub fn short_label(self) -> &'static str {
        match self {
            DoeMethod::FullFactorial => "DoE",
            DoeMethod::LatinHypercube => "LHS",
            DoeMethod::TaguchiL4 => "L4",
            DoeMethod::TaguchiL8 => "L8",
            DoeMethod::TaguchiL9 => "L9",
            DoeMethod::CentralComposite => "CCD",
            DoeMethod::BoxBehnken => "BBD",
        }
    }

    pub fn description_tr(self) -> &'static str {
        match self {
            DoeMethod::FullFactorial => {
                "Seçili tüm değişken seviyelerinin tam Kartezyen kombinasyonunu oluşturur (RustMech DoE modu)."
            }
            DoeMethod::LatinHypercube => {
                "Sürekli değişkenleri [Min, Maks] aralığında tabakalı olarak örnekler (RustMech LHS / ML modu)."
            }
            DoeMethod::TaguchiL4 => "2–3 faktör, her biri 2 seviyeli 4 deneylik ortogonal dizi.",
            DoeMethod::TaguchiL8 => "2–7 faktör, her biri 2 seviyeli 8 deneylik ortogonal dizi.",
            DoeMethod::TaguchiL9 => "2–4 faktör, her biri 3 seviyeli 9 deneylik ortogonal dizi.",
            DoeMethod::CentralComposite => {
                "Yanıt yüzeyi (Response Surface) için köşe + eksenel yıldız + merkez noktaları."
            }
            DoeMethod::BoxBehnken => {
                "3–6 faktör için kenar orta noktaları + merkez noktalarından oluşan 3 seviyeli RSM tasarımı."
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum FactorKind {
    #[default]
    Float,
    Int,
    Categorical,
}

impl FactorKind {
    pub fn label_tr(self) -> &'static str {
        match self {
            FactorKind::Float => "Sayısal (Ondalık)",
            FactorKind::Int => "Tam Sayı",
            FactorKind::Categorical => "Kategorik (Liste)",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum NumericLevelMode {
    #[default]
    Bounds,
    ExplicitList,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DoeFactor {
    pub group: String,
    pub name: String,
    pub unit: String,
    pub kind: FactorKind,
    pub varying: bool,
    /// Value used when `varying == false`.
    pub fixed_value: String,
    pub level_mode: NumericLevelMode,
    pub min_val: f64,
    pub max_val: f64,
    /// Number of evenly spaced levels when `level_mode == Bounds` in Full Factorial.
    pub num_levels: usize,
    /// Explicit comma or semicolon separated numbers (RustMech `explicit_numbers` syntax).
    pub explicit_list: String,
    /// Available categorical options.
    pub choices: Vec<String>,
    /// Multi-selection flags aligned with `choices`.
    pub selected_choices: Vec<bool>,
}

impl DoeFactor {
    pub fn numeric(
        group: impl Into<String>,
        name: impl Into<String>,
        unit: impl Into<String>,
        fixed: f64,
        min_val: f64,
        max_val: f64,
        num_levels: usize,
        varying: bool,
    ) -> Self {
        Self {
            group: group.into(),
            name: name.into(),
            unit: unit.into(),
            kind: FactorKind::Float,
            varying,
            fixed_value: format_clean(fixed),
            level_mode: NumericLevelMode::Bounds,
            min_val,
            max_val,
            num_levels: num_levels.max(2),
            explicit_list: format!("{}, {}", format_clean(min_val), format_clean(max_val)),
            choices: Vec::new(),
            selected_choices: Vec::new(),
        }
    }

    pub fn integer(
        group: impl Into<String>,
        name: impl Into<String>,
        unit: impl Into<String>,
        fixed: i64,
        min_val: i64,
        max_val: i64,
        num_levels: usize,
        varying: bool,
    ) -> Self {
        Self {
            group: group.into(),
            name: name.into(),
            unit: unit.into(),
            kind: FactorKind::Int,
            varying,
            fixed_value: fixed.to_string(),
            level_mode: NumericLevelMode::Bounds,
            min_val: min_val as f64,
            max_val: max_val as f64,
            num_levels: num_levels.max(2),
            explicit_list: format!("{min_val}, {max_val}"),
            choices: Vec::new(),
            selected_choices: Vec::new(),
        }
    }

    pub fn categorical(
        group: impl Into<String>,
        name: impl Into<String>,
        choices: &[&str],
        varying: bool,
    ) -> Self {
        let choices_vec: Vec<String> = choices.iter().map(|s| (*s).to_string()).collect();
        let selected_choices = choices_vec
            .iter()
            .enumerate()
            .map(|(i, _)| if varying { i < 3 } else { i == 0 })
            .collect();
        let fixed_value = choices_vec.first().cloned().unwrap_or_default();
        Self {
            group: group.into(),
            name: name.into(),
            unit: String::new(),
            kind: FactorKind::Categorical,
            varying,
            fixed_value,
            level_mode: NumericLevelMode::ExplicitList,
            min_val: 0.0,
            max_val: 1.0,
            num_levels: 2,
            explicit_list: String::new(),
            choices: choices_vec,
            selected_choices,
        }
    }

    pub fn header_label(&self) -> String {
        if self.unit.trim().is_empty() {
            self.name.clone()
        } else {
            format!("{} [{}]", self.name, self.unit.trim())
        }
    }

    /// Resolve discrete levels for Full Factorial / Taguchi.
    pub fn resolve_levels(&self) -> Result<Vec<DoeValue>, String> {
        if !self.varying {
            return match self.kind {
                FactorKind::Categorical => Ok(vec![DoeValue::Text(self.fixed_value.clone())]),
                FactorKind::Int => {
                    let v: i64 = self
                        .fixed_value
                        .trim()
                        .parse::<f64>()
                        .map(|f| f.round() as i64)
                        .map_err(|_| format!("{}: geçerli bir tam sayı sabit değer girin.", self.name))?;
                    Ok(vec![DoeValue::Int(v)])
                }
                FactorKind::Float => {
                    let v: f64 = self
                        .fixed_value
                        .trim()
                        .replace(',', ".")
                        .parse()
                        .map_err(|_| format!("{}: geçerli bir sayısal sabit değer girin.", self.name))?;
                    Ok(vec![DoeValue::Float(v)])
                }
            };
        }

        match self.kind {
            FactorKind::Categorical => {
                let picked: Vec<DoeValue> = self
                    .choices
                    .iter()
                    .zip(self.selected_choices.iter())
                    .filter_map(|(c, &sel)| sel.then(|| DoeValue::Text(c.clone())))
                    .collect();
                if picked.is_empty() {
                    return Err(format!("{}: en az 1 kategorik seçenek işaretleyin.", self.name));
                }
                Ok(picked)
            }
            FactorKind::Float | FactorKind::Int => match self.level_mode {
                NumericLevelMode::ExplicitList => {
                    let nums = parse_explicit_numbers(&self.explicit_list, self.kind == FactorKind::Int)
                        .map_err(|e| format!("{}: {e}", self.name))?;
                    Ok(nums
                        .into_iter()
                        .map(|n| {
                            if self.kind == FactorKind::Int {
                                DoeValue::Int(n.round() as i64)
                            } else {
                                DoeValue::Float(n)
                            }
                        })
                        .collect())
                }
                NumericLevelMode::Bounds => {
                    if !self.min_val.is_finite() || !self.max_val.is_finite() || self.max_val <= self.min_val {
                        return Err(format!(
                            "{}: üst sınır ({}) alt sınırdan ({}) büyük olmalıdır.",
                            self.name, self.max_val, self.min_val
                        ));
                    }
                    let count = self.num_levels.clamp(2, 50);
                    let mut out = Vec::with_capacity(count);
                    for i in 0..count {
                        let t = i as f64 / (count - 1) as f64;
                        let val = self.min_val + t * (self.max_val - self.min_val);
                        if self.kind == FactorKind::Int {
                            let iv = val.round() as i64;
                            if !out.contains(&DoeValue::Int(iv)) {
                                out.push(DoeValue::Int(iv));
                            }
                        } else {
                            out.push(DoeValue::Float(round_sig(val, 10)));
                        }
                    }
                    Ok(out)
                }
            },
        }
    }
}

/// RustMech-compatible explicit number list parser: supports commas OR semicolons with decimal commas (`0,5; 1,25`).
pub fn parse_explicit_numbers(text: &str, integer_only: bool) -> Result<Vec<f64>, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Err("En az bir değer girin (ör. 10, 20, 30).".into());
    }
    let normalized;
    let tokens: Vec<&str> = if trimmed.contains(';') {
        normalized = trimmed.replace(',', ".");
        normalized.split(';').collect()
    } else {
        trimmed.split(',').collect()
    };
    let mut vals = Vec::new();
    for tok in tokens {
        let s = tok.trim();
        if s.is_empty() {
            continue;
        }
        let v: f64 = s
            .parse()
            .map_err(|_| format!("Geçersiz sayı: '{s}'"))?;
        if !v.is_finite() {
            return Err("Sonlu sayısal değerler girin.".into());
        }
        if integer_only && (v - v.round()).abs() > 1e-9 {
            return Err(format!("Tam sayı bekleniyor: '{s}'"));
        }
        let v_clean = if integer_only { v.round() } else { v };
        if vals.iter().any(|&old: &f64| (old - v_clean).abs() < 1e-12) {
            return Err(format!("Yinelenen seviye değeri: {s}"));
        }
        vals.push(v_clean);
    }
    if vals.is_empty() {
        return Err("Değer listesi boş.".into());
    }
    Ok(vals)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum DoeValue {
    Float(f64),
    Int(i64),
    Text(String),
}

impl DoeValue {
    pub fn as_display(&self) -> String {
        match self {
            DoeValue::Float(v) => format_clean(*v),
            DoeValue::Int(v) => v.to_string(),
            DoeValue::Text(s) => s.clone(),
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            DoeValue::Float(v) => Some(*v),
            DoeValue::Int(v) => Some(*v as f64),
            DoeValue::Text(_) => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DoeResponseColumn {
    pub name: String,
    pub unit: String,
    /// Optional formula template where `{row}` is replaced by the 1-based Excel row index.
    #[serde(default)]
    pub formula_template: String,
}

impl DoeResponseColumn {
    pub fn blank(name: impl Into<String>, unit: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            unit: unit.into(),
            formula_template: String::new(),
        }
    }

    pub fn header_label(&self) -> String {
        if self.unit.trim().is_empty() {
            self.name.clone()
        } else {
            format!("{} [{}]", self.name, self.unit.trim())
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DoeConfig {
    pub method: DoeMethod,
    pub sheet_name: String,
    pub test_prefix: String,
    pub factors: Vec<DoeFactor>,
    pub responses: Vec<DoeResponseColumn>,
    /// Factor names included in the auto-generated experiment name (RustMech Rename rule).
    /// Empty means use all varying factors automatically.
    pub naming_rule: Vec<String>,
    pub replicates: usize,
    pub randomize: bool,
    pub seed: u64,
    pub lhs_samples: usize,
    pub center_runs: usize,
    pub face_centered_ccd: bool,
    pub include_fixed_columns: bool,
    pub add_summary_formulas: bool,
}

impl DoeConfig {
    /// RustMech-inspired TPMS / Lattice Mechanical Experiment preset.
    pub fn preset_rustmech_tpms() -> Self {
        Self {
            method: DoeMethod::FullFactorial,
            sheet_name: "Deney Matrisi (TPMS)".into(),
            test_prefix: "TPMS".into(),
            factors: vec![
                DoeFactor::categorical(
                    "Yapı (Structure)",
                    "Yapı Tipi",
                    &["Gyroid", "Diamond", "Schwarz-P", "I-WP", "Split-P", "Neovius"],
                    true,
                ),
                DoeFactor::numeric(
                    "Yapı (Structure)",
                    "Katı Oranı",
                    "%",
                    25.0,
                    15.0,
                    35.0,
                    3,
                    true,
                ),
                DoeFactor::numeric(
                    "Yapı (Structure)",
                    "Hücre Boyutu",
                    "mm",
                    5.0,
                    4.0,
                    8.0,
                    3,
                    true,
                ),
                DoeFactor::numeric(
                    "Yapı (Structure)",
                    "Dış Boyut Z",
                    "mm",
                    20.0,
                    15.0,
                    30.0,
                    2,
                    false,
                ),
                DoeFactor::numeric(
                    "Malzeme (Material)",
                    "Elastik Modül",
                    "MPa",
                    2100.0,
                    1800.0,
                    3200.0,
                    2,
                    false,
                ),
                DoeFactor::integer(
                    "Çözücü & Ağ (Mesh)",
                    "Voksel / Eksen",
                    "",
                    64,
                    32,
                    96,
                    3,
                    false,
                ),
            ],
            responses: vec![
                DoeResponseColumn::blank("E_eff", "MPa"),
                DoeResponseColumn::blank("Akma Gerilmesi", "MPa"),
                DoeResponseColumn::blank("Enerji Sönümleme", "J/cm³"),
            ],
            naming_rule: Vec::new(),
            replicates: 1,
            randomize: false,
            seed: 42,
            lhs_samples: 24,
            center_runs: 3,
            face_centered_ccd: false,
            include_fixed_columns: false,
            add_summary_formulas: true,
        }
    }

    /// CFD / Thermal (CHT) RustMech preset.
    pub fn preset_rustmech_cfd() -> Self {
        Self {
            method: DoeMethod::LatinHypercube,
            sheet_name: "Deney Matrisi (CFD-CHT)".into(),
            test_prefix: "CFD".into(),
            factors: vec![
                DoeFactor::categorical(
                    "Yapı (Structure)",
                    "Kanal Geometrisi",
                    &["Gyroid", "Diamond", "Schwarz-P"],
                    true,
                ),
                DoeFactor::numeric(
                    "Akış (CFD)",
                    "Giriş Hızı",
                    "m/s",
                    0.5,
                    0.1,
                    2.0,
                    4,
                    true,
                ),
                DoeFactor::numeric(
                    "Yapı (Structure)",
                    "Gözeneklilik",
                    "%",
                    70.0,
                    55.0,
                    85.0,
                    3,
                    true,
                ),
                DoeFactor::numeric(
                    "Termal (CHT)",
                    "Duvar Sıcaklığı",
                    "°C",
                    80.0,
                    50.0,
                    120.0,
                    3,
                    true,
                ),
                DoeFactor::numeric(
                    "Akışkan",
                    "Akışkan Sıcaklığı",
                    "°C",
                    25.0,
                    20.0,
                    35.0,
                    2,
                    false,
                ),
            ],
            responses: vec![
                DoeResponseColumn::blank("Basınç Düşümü", "Pa"),
                DoeResponseColumn::blank("Nusselt (Nu)", ""),
                DoeResponseColumn::blank("Isı Transfer Kats.", "W/m²K"),
            ],
            naming_rule: Vec::new(),
            replicates: 1,
            randomize: false,
            seed: 42,
            lhs_samples: 20,
            center_runs: 3,
            face_centered_ccd: false,
            include_fixed_columns: false,
            add_summary_formulas: true,
        }
    }

    /// General Process / RSM Optimization preset (CCD / Box-Behnken ready).
    pub fn preset_process_rsm() -> Self {
        Self {
            method: DoeMethod::CentralComposite,
            sheet_name: "Deney Matrisi (RSM)".into(),
            test_prefix: "OPT".into(),
            factors: vec![
                DoeFactor::numeric("Proses", "Sıcaklık", "°C", 180.0, 150.0, 210.0, 3, true),
                DoeFactor::numeric("Proses", "Basınç", "bar", 40.0, 20.0, 60.0, 3, true),
                DoeFactor::numeric("Proses", "Süre", "dk", 30.0, 15.0, 45.0, 3, true),
                DoeFactor::numeric("Formülasyon", "Katkı Oranı", "%", 5.0, 2.0, 8.0, 3, false),
            ],
            responses: vec![
                DoeResponseColumn::blank("Çekme Dayanımı", "MPa"),
                DoeResponseColumn::blank("Yoğunluk", "g/cm³"),
            ],
            naming_rule: Vec::new(),
            replicates: 1,
            randomize: true,
            seed: 42,
            lhs_samples: 20,
            center_runs: 4,
            face_centered_ccd: true,
            include_fixed_columns: false,
            add_summary_formulas: true,
        }
    }

    /// Quick estimate of row count before generating (for live UI preview badge).
    pub fn estimated_runs(&self) -> Result<usize, String> {
        let varying: Vec<&DoeFactor> = self.factors.iter().filter(|f| f.varying).collect();
        let reps = self.replicates.clamp(1, 20);
        let base = match self.method {
            DoeMethod::FullFactorial => {
                if varying.is_empty() {
                    1
                } else {
                    let mut prod = 1usize;
                    for f in &varying {
                        let lv = f.resolve_levels()?;
                        prod = prod.saturating_mul(lv.len());
                    }
                    prod
                }
            }
            DoeMethod::LatinHypercube => {
                let mut cat_prod = 1usize;
                for f in varying.iter().filter(|f| f.kind == FactorKind::Categorical) {
                    cat_prod = cat_prod.saturating_mul(f.resolve_levels()?.len());
                }
                let has_num = varying.iter().any(|f| f.kind != FactorKind::Categorical);
                if has_num {
                    cat_prod.saturating_mul(self.lhs_samples.clamp(2, 5000))
                } else {
                    cat_prod
                }
            }
            DoeMethod::TaguchiL4 => 4,
            DoeMethod::TaguchiL8 => 8,
            DoeMethod::TaguchiL9 => 9,
            DoeMethod::CentralComposite => {
                let k = varying.iter().filter(|f| f.kind != FactorKind::Categorical).count();
                if !(2..=6).contains(&k) {
                    return Err("CCD için 2–6 adet sayısal değişken seçin.".into());
                }
                (1usize << k) + 2 * k + self.center_runs.clamp(1, 20)
            }
            DoeMethod::BoxBehnken => {
                let k = varying.iter().filter(|f| f.kind != FactorKind::Categorical).count();
                if !(3..=6).contains(&k) {
                    return Err("Box-Behnken için 3–6 adet sayısal değişken seçin.".into());
                }
                let pairs = k * (k - 1) / 2;
                pairs * 4 + self.center_runs.clamp(1, 20)
            }
        };
        Ok(base.saturating_mul(reps))
    }
}

#[derive(Debug, Clone)]
pub struct DoeRow {
    pub run_order: usize,
    pub std_order: usize,
    pub replicate: usize,
    pub sample_name: String,
    pub values: Vec<DoeValue>,
}

#[derive(Debug, Clone)]
pub struct DoeMatrix {
    pub method: DoeMethod,
    pub factor_headers: Vec<String>,
    pub factor_units: Vec<String>,
    pub factor_names: Vec<String>,
    pub response_headers: Vec<String>,
    pub response_units: Vec<String>,
    pub response_templates: Vec<String>,
    pub rows: Vec<DoeRow>,
    pub has_duplicate_names: bool,
}

impl DoeMatrix {
    /// Convert the generated experiment matrix into a formatted, formula-ready Excel `Sheet`.
    pub fn to_sheet(&self, name: impl Into<String>, add_summary: bool) -> Sheet {
        let fixed_cols = 4; // Run, StdOrder, Deney Adı, Tekrar
        let total_cols = (fixed_cols + self.factor_headers.len() + self.response_headers.len()).max(10);
        let extra_rows = if add_summary { 10 } else { 4 };
        let total_rows = (self.rows.len() + extra_rows).max(40);
        let mut sheet = Sheet::with_size(name, total_rows, total_cols);

        // 1. Headers
        let base_headers = [
            ("Run", "", 58.0, AxisRole::None),
            ("Std", "", 54.0, AxisRole::None),
            ("Deney Adı", "", 165.0, AxisRole::None),
            ("Tekrar", "", 62.0, AxisRole::None),
        ];
        for (c, (title, unit, w, axis)) in base_headers.iter().enumerate() {
            sheet.columns[c] = ColumnMeta {
                title: (*title).into(),
                unit: (*unit).into(),
                axis: *axis,
                width: *w,
            };
            sheet.set_styled(0, c, *title, header_cell_style());
        }

        let mut numeric_factor_assigned = 0usize;
        for (i, hdr) in self.factor_headers.iter().enumerate() {
            let c = fixed_cols + i;
            let is_numeric = self
                .rows
                .first()
                .and_then(|r| r.values.get(i))
                .is_some_and(|v| v.as_f64().is_some());
            let axis = if is_numeric && numeric_factor_assigned == 0 {
                numeric_factor_assigned += 1;
                AxisRole::X
            } else {
                AxisRole::None
            };
            sheet.columns[c] = ColumnMeta {
                title: self.factor_names[i].clone(),
                unit: self.factor_units[i].clone(),
                axis,
                width: 122.0,
            };
            sheet.set_styled(0, c, hdr.clone(), header_cell_style());
        }

        let resp_header_style = CellStyle {
            bold: true,
            italic: false,
            format: NumberFormat::Auto,
            align: CellAlign::Center,
            bg_rgb: Some([222, 238, 252]),
            fg_rgb: Some([29, 78, 216]),
        };
        for (i, hdr) in self.response_headers.iter().enumerate() {
            let c = fixed_cols + self.factor_headers.len() + i;
            sheet.columns[c] = ColumnMeta {
                title: hdr.clone(),
                unit: self.response_units[i].clone(),
                axis: if i == 0 { AxisRole::Y } else { AxisRole::None },
                width: 132.0,
            };
            sheet.set_styled(0, c, hdr.clone(), resp_header_style.clone());
        }

        // 2. Experiment Rows
        for (idx, row) in self.rows.iter().enumerate() {
            let r = idx + 1;
            let row1 = r + 1;
            sheet.set_raw(r, 0, row.run_order.to_string());
            sheet.set_raw(r, 1, row.std_order.to_string());
            sheet.set_raw(r, 2, row.sample_name.clone());
            sheet.set_raw(r, 3, row.replicate.to_string());
            for (fi, val) in row.values.iter().enumerate() {
                sheet.set_raw(r, fixed_cols + fi, val.as_display());
            }
            for (ri, tpl) in self.response_templates.iter().enumerate() {
                if !tpl.trim().is_empty() {
                    let formula = tpl.replace("{row}", &row1.to_string());
                    sheet.set_raw(r, fixed_cols + self.factor_headers.len() + ri, formula);
                }
            }
        }

        // 3. Live Summary Formulas (AVERAGE, STDEV, MIN, MAX, DIFF)
        if add_summary && !self.rows.is_empty() {
            let data_r1 = 2;
            let data_r2 = self.rows.len() + 1;
            let base_r = self.rows.len() + 2;
            let summaries = [
                ("ORTALAMA", "AVERAGE"),
                ("STD SAPMA", "STDEV"),
                ("MİNİMUM", "MIN"),
                ("MAKSİMUM", "MAX"),
                ("FARK (MAK-MİN)", "DIFF"),
            ];
            let label_style = CellStyle {
                bold: true,
                italic: false,
                format: NumberFormat::Auto,
                align: CellAlign::Left,
                bg_rgb: Some([245, 241, 232]),
                fg_rgb: Some([41, 37, 36]),
            };
            for (offset, (tr_label, func)) in summaries.iter().enumerate() {
                let r = base_r + offset;
                sheet.set_styled(r, 2, *tr_label, label_style.clone());
                // Apply summary formulas to all numeric factor columns AND response columns
                for fi in 0..self.factor_headers.len() {
                    let is_num = self
                        .rows
                        .first()
                        .and_then(|row| row.values.get(fi))
                        .is_some_and(|v| v.as_f64().is_some());
                    if is_num {
                        let c = fixed_cols + fi;
                        let col_l = col_to_letters(c);
                        sheet.set_styled(
                            r,
                            c,
                            format!("=IFERROR({func}({col_l}{data_r1}:{col_l}{data_r2}), \"\")"),
                            summary_cell_style(),
                        );
                    }
                }
                for ri in 0..self.response_headers.len() {
                    let c = fixed_cols + self.factor_headers.len() + ri;
                    let col_l = col_to_letters(c);
                    sheet.set_styled(
                        r,
                        c,
                        format!("=IFERROR({func}({col_l}{data_r1}:{col_l}{data_r2}), \"\")"),
                        summary_cell_style(),
                    );
                }
            }
        }

        sheet
    }

    pub fn to_csv(&self) -> String {
        let mut out = String::new();
        let mut headers = vec![
            "Run".to_string(),
            "StdOrder".to_string(),
            "Experiment".to_string(),
            "Replicate".to_string(),
        ];
        headers.extend(self.factor_headers.iter().cloned());
        headers.extend(self.response_headers.iter().cloned());
        out.push_str(&csv_row(&headers));
        out.push('\n');
        for row in &self.rows {
            let mut cols = vec![
                row.run_order.to_string(),
                row.std_order.to_string(),
                row.sample_name.clone(),
                row.replicate.to_string(),
            ];
            cols.extend(row.values.iter().map(DoeValue::as_display));
            for _ in &self.response_headers {
                cols.push(String::new());
            }
            out.push_str(&csv_row(&cols));
            out.push('\n');
        }
        out
    }
}

/// Generate a complete Experiment Matrix (`DoeMatrix`) from a `DoeConfig`.
pub fn generate_doe_matrix(cfg: &DoeConfig) -> Result<DoeMatrix, String> {
    if cfg.factors.is_empty() {
        return Err("En az bir parametre tanımlayın.".into());
    }
    let reps = cfg.replicates.clamp(1, 20);
    let active_indices: Vec<usize> = cfg
        .factors
        .iter()
        .enumerate()
        .filter(|(_, f)| f.varying || cfg.include_fixed_columns)
        .map(|(i, _)| i)
        .collect();
    if active_indices.is_empty() {
        return Err("En az bir parametreyi 'Değişken' olarak işaretleyin.".into());
    }

    let base_rows: Vec<Vec<DoeValue>> = match cfg.method {
        DoeMethod::FullFactorial => generate_full_factorial(&cfg.factors, &active_indices)?,
        DoeMethod::LatinHypercube => {
            generate_lhs(&cfg.factors, &active_indices, cfg.lhs_samples, cfg.seed)?
        }
        DoeMethod::TaguchiL4 => generate_taguchi(&cfg.factors, &active_indices, 4)?,
        DoeMethod::TaguchiL8 => generate_taguchi(&cfg.factors, &active_indices, 8)?,
        DoeMethod::TaguchiL9 => generate_taguchi(&cfg.factors, &active_indices, 9)?,
        DoeMethod::CentralComposite => generate_ccd(
            &cfg.factors,
            &active_indices,
            cfg.center_runs.clamp(1, 20),
            cfg.face_centered_ccd,
        )?,
        DoeMethod::BoxBehnken => {
            generate_box_behnken(&cfg.factors, &active_indices, cfg.center_runs.clamp(1, 20))?
        }
    };

    if base_rows.len().saturating_mul(reps) > MAX_DOE_ROWS {
        return Err(format!(
            "Deney sayısı sınırı aşıldı (en fazla {MAX_DOE_ROWS} satır). Seviye veya tekrar sayısını azaltın."
        ));
    }

    let factor_names: Vec<String> = active_indices
        .iter()
        .map(|&i| cfg.factors[i].name.clone())
        .collect();
    let factor_headers: Vec<String> = active_indices
        .iter()
        .map(|&i| cfg.factors[i].header_label())
        .collect();
    let factor_units: Vec<String> = active_indices
        .iter()
        .map(|&i| cfg.factors[i].unit.clone())
        .collect();

    // Determine which active columns participate in sample naming (RustMech Rename rule)
    let naming_indices: Vec<usize> = if cfg.naming_rule.is_empty() {
        active_indices
            .iter()
            .enumerate()
            .filter(|&(_, &fi)| cfg.factors[fi].varying)
            .map(|(col_i, _)| col_i)
            .collect()
    } else {
        cfg.naming_rule
            .iter()
            .filter_map(|name| factor_names.iter().position(|n| n == name))
            .collect()
    };

    // Expand replicates
    let mut rows = Vec::with_capacity(base_rows.len() * reps);
    for rep in 1..=reps {
        for (std_idx, vals) in base_rows.iter().enumerate() {
            let mut parts = Vec::new();
            if !cfg.test_prefix.trim().is_empty() {
                parts.push(cfg.test_prefix.trim().to_string());
            }
            for &ci in &naming_indices {
                if let Some(v) = vals.get(ci) {
                    parts.push(v.as_display().replace(' ', ""));
                }
            }
            if reps > 1 {
                parts.push(format!("R{rep}"));
            }
            let sample_name = if parts.is_empty() {
                format!("EXP_{:03}", std_idx + 1)
            } else {
                parts.join("_")
            };
            rows.push(DoeRow {
                run_order: 0,
                std_order: std_idx + 1,
                replicate: rep,
                sample_name,
                values: vals.clone(),
            });
        }
    }

    // Optional deterministic Fisher-Yates shuffle
    if cfg.randomize && rows.len() > 1 {
        let mut rng = SplitMix64::new(cfg.seed);
        for i in (1..rows.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            rows.swap(i, j);
        }
    }

    let mut seen_names = HashSet::new();
    let mut has_duplicate_names = false;
    for (idx, row) in rows.iter_mut().enumerate() {
        row.run_order = idx + 1;
        if !seen_names.insert(row.sample_name.clone()) {
            has_duplicate_names = true;
        }
    }

    Ok(DoeMatrix {
        method: cfg.method,
        factor_headers,
        factor_units,
        factor_names,
        response_headers: cfg.responses.iter().map(DoeResponseColumn::header_label).collect(),
        response_units: cfg.responses.iter().map(|r| r.unit.clone()).collect(),
        response_templates: cfg
            .responses
            .iter()
            .map(|r| r.formula_template.clone())
            .collect(),
        rows,
        has_duplicate_names,
    })
}

fn generate_full_factorial(
    factors: &[DoeFactor],
    active: &[usize],
) -> Result<Vec<Vec<DoeValue>>, String> {
    let mut level_lists = Vec::with_capacity(active.len());
    let mut total = 1usize;
    for &fi in active {
        let levels = factors[fi].resolve_levels()?;
        total = total.saturating_mul(levels.len());
        if total > MAX_DOE_ROWS {
            return Err(format!(
                "Kombinasyon sayısı {MAX_DOE_ROWS} sınırını aşıyor."
            ));
        }
        level_lists.push(levels);
    }

    let mut rows: Vec<Vec<DoeValue>> = vec![Vec::with_capacity(active.len())];
    for levels in level_lists {
        let mut next = Vec::with_capacity(rows.len() * levels.len());
        for prefix in &rows {
            for val in &levels {
                let mut r = prefix.clone();
                r.push(val.clone());
                next.push(r);
            }
        }
        rows = next;
    }
    Ok(rows)
}

/// RustMech-style Latin Hypercube Sampling: stratifies all varying numeric factors in [min, max],
/// paired cleanly across all categorical factor combinations so designs remain comparable!
fn generate_lhs(
    factors: &[DoeFactor],
    active: &[usize],
    n_samples: usize,
    seed: u64,
) -> Result<Vec<Vec<DoeValue>>, String> {
    let n = n_samples.clamp(2, 5000);
    let mut cat_cols = Vec::new();
    let mut num_cols = Vec::new();
    let mut fixed_cols = Vec::new();

    for (col_pos, &fi) in active.iter().enumerate() {
        let f = &factors[fi];
        if !f.varying {
            let lv = f.resolve_levels()?;
            fixed_cols.push((col_pos, lv[0].clone()));
        } else if f.kind == FactorKind::Categorical {
            let lv = f.resolve_levels()?;
            cat_cols.push((col_pos, lv));
        } else {
            if !f.min_val.is_finite() || !f.max_val.is_finite() || f.max_val <= f.min_val {
                return Err(format!(
                    "{}: LHS için üst sınır alt sınırdan büyük olmalıdır.",
                    f.name
                ));
            }
            num_cols.push((col_pos, f.kind, f.min_val, f.max_val));
        }
    }

    // Build categorical cartesian product (at least 1 empty combo)
    let mut cat_combos: Vec<Vec<(usize, DoeValue)>> = vec![Vec::new()];
    for (col_pos, levels) in cat_cols {
        let mut next = Vec::new();
        for prefix in &cat_combos {
            for val in &levels {
                let mut c = prefix.clone();
                c.push((col_pos, val.clone()));
                next.push(c);
            }
        }
        cat_combos = next;
    }

    if num_cols.is_empty() {
        return generate_full_factorial(factors, active);
    }

    if cat_combos.len().saturating_mul(n) > MAX_DOE_ROWS {
        return Err(format!(
            "LHS toplam satır sayısı ({} × {}) {MAX_DOE_ROWS} sınırını aşıyor.",
            cat_combos.len(),
            n
        ));
    }

    let mut rng = SplitMix64::new(seed);
    // Generate stratified Latin Hypercube samples in [0, 1) per numeric dimension
    let mut stratified: Vec<Vec<DoeValue>> = Vec::with_capacity(num_cols.len());
    for &(_, kind, lo, hi) in &num_cols {
        let mut perm: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            perm.swap(i, j);
        }
        let mut col_vals = Vec::with_capacity(n);
        for bin in perm {
            let u = (bin as f64 + rng.next_f64()) / n as f64;
            if kind == FactorKind::Int {
                let lo_i = lo.round() as i64;
                let hi_i = hi.round() as i64;
                let span = (hi_i - lo_i + 1).max(1) as f64;
                let sampled = (lo_i as f64 + (u * span).floor()).min(hi_i as f64) as i64;
                col_vals.push(DoeValue::Int(sampled));
            } else {
                let sampled = lo + u * (hi - lo);
                col_vals.push(DoeValue::Float(round_sig(sampled, 6)));
            }
        }
        stratified.push(col_vals);
    }

    let mut rows = Vec::with_capacity(cat_combos.len() * n);
    for combo in &cat_combos {
        for s_idx in 0..n {
            let mut row = vec![DoeValue::Float(0.0); active.len()];
            for &(cp, ref v) in &fixed_cols {
                row[cp] = v.clone();
            }
            for &(cp, ref v) in combo {
                row[cp] = v.clone();
            }
            for (dim_i, &(cp, _, _, _)) in num_cols.iter().enumerate() {
                row[cp] = stratified[dim_i][s_idx].clone();
            }
            rows.push(row);
        }
    }
    Ok(rows)
}

fn generate_taguchi(
    factors: &[DoeFactor],
    active: &[usize],
    size: usize,
) -> Result<Vec<Vec<DoeValue>>, String> {
    let varying_cols: Vec<(usize, &DoeFactor)> = active
        .iter()
        .enumerate()
        .filter(|&(_, &fi)| factors[fi].varying)
        .map(|(cp, &fi)| (cp, &factors[fi]))
        .collect();

    let (min_f, max_f, req_levels) = match size {
        4 => (2, 3, 2),
        8 => (2, 7, 2),
        9 => (2, 4, 3),
        _ => unreachable!(),
    };
    if !(min_f..=max_f).contains(&varying_cols.len()) {
        return Err(format!(
            "Taguchi L{size} için {min_f}–{max_f} adet değişken seçilmelidir (şu an: {}).",
            varying_cols.len()
        ));
    }

    let mut level_map: Vec<(usize, Vec<DoeValue>)> = Vec::new();
    for &(cp, f) in &varying_cols {
        let levels = match f.kind {
            FactorKind::Categorical => f.resolve_levels()?,
            FactorKind::Float | FactorKind::Int => {
                if f.level_mode == NumericLevelMode::ExplicitList {
                    f.resolve_levels()?
                } else {
                    let mut tmp = f.clone();
                    tmp.num_levels = req_levels;
                    tmp.resolve_levels()?
                }
            }
        };
        if levels.len() != req_levels {
            return Err(format!(
                "{}: Taguchi L{size} tam {req_levels} seviye gerektirir (bulunan: {}).",
                f.name,
                levels.len()
            ));
        }
        level_map.push((cp, levels));
    }

    // Build orthogonal array indices (matches Datenburg DoeDesignService)
    let coded_rows: Vec<Vec<usize>> = if size == 9 {
        let mut r = Vec::with_capacity(9);
        for a in 0..3 {
            for b in 0..3 {
                r.push(vec![a, b, (a + b) % 3, (a + 2 * b) % 3]);
            }
        }
        r
    } else {
        let dim = if size == 4 { 2 } else { 3 };
        let n_runs = 1usize << dim;
        let n_cols = n_runs - 1;
        let mut r = Vec::with_capacity(n_runs);
        for run in 0..n_runs {
            let mut row = Vec::with_capacity(n_cols);
            for mask in 1..=n_cols {
                let parity = (run & mask).count_ones() as usize % 2;
                row.push(parity);
            }
            r.push(row);
        }
        r
    };

    let mut fixed_defaults = Vec::new();
    for (cp, &fi) in active.iter().enumerate() {
        if !factors[fi].varying {
            fixed_defaults.push((cp, factors[fi].resolve_levels()?[0].clone()));
        }
    }

    let mut out = Vec::with_capacity(coded_rows.len());
    for coded in coded_rows {
        let mut row = vec![DoeValue::Float(0.0); active.len()];
        for &(cp, ref v) in &fixed_defaults {
            row[cp] = v.clone();
        }
        for (i, (cp, levels)) in level_map.iter().enumerate() {
            row[*cp] = levels[coded[i]].clone();
        }
        out.push(row);
    }
    Ok(out)
}

fn generate_ccd(
    factors: &[DoeFactor],
    active: &[usize],
    center_runs: usize,
    face_centered: bool,
) -> Result<Vec<Vec<DoeValue>>, String> {
    let num_varying: Vec<(usize, &DoeFactor)> = active
        .iter()
        .enumerate()
        .filter(|&(_, &fi)| factors[fi].varying && factors[fi].kind != FactorKind::Categorical)
        .map(|(cp, &fi)| (cp, &factors[fi]))
        .collect();
    let k = num_varying.len();
    if !(2..=6).contains(&k) {
        return Err(format!(
            "Merkezi Bileşik Tasarım (CCD) için 2–6 sayısal değişken seçin (şu an: {k})."
        ));
    }
    for &(_, f) in &num_varying {
        if f.max_val <= f.min_val {
            return Err(format!("{}: üst sınır alt sınırdan büyük olmalıdır.", f.name));
        }
    }

    let alpha = if face_centered {
        1.0
    } else {
        (1usize << k as u32).pow(1) as f64
    };
    let alpha = if face_centered { 1.0 } else { alpha.powf(0.25) };

    let mut coded_points: Vec<Vec<f64>> = Vec::new();
    // 2^k factorial corners
    for mask in 0..(1usize << k) {
        let mut pt = Vec::with_capacity(k);
        for bit in 0..k {
            pt.push(if (mask >> bit) & 1 == 1 { 1.0 } else { -1.0 });
        }
        coded_points.push(pt);
    }
    // 2k axial (star) points
    for i in 0..k {
        let mut plus = vec![0.0; k];
        plus[i] = alpha;
        coded_points.push(plus);
        let mut minus = vec![0.0; k];
        minus[i] = -alpha;
        coded_points.push(minus);
    }
    // Center points
    for _ in 0..center_runs {
        coded_points.push(vec![0.0; k]);
    }

    decode_rsm_points(factors, active, &num_varying, &coded_points)
}

fn generate_box_behnken(
    factors: &[DoeFactor],
    active: &[usize],
    center_runs: usize,
) -> Result<Vec<Vec<DoeValue>>, String> {
    let num_varying: Vec<(usize, &DoeFactor)> = active
        .iter()
        .enumerate()
        .filter(|&(_, &fi)| factors[fi].varying && factors[fi].kind != FactorKind::Categorical)
        .map(|(cp, &fi)| (cp, &factors[fi]))
        .collect();
    let k = num_varying.len();
    if !(3..=6).contains(&k) {
        return Err(format!(
            "Box-Behnken tasarımı için 3–6 sayısal değişken seçin (şu an: {k})."
        ));
    }
    for &(_, f) in &num_varying {
        if f.max_val <= f.min_val {
            return Err(format!("{}: üst sınır alt sınırdan büyük olmalıdır.", f.name));
        }
    }

    let mut coded_points: Vec<Vec<f64>> = Vec::new();
    for i in 0..k {
        for j in (i + 1)..k {
            for &si in &[-1.0, 1.0] {
                for &sj in &[-1.0, 1.0] {
                    let mut pt = vec![0.0; k];
                    pt[i] = si;
                    pt[j] = sj;
                    coded_points.push(pt);
                }
            }
        }
    }
    for _ in 0..center_runs {
        coded_points.push(vec![0.0; k]);
    }

    decode_rsm_points(factors, active, &num_varying, &coded_points)
}

fn decode_rsm_points(
    factors: &[DoeFactor],
    active: &[usize],
    num_varying: &[(usize, &DoeFactor)],
    coded_points: &[Vec<f64>],
) -> Result<Vec<Vec<DoeValue>>, String> {
    let mut defaults = Vec::new();
    for (cp, &fi) in active.iter().enumerate() {
        if !factors[fi].varying || factors[fi].kind == FactorKind::Categorical {
            let lv = factors[fi].resolve_levels()?;
            defaults.push((cp, lv[0].clone()));
        }
    }

    let mut out = Vec::with_capacity(coded_points.len());
    for pt in coded_points {
        let mut row = vec![DoeValue::Float(0.0); active.len()];
        for &(cp, ref v) in &defaults {
            row[cp] = v.clone();
        }
        for (dim, &(cp, f)) in num_varying.iter().enumerate() {
            let mid = 0.5 * (f.min_val + f.max_val);
            let half = 0.5 * (f.max_val - f.min_val);
            let actual = mid + pt[dim] * half;
            row[cp] = if f.kind == FactorKind::Int {
                DoeValue::Int(actual.round() as i64)
            } else {
                DoeValue::Float(round_sig(actual, 6))
            };
        }
        out.push(row);
    }
    Ok(out)
}

/// Deterministic zero-dependency SplitMix64 PRNG for reproducible LHS & randomization.
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

fn round_sig(val: f64, decimals: i32) -> f64 {
    let f = 10f64.powi(decimals);
    (val * f).round() / f
}

fn format_clean(v: f64) -> String {
    if !v.is_finite() {
        return "0".into();
    }
    let clean = if v.abs() < 1e-12 { 0.0 } else { v };
    if (clean - clean.round()).abs() < 1e-9 && clean.abs() < 1e12 {
        format!("{}", clean.round() as i64)
    } else {
        let s = format!("{clean:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn csv_row(fields: &[String]) -> String {
    fields
        .iter()
        .map(|s| {
            if s.contains(',') || s.contains('"') || s.contains('\n') {
                format!("\"{}\"", s.replace('"', "\"\""))
            } else {
                s.clone()
            }
        })
        .collect::<Vec<_>>()
        .join(",")
}
