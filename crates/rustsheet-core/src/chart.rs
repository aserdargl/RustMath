use serde::{Deserialize, Serialize};

use crate::cell::{col_to_letters, parse_a1_range, CellRange, CellValue};
use crate::workbook::Workbook;

pub const CHART_PALETTE: &[[u8; 3]] = &[
    [36, 120, 200], // Datenburg scientific blue
    [217, 119, 50], // Warm amber/orange
    [33, 136, 73],  // Datenburg green
    [168, 85, 247], // Violet
    [220, 38, 38],  // Crimson
    [14, 165, 233], // Sky cyan
    [202, 138, 4],  // Ochre
    [100, 116, 139], // Slate
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum ChartKind {
    #[default]
    Line,
    Scatter,
    Bar,
    Area,
    Histogram,
}

impl ChartKind {
    pub const ALL: &'static [ChartKind] = &[
        ChartKind::Line,
        ChartKind::Scatter,
        ChartKind::Bar,
        ChartKind::Area,
        ChartKind::Histogram,
    ];

    pub fn label_tr(self) -> &'static str {
        match self {
            ChartKind::Line => "Çizgi (Line)",
            ChartKind::Scatter => "Saçılım (XY Scatter)",
            ChartKind::Bar => "Sütun (Bar)",
            ChartKind::Area => "Alan (Area)",
            ChartKind::Histogram => "Histogram",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum TrendlineKind {
    #[default]
    None,
    Linear,
    Polynomial2,
    Polynomial3,
    MovingAverage,
}

impl TrendlineKind {
    pub const ALL: &'static [TrendlineKind] = &[
        TrendlineKind::None,
        TrendlineKind::Linear,
        TrendlineKind::Polynomial2,
        TrendlineKind::Polynomial3,
        TrendlineKind::MovingAverage,
    ];

    pub fn label_tr(self) -> &'static str {
        match self {
            TrendlineKind::None => "Yok",
            TrendlineKind::Linear => "Doğrusal (y = mx + b)",
            TrendlineKind::Polynomial2 => "Polinom (2. Derece)",
            TrendlineKind::Polynomial3 => "Polinom (3. Derece)",
            TrendlineKind::MovingAverage => "Hareketli Ort. (3)",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChartSeriesSpec {
    pub name: String,
    /// A1 range for Y values (e.g. `"C2:C13"`).
    pub y_range: String,
    pub color: [u8; 3],
    #[serde(default = "default_true")]
    pub visible: bool,
}

fn default_true() -> bool {
    true
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChartSpec {
    pub title: String,
    pub sheet_name: String,
    pub kind: ChartKind,
    /// Optional A1 range for X values (`"A2:A13"`). If empty, uses 1..N index.
    pub x_range: String,
    pub series: Vec<ChartSeriesSpec>,
    #[serde(default)]
    pub x_label: String,
    #[serde(default)]
    pub y_label: String,
    #[serde(default = "default_true")]
    pub show_grid: bool,
    #[serde(default = "default_true")]
    pub show_legend: bool,
    #[serde(default = "default_true")]
    pub show_markers: bool,
    #[serde(default)]
    pub log_x: bool,
    #[serde(default)]
    pub log_y: bool,
    #[serde(default)]
    pub trendline: TrendlineKind,
    #[serde(default = "default_bins")]
    pub histogram_bins: usize,
}

fn default_bins() -> usize {
    10
}

impl ChartSpec {
    /// Create a live chart bound to column indices on a sheet.
    pub fn from_columns(
        title: impl Into<String>,
        sheet_name: impl Into<String>,
        x_col: usize,
        y_cols: &[usize],
        row_start: usize,
        row_end: usize,
    ) -> Self {
        let r1 = row_start + 1;
        let r2 = row_end + 1;
        let x_letter = col_to_letters(x_col);
        let x_range = format!("{x_letter}{r1}:{x_letter}{r2}");
        let series = y_cols
            .iter()
            .enumerate()
            .map(|(idx, &yc)| {
                let yl = col_to_letters(yc);
                ChartSeriesSpec {
                    name: format!("Seri {}", idx + 1),
                    y_range: format!("{yl}{r1}:{yl}{r2}"),
                    color: CHART_PALETTE[idx % CHART_PALETTE.len()],
                    visible: true,
                }
            })
            .collect();
        Self {
            title: title.into(),
            sheet_name: sheet_name.into(),
            kind: ChartKind::Line,
            x_range,
            series,
            x_label: String::new(),
            y_label: String::new(),
            show_grid: true,
            show_legend: true,
            show_markers: true,
            log_x: false,
            log_y: false,
            trendline: TrendlineKind::None,
            histogram_bins: 10,
        }
    }

    /// Create a chart directly from a rectangular user selection on the active sheet.
    /// First column becomes X (or category labels), remaining columns become Y series.
    /// If only 1 column is selected, plots index vs Y (or Histogram).
    pub fn from_selection(workbook: &Workbook, selection: CellRange) -> Result<Self, String> {
        let sheet = workbook.active();
        let r = selection.normalized();
        if r.row_count() < 2 {
            return Err("Grafik için en az 2 satır seçin.".into());
        }
        // Detect if top row of selection is text headers
        let first_row_is_header = (r.start.col..=r.end.col)
            .any(|c| matches!(sheet.get_value(r.start.row, c), CellValue::Text(_)));
        let data_start = if first_row_is_header {
            r.start.row + 1
        } else {
            r.start.row
        };
        if data_start > r.end.row {
            return Err("Seçimde sayısal veri satırı bulunamadı.".into());
        }

        let r1 = data_start + 1;
        let r2 = r.end.row + 1;

        if r.col_count() == 1 {
            let yc = r.start.col;
            let yl = col_to_letters(yc);
            let name = sheet.column_header_label(yc);
            return Ok(Self {
                title: format!("{name} Grafiği"),
                sheet_name: sheet.name.clone(),
                kind: ChartKind::Line,
                x_range: String::new(),
                series: vec![ChartSeriesSpec {
                    name: name.clone(),
                    y_range: format!("{yl}{r1}:{yl}{r2}"),
                    color: CHART_PALETTE[0],
                    visible: true,
                }],
                x_label: "Satır #".into(),
                y_label: name,
                show_grid: true,
                show_legend: true,
                show_markers: true,
                log_x: false,
                log_y: false,
                trendline: TrendlineKind::None,
                histogram_bins: 10,
            });
        }

        let x_col = r.start.col;
        let xl = col_to_letters(x_col);
        let x_label = if first_row_is_header {
            let h = sheet.get_display(r.start.row, x_col);
            if h.trim().is_empty() {
                sheet.column_header_label(x_col)
            } else {
                h
            }
        } else {
            sheet.column_header_label(x_col)
        };

        let mut series = Vec::new();
        for (idx, yc) in ((r.start.col + 1)..=r.end.col).enumerate() {
            let yl = col_to_letters(yc);
            let sname = if first_row_is_header {
                let h = sheet.get_display(r.start.row, yc);
                if h.trim().is_empty() {
                    sheet.column_header_label(yc)
                } else {
                    h
                }
            } else {
                sheet.column_header_label(yc)
            };
            series.push(ChartSeriesSpec {
                name: sname,
                y_range: format!("{yl}{r1}:{yl}{r2}"),
                color: CHART_PALETTE[idx % CHART_PALETTE.len()],
                visible: true,
            });
        }
        let y_label = if series.len() == 1 {
            series[0].name.clone()
        } else {
            "Değerler".into()
        };
        let title = if series.len() == 1 {
            format!("{} vs {}", series[0].name, x_label)
        } else {
            format!("{} — Çoklu Seri", sheet.name)
        };

        Ok(Self {
            title,
            sheet_name: sheet.name.clone(),
            kind: ChartKind::Line,
            x_range: format!("{xl}{r1}:{xl}{r2}"),
            series,
            x_label,
            y_label,
            show_grid: true,
            show_legend: true,
            show_markers: true,
            log_x: false,
            log_y: false,
            trendline: TrendlineKind::None,
            histogram_bins: 10,
        })
    }
}

#[derive(Debug, Clone)]
pub struct TrendlineResult {
    pub equation: String,
    pub r_squared: Option<f64>,
    pub curve_points: Vec<(f64, f64)>,
}

#[derive(Debug, Clone)]
pub struct EvaluatedSeries {
    pub name: String,
    pub color: [u8; 3],
    pub points: Vec<(f64, f64)>,
    pub categories: Vec<String>,
    pub trendline: Option<TrendlineResult>,
}

#[derive(Debug, Clone)]
pub struct EvaluatedChart {
    pub title: String,
    pub x_label: String,
    pub y_label: String,
    pub series: Vec<EvaluatedSeries>,
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
    pub categorical_x: bool,
    pub categories: Vec<String>,
}

/// Evaluate a `ChartSpec` against the current workbook cell values.
pub fn evaluate_chart(wb: &Workbook, spec: &ChartSpec) -> Result<EvaluatedChart, String> {
    let sheet = wb
        .sheet_by_name(&spec.sheet_name)
        .unwrap_or_else(|| wb.active());

    let x_cells: Vec<CellValue> = if spec.x_range.trim().is_empty() {
        Vec::new()
    } else {
        let range = parse_a1_range(&spec.x_range)
            .ok_or_else(|| format!("Geçersiz X aralığı: {}", spec.x_range))?;
        range
            .iter()
            .map(|c| sheet.get_value(c.row, c.col))
            .collect()
    };

    let mut x_label = spec.x_label.clone();
    if x_label.is_empty() {
        if let Some(xr) = parse_a1_range(&spec.x_range) {
            x_label = sheet.column_header_label(xr.start.col);
        } else {
            x_label = "İndeks".into();
        }
    }

    let numeric_x_count = x_cells.iter().filter(|v| v.as_number().is_some()).count();
    let categorical_x = !x_cells.is_empty() && numeric_x_count * 2 < x_cells.len();
    let categories: Vec<String> = if categorical_x {
        x_cells
            .iter()
            .map(|v| v.format_display(crate::cell::NumberFormat::Auto))
            .collect()
    } else {
        Vec::new()
    };

    let mut eval_series = Vec::new();
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_min = f64::INFINITY;
    let mut y_max = f64::NEG_INFINITY;

    for s in &spec.series {
        if !s.visible {
            continue;
        }
        let Some(yr) = parse_a1_range(&s.y_range) else {
            continue;
        };
        let y_vals: Vec<CellValue> = yr
            .iter()
            .map(|c| sheet.get_value(c.row, c.col))
            .collect();

        let resolved_name = if s.name.starts_with("Seri ") {
            let hdr = sheet.column_header_label(yr.start.col);
            if !hdr.is_empty() {
                hdr
            } else {
                s.name.clone()
            }
        } else {
            s.name.clone()
        };

        if spec.kind == ChartKind::Histogram {
            let raw_nums: Vec<f64> = y_vals.iter().filter_map(CellValue::as_number).collect();
            if raw_nums.is_empty() {
                continue;
            }
            let bins = compute_histogram(&raw_nums, spec.histogram_bins.clamp(3, 60));
            let mut pts = Vec::new();
            let mut bin_labels = Vec::new();
            for (center, count, label) in bins {
                pts.push((center, count as f64));
                bin_labels.push(label);
                x_min = x_min.min(center);
                x_max = x_max.max(center);
                y_min = y_min.min(0.0);
                y_max = y_max.max(count as f64);
            }
            eval_series.push(EvaluatedSeries {
                name: resolved_name,
                color: s.color,
                points: pts,
                categories: bin_labels,
                trendline: None,
            });
            continue;
        }

        let mut pts = Vec::new();
        for (i, yv) in y_vals.iter().enumerate() {
            let Some(y) = yv.as_number() else {
                continue;
            };
            let x = if x_cells.is_empty() || categorical_x {
                (i + 1) as f64
            } else if let Some(xv) = x_cells.get(i).and_then(CellValue::as_number) {
                xv
            } else {
                continue;
            };
            if spec.log_x && x <= 0.0 {
                continue;
            }
            if spec.log_y && y <= 0.0 {
                continue;
            }
            x_min = x_min.min(x);
            x_max = x_max.max(x);
            y_min = y_min.min(y);
            y_max = y_max.max(y);
            pts.push((x, y));
        }

        let trendline = compute_trendline(&pts, spec.trendline);
        eval_series.push(EvaluatedSeries {
            name: resolved_name,
            color: s.color,
            points: pts,
            categories: categories.clone(),
            trendline,
        });
    }

    if eval_series.iter().all(|s| s.points.is_empty()) {
        return Err("Grafik aralığında geçerli sayısal veri bulunamadı.".into());
    }

    if (x_max - x_min).abs() < 1e-12 {
        x_min -= 1.0;
        x_max += 1.0;
    }
    if (y_max - y_min).abs() < 1e-12 {
        y_min -= 1.0;
        y_max += 1.0;
    }
    if spec.kind == ChartKind::Bar || spec.kind == ChartKind::Histogram {
        y_min = y_min.min(0.0);
    }

    let y_label = if !spec.y_label.is_empty() {
        spec.y_label.clone()
    } else if eval_series.len() == 1 {
        eval_series[0].name.clone()
    } else {
        "Değerler".into()
    };

    Ok(EvaluatedChart {
        title: spec.title.clone(),
        x_label,
        y_label,
        series: eval_series,
        x_min,
        x_max,
        y_min,
        y_max,
        categorical_x,
        categories,
    })
}

fn compute_histogram(values: &[f64], bin_count: usize) -> Vec<(f64, usize, String)> {
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let span = (max - min).max(1e-9);
    let width = span / bin_count as f64;
    let mut counts = vec![0usize; bin_count];
    for &v in values {
        let mut idx = ((v - min) / width).floor() as usize;
        if idx >= bin_count {
            idx = bin_count - 1;
        }
        counts[idx] += 1;
    }
    counts
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let lo = min + i as f64 * width;
            let hi = lo + width;
            let center = 0.5 * (lo + hi);
            (center, c, format!("{lo:.2}–{hi:.2}"))
        })
        .collect()
}

pub fn compute_trendline(points: &[(f64, f64)], kind: TrendlineKind) -> Option<TrendlineResult> {
    if kind == TrendlineKind::None || points.len() < 2 {
        return None;
    }
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let x0 = sorted.first()?.0;
    let x1 = sorted.last()?.0;

    match kind {
        TrendlineKind::None => None,
        TrendlineKind::MovingAverage => {
            let w = 3usize;
            if sorted.len() < w {
                return None;
            }
            let mut curve = Vec::new();
            for i in (w - 1)..sorted.len() {
                let avg_y = sorted[(i + 1 - w)..=i].iter().map(|p| p.1).sum::<f64>() / w as f64;
                curve.push((sorted[i].0, avg_y));
            }
            Some(TrendlineResult {
                equation: "Hareketli Ort. (w=3)".into(),
                r_squared: None,
                curve_points: curve,
            })
        }
        TrendlineKind::Linear => fit_polynomial(&sorted, 1, x0, x1),
        TrendlineKind::Polynomial2 => fit_polynomial(&sorted, 2, x0, x1),
        TrendlineKind::Polynomial3 => fit_polynomial(&sorted, 3, x0, x1),
    }
}

fn fit_polynomial(points: &[(f64, f64)], degree: usize, x0: f64, x1: f64) -> Option<TrendlineResult> {
    let m = degree + 1;
    if points.len() < m {
        return None;
    }
    // Build normal equations A * c = b
    let mut a = vec![vec![0.0; m]; m];
    let mut b = vec![0.0; m];
    for &(x, y) in points {
        let mut xp = vec![1.0; 2 * degree + 1];
        for p in 1..xp.len() {
            xp[p] = xp[p - 1] * x;
        }
        for i in 0..m {
            b[i] += y * xp[i];
            for j in 0..m {
                a[i][j] += xp[i + j];
            }
        }
    }
    let coeffs = solve_linear_system(a, b)?;

    let eval_poly = |x: f64| -> f64 {
        let mut acc = 0.0;
        let mut xp = 1.0;
        for &c in &coeffs {
            acc += c * xp;
            xp *= x;
        }
        acc
    };

    let y_mean = points.iter().map(|p| p.1).sum::<f64>() / points.len() as f64;
    let ss_tot: f64 = points.iter().map(|p| (p.1 - y_mean).powi(2)).sum();
    let ss_res: f64 = points.iter().map(|p| (p.1 - eval_poly(p.0)).powi(2)).sum();
    let r2 = if ss_tot > 1e-18 {
        Some((1.0 - ss_res / ss_tot).clamp(0.0, 1.0))
    } else {
        None
    };

    let samples = 80usize;
    let curve: Vec<(f64, f64)> = (0..=samples)
        .map(|i| {
            let x = x0 + (x1 - x0) * (i as f64 / samples as f64);
            (x, eval_poly(x))
        })
        .collect();

    let equation = match degree {
        1 => format!("y = {:.4}x {:+.4}", coeffs[1], coeffs[0]),
        2 => format!("y = {:.4}x² {:+.4}x {:+.4}", coeffs[2], coeffs[1], coeffs[0]),
        3 => format!(
            "y = {:.3}x³ {:+.3}x² {:+.3}x {:+.3}",
            coeffs[3], coeffs[2], coeffs[1], coeffs[0]
        ),
        _ => "Polinom".into(),
    };

    Some(TrendlineResult {
        equation,
        r_squared: r2,
        curve_points: curve,
    })
}

fn solve_linear_system(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for i in 0..n {
        let mut pivot = i;
        for r in (i + 1)..n {
            if a[r][i].abs() > a[pivot][i].abs() {
                pivot = r;
            }
        }
        if a[pivot][i].abs() < 1e-15 {
            return None;
        }
        a.swap(i, pivot);
        b.swap(i, pivot);
        let div = a[i][i];
        for j in i..n {
            a[i][j] /= div;
        }
        b[i] /= div;
        for r in 0..n {
            if r == i {
                continue;
            }
            let factor = a[r][i];
            for j in i..n {
                a[r][j] -= factor * a[i][j];
            }
            b[r] -= factor * b[i];
        }
    }
    Some(b)
}

/// Export an evaluated chart as crisp standalone publication-quality SVG.
pub fn render_chart_svg(chart: &EvaluatedChart, spec: &ChartSpec, width: f64, height: f64) -> String {
    let pad_l = 64.0;
    let pad_r = 24.0;
    let pad_t = 40.0;
    let pad_b = 50.0;
    let pw = (width - pad_l - pad_r).max(80.0);
    let ph = (height - pad_t - pad_b).max(60.0);

    let x_span = (chart.x_max - chart.x_min).max(1e-9);
    let y_span = (chart.y_max - chart.y_min).max(1e-9);
    let map_x = |x: f64| pad_l + ((x - chart.x_min) / x_span) * pw;
    let map_y = |y: f64| pad_t + (1.0 - (y - chart.y_min) / y_span) * ph;

    let mut svg = String::new();
    svg.push_str(&format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">"#
    ));
    svg.push_str(&format!(
        r##"<rect width="{width}" height="{height}" fill="#FAF8F4"/>"##
    ));
    svg.push_str(&format!(
        r##"<rect x="{pad_l}" y="{pad_t}" width="{pw}" height="{ph}" fill="#FFFFFF" stroke="#B8B2A8" stroke-width="1"/>"##
    ));

    // Grid lines
    if spec.show_grid {
        for i in 1..5 {
            let gx = pad_l + pw * (i as f64 / 5.0);
            let gy = pad_t + ph * (i as f64 / 5.0);
            svg.push_str(&format!(
                r##"<line x1="{gx:.1}" y1="{pad_t}" x2="{gx:.1}" y2="{:.1}" stroke="#E5E1D8" stroke-width="1"/>"##,
                pad_t + ph
            ));
            svg.push_str(&format!(
                r##"<line x1="{pad_l}" y1="{gy:.1}" x2="{:.1}" y2="{gy:.1}" stroke="#E5E1D8" stroke-width="1"/>"##,
                pad_l + pw
            ));
        }
    }

    // Series
    for (si, s) in chart.series.iter().enumerate() {
        let col = format!("rgb({},{},{})", s.color[0], s.color[1], s.color[2]);
        match spec.kind {
            ChartKind::Bar | ChartKind::Histogram => {
                let n = s.points.len().max(1);
                let total_s = chart.series.len().max(1);
                let bar_w = (pw / n as f64) * 0.72 / total_s as f64;
                let base_y = map_y(0.0).clamp(pad_t, pad_t + ph);
                for (pi, &(_, y)) in s.points.iter().enumerate() {
                    let cx = pad_l + (pi as f64 + 0.5) * (pw / n as f64);
                    let x = cx - 0.5 * bar_w * total_s as f64 + si as f64 * bar_w;
                    let py = map_y(y);
                    let top = py.min(base_y);
                    let h = (base_y - py).abs();
                    svg.push_str(&format!(
                        r#"<rect x="{x:.1}" y="{top:.1}" width="{bar_w:.1}" height="{h:.1}" fill="{col}" fill-opacity="0.85"/>"#
                    ));
                }
            }
            ChartKind::Scatter => {
                for &(x, y) in &s.points {
                    svg.push_str(&format!(
                        r##"<circle cx="{:.1}" cy="{:.1}" r="4" fill="{col}" stroke="#FFFFFF" stroke-width="1"/>"##,
                        map_x(x),
                        map_y(y)
                    ));
                }
            }
            ChartKind::Line | ChartKind::Area => {
                let pts_str: String = s
                    .points
                    .iter()
                    .map(|&(x, y)| format!("{:.1},{:.1}", map_x(x), map_y(y)))
                    .collect::<Vec<_>>()
                    .join(" ");
                if spec.kind == ChartKind::Area && s.points.len() >= 2 {
                    let first_x = map_x(s.points[0].0);
                    let last_x = map_x(s.points.last().unwrap().0);
                    let base_y = pad_t + ph;
                    svg.push_str(&format!(
                        r#"<polygon points="{first_x:.1},{base_y:.1} {pts_str} {last_x:.1},{base_y:.1}" fill="{col}" fill-opacity="0.18"/>"#
                    ));
                }
                svg.push_str(&format!(
                    r#"<polyline points="{pts_str}" fill="none" stroke="{col}" stroke-width="2.2"/>"#
                ));
                if spec.show_markers {
                    for &(x, y) in &s.points {
                        svg.push_str(&format!(
                            r#"<circle cx="{:.1}" cy="{:.1}" r="3.2" fill="{col}"/>"#,
                            map_x(x),
                            map_y(y)
                        ));
                    }
                }
            }
        }
        if let Some(tl) = &s.trendline {
            let pts_str: String = tl
                .curve_points
                .iter()
                .map(|&(x, y)| format!("{:.1},{:.1}", map_x(x), map_y(y)))
                .collect::<Vec<_>>()
                .join(" ");
            svg.push_str(&format!(
                r#"<polyline points="{pts_str}" fill="none" stroke="{col}" stroke-width="1.5" stroke-dasharray="6,4"/>"#
            ));
        }
    }

    // Title & labels
    svg.push_str(&format!(
        r##"<text x="{:.1}" y="24" text-anchor="middle" font-family="Segoe UI, sans-serif" font-size="14" font-weight="600" fill="#292524">{}</text>"##,
        width * 0.5,
        escape_xml(&chart.title)
    ));
    svg.push_str(&format!(
        r##"<text x="{:.1}" y="{:.1}" text-anchor="middle" font-family="Segoe UI, sans-serif" font-size="12" fill="#57534E">{}</text>"##,
        pad_l + pw * 0.5,
        height - 12.0,
        escape_xml(&chart.x_label)
    ));
    svg.push_str(&format!(
        r##"<text x="16" y="{:.1}" text-anchor="middle" transform="rotate(-90 16 {:.1})" font-family="Segoe UI, sans-serif" font-size="12" fill="#57534E">{}</text>"##,
        pad_t + ph * 0.5,
        pad_t + ph * 0.5,
        escape_xml(&chart.y_label)
    ));

    svg.push_str("</svg>");
    svg
}

fn escape_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
