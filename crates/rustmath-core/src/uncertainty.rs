//! Propagation of measurement uncertainty through a formula, with units, and sensitivities.
use std::collections::HashMap;

use crate::build::free_vars;
use crate::cas::{Expr, differentiate, eval};
use crate::units::{Quantity, eval_quantity, parse_unit, to_si};

/// `value ± deviation` in SI units.
#[derive(Debug, Clone)]
pub struct Measured {
    pub value: Quantity,
    pub deviation: f64,
}

impl Measured {
    /// `5.0±0.1 [mm]`, `100±2% [N]`, `20 [mm]`.
    pub fn parse(text: &str) -> Result<Self, String> {
        let text = text.replace("\\pm", "±").replace("+-", "±").replace("+/-", "±").replace(',', ".");
        let split = |s: &str| -> (String, String) {
            let s = s.trim();
            let end = s
                .char_indices()
                .find(|&(i, c)| {
                    let exponent = matches!(c, 'e' | 'E') && s[i + 1..].starts_with(|d: char| d.is_ascii_digit() || d == '-' || d == '+');
                    !(c.is_ascii_digit() || c == '.' || exponent || (matches!(c, '-' | '+') && (i == 0 || s[..i].ends_with(['e', 'E']))))
                })
                .map_or(s.len(), |(i, _)| i);
            (s[..end].to_string(), s[end..].trim().to_string())
        };
        let boxed = |s: &str| -> Result<String, String> {
            match s.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
                Some(unit) => Ok(unit.trim().to_string()),
                None if s.is_empty() => Ok(String::new()),
                None => Err(format!("Birimi kutuya yazın: 5 [{s}]")),
            }
        };
        let read = |s: &str| s.parse::<f64>().map_err(|_| format!("'{s}' sayı değil"));
        let (first, second) = text.split_once('±').map_or((text.as_str(), None), |(a, b)| (a, Some(b)));
        let (number, unit) = split(first);
        let mut unit = boxed(&unit)?;
        let value = read(&number)?;
        let mut deviation = 0.0;
        if let Some(second) = second {
            let (number, mut rest) = split(second);
            deviation = read(&number)?.abs();
            if let Some(after) = rest.strip_prefix('%') {
                deviation *= value.abs() / 100.0;
                rest = after.trim().to_string();
            }
            let rest = boxed(&rest)?;
            if unit.is_empty() {
                unit = rest;
            } else if !rest.is_empty() && rest != unit {
                let (a, b) = (parse_unit(&rest)?, parse_unit(&unit)?);
                if a.dimension != b.dimension {
                    return Err("Değer ile belirsizliğin birimleri uyuşmuyor".into());
                }
                deviation *= a.to_si / b.to_si;
            }
        }
        if unit.is_empty() {
            return Ok(Self { value: Quantity::dimensionless(value), deviation });
        }
        let scale = parse_unit(&unit)?.to_si;
        Ok(Self { value: Quantity::with_unit(value, &unit)?, deviation: deviation * scale })
    }
}

#[derive(Debug, Clone)]
pub struct Propagated {
    pub value: Quantity,
    /// Combined standard uncertainty in SI units.
    pub deviation: f64,
    /// Share of each input in the variance, largest first (without correlations).
    pub shares: Vec<(String, f64)>,
    /// The linear estimate misses the change over ±u by more than 10 %.
    pub nonlinear: bool,
}

/// First-order propagation; `correlations` holds `(a, b, r)`.
pub fn propagate(f: &Expr, inputs: &HashMap<String, Measured>, correlations: &[(String, String, f64)]) -> Result<Propagated, String> {
    let quantities: HashMap<String, Quantity> = inputs.iter().map(|(k, m)| (k.clone(), m.value.clone())).collect();
    let value = eval_quantity(f, &quantities)?;
    let point: HashMap<String, f64> = quantities.iter().map(|(k, q)| (k.clone(), q.si_value)).collect();
    let f = &to_si(f)?;
    if let Some(name) = free_vars(f).into_iter().find(|k| !point.contains_key(k)) {
        return Err(format!("'{name}' için değer verilmedi"));
    }
    let mut parts: Vec<(String, f64)> = Vec::new();
    let mut nonlinear = false;
    for (name, m) in inputs {
        if m.deviation == 0.0 || !free_vars(f).contains(name) {
            continue;
        }
        let slope = eval(&differentiate(f, name)?, &point).map_err(|e| format!("'{name}' için duyarlılık hesaplanamadı: {e}"))?;
        let at = |x: f64| {
            let mut p = point.clone();
            p.insert(name.clone(), x);
            eval(f, &p).ok()
        };
        let (up, down) = (at(m.value.si_value + m.deviation), at(m.value.si_value - m.deviation));
        let linear = slope * m.deviation;
        nonlinear |= match (up, down) {
            (Some(a), Some(b)) => {
                let off = |change: f64| (change - linear).abs() > 0.1 * linear.abs().max(1e-12 * value.si_value.abs());
                off(a - value.si_value) || off(value.si_value - b)
            }
            _ => true,
        };
        parts.push((name.clone(), linear));
    }
    let mut variance: f64 = parts.iter().map(|p| p.1 * p.1).sum();
    let plain = variance;
    validate_correlations(inputs, correlations)?;
    for (a, b, r) in correlations {
        let find = |k: &String| parts.iter().find(|p| p.0 == *k).map_or(0.0, |p| p.1);
        variance += 2.0 * r * find(a) * find(b);
    }
    if variance < -1e-12 * plain {
        return Err("Korelasyonlar birbiriyle tutarsız".into());
    }
    let mut shares: Vec<(String, f64)> = parts.into_iter().map(|(k, u)| (k, if plain > 0.0 { u * u / plain } else { 0.0 })).collect();
    shares.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    Ok(Propagated { value, deviation: variance.max(0.0).sqrt(), shares, nonlinear })
}

// Unspecified pairs are independent. Check the matrix, not only the
// variance in the particular direction selected by the current formula.
fn validate_correlations(inputs: &HashMap<String, Measured>, pairs: &[(String, String, f64)]) -> Result<(), String> {
    use std::collections::BTreeMap;
    let mut rows: BTreeMap<&str, BTreeMap<&str, f64>> = BTreeMap::new();
    for (a, b, r) in pairs {
        if !inputs.contains_key(a) || !inputs.contains_key(b) {
            return Err(format!("Korelasyon için bilinmeyen girdi: {a}, {b}"));
        }
        if a == b || !(-1.0..=1.0).contains(r) {
            return Err("Korelasyon iki farklı girdi arasında ve −1 ile 1 aralığında olmalı".into());
        }
        if rows.entry(a).or_default().insert(b, *r).is_some() {
            return Err(format!("Korelasyon çifti tekrarlandı: {a}, {b}"));
        }
        rows.entry(b).or_default().insert(a, *r);
    }
    for (&name, row) in &mut rows {
        row.insert(name, 1.0);
    }
    // Diagonal-pivoted Schur complements also permit perfect correlations.
    let tol = 64.0 * f64::EPSILON * rows.len() as f64;
    while let Some(&pivot) = rows.keys().max_by(|&&i, &&j| rows[i][i].total_cmp(&rows[j][j])) {
        let mut row = rows.remove(pivot).unwrap();
        let d = row.remove(pivot).unwrap();
        if d <= tol && (d < -tol || row.values().any(|x| x.abs() > tol)) {
            return Err("Korelasyon matrisi pozitif yarı tanımlı olmalı".into());
        }
        for (&i, &a) in &row {
            let remaining = rows.get_mut(i).unwrap();
            remaining.remove(pivot);
            if d > tol && a != 0.0 {
                for (&j, &b) in &row {
                    *remaining.entry(j).or_default() -= a * b / d;
                }
            }
        }
    }
    Ok(())
}

/// `(name, ∂f/∂x, (x/f) ∂f/∂x)`, largest relative effect first.
pub fn sensitivity(f: &Expr, point: &HashMap<String, f64>) -> Result<Vec<(String, f64, Option<f64>)>, String> {
    let base = eval(f, point)?;
    let mut out = Vec::new();
    for name in free_vars(f) {
        let x = *point.get(&name).ok_or_else(|| format!("'{name}' için değer verilmedi"))?;
        let slope = eval(&differentiate(f, &name)?, point)?;
        let relative = if base == 0.0 { None } else { Some(slope * x / base) };
        out.push((name, slope, relative));
    }
    out.sort_by(|a, b| {
        let size = |r: &(String, f64, Option<f64>)| r.2.unwrap_or(r.1).abs();
        size(b).total_cmp(&size(a))
    });
    Ok(out)
}

/// `(12.34 ± 0.05)`: the uncertainty with two significant digits, the value to the same place.
pub fn rounded(value: f64, deviation: f64) -> String {
    if deviation <= 0.0 || !deviation.is_finite() {
        return crate::tools::show(value);
    }
    let place = 1 - deviation.log10().floor() as i32;
    let scientific = value != 0.0 && !(1e-4..1e7).contains(&value.abs());
    if scientific {
        let power = value.abs().log10().floor() as i32;
        let scale = 10f64.powi(power);
        let digits = (place + power).max(0) as usize;
        return format!("({:.digits$} ± {:.digits$})·10^{power}", value / scale, deviation / scale);
    }
    if place < 0 {
        let step = 10f64.powi(-place);
        return format!("{:.0} ± {:.0}", (value / step).round() * step, (deviation / step).round() * step);
    }
    let digits = place as usize;
    format!("{value:.digits$} ± {deviation:.digits$}")
}
