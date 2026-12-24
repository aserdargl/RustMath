use std::collections::HashMap;
use std::fmt;

use serde::{Deserialize, Serialize};

use crate::cas::Expr;

/// SI base dimension exponents: `[Mass (kg), Length (m), Time (s), Current (A), Temperature (K), Amount (mol), Luminosity (cd)]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub struct Dimension {
    pub mass: i32,
    pub length: i32,
    pub time: i32,
    pub current: i32,
    pub temperature: i32,
    pub amount: i32,
    pub luminosity: i32,
}

impl Dimension {
    pub const DIMENSIONLESS: Self = Self {
        mass: 0,
        length: 0,
        time: 0,
        current: 0,
        temperature: 0,
        amount: 0,
        luminosity: 0,
    };

    pub const MASS: Self = Self { mass: 1, ..Self::DIMENSIONLESS };
    pub const LENGTH: Self = Self { length: 1, ..Self::DIMENSIONLESS };
    pub const TIME: Self = Self { time: 1, ..Self::DIMENSIONLESS };
    pub const CURRENT: Self = Self { current: 1, ..Self::DIMENSIONLESS };
    pub const TEMPERATURE: Self = Self { temperature: 1, ..Self::DIMENSIONLESS };
    pub const AMOUNT: Self = Self { amount: 1, ..Self::DIMENSIONLESS };

    pub fn is_dimensionless(&self) -> bool {
        *self == Self::DIMENSIONLESS
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, rhs: Self) -> Self {
        Self {
            mass: self.mass + rhs.mass,
            length: self.length + rhs.length,
            time: self.time + rhs.time,
            current: self.current + rhs.current,
            temperature: self.temperature + rhs.temperature,
            amount: self.amount + rhs.amount,
            luminosity: self.luminosity + rhs.luminosity,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn div(self, rhs: Self) -> Self {
        Self {
            mass: self.mass - rhs.mass,
            length: self.length - rhs.length,
            time: self.time - rhs.time,
            current: self.current - rhs.current,
            temperature: self.temperature - rhs.temperature,
            amount: self.amount - rhs.amount,
            luminosity: self.luminosity - rhs.luminosity,
        }
    }

    pub fn pow(self, exp: i32) -> Self {
        Self {
            mass: self.mass * exp,
            length: self.length * exp,
            time: self.time * exp,
            current: self.current * exp,
            temperature: self.temperature * exp,
            amount: self.amount * exp,
            luminosity: self.luminosity * exp,
        }
    }

    /// Friendly SI derived unit symbol (e.g., `N`, `Pa`, `J`, `W`, `m/s`, `N·m`).
    pub fn canonical_si_symbol(&self) -> String {
        if self.is_dimensionless() {
            return String::new();
        }
        // Check well-known named derived SI units first
        match (self.mass, self.length, self.time, self.current, self.temperature, self.amount, self.luminosity) {
            (1, 1, -2, 0, 0, 0, 0) => return "N".into(),
            (1, -1, -2, 0, 0, 0, 0) => return "Pa".into(),
            (1, 2, -2, 0, 0, 0, 0) => return "J".into(),
            (1, 2, -3, 0, 0, 0, 0) => return "W".into(),
            (0, 0, -1, 0, 0, 0, 0) => return "Hz".into(),
            (1, 2, -3, -1, 0, 0, 0) => return "V".into(),
            (1, 2, -3, -2, 0, 0, 0) => return "Ω".into(),
            (0, 0, 1, 1, 0, 0, 0) => return "C".into(),
            (0, 1, -1, 0, 0, 0, 0) => return "m/s".into(),
            (0, 1, -2, 0, 0, 0, 0) => return "m/s²".into(),
            (1, -3, 0, 0, 0, 0, 0) => return "kg/m³".into(),
            _ => {}
        }

        let bases = [
            ("kg", self.mass),
            ("m", self.length),
            ("s", self.time),
            ("A", self.current),
            ("K", self.temperature),
            ("mol", self.amount),
            ("cd", self.luminosity),
        ];
        let mut num = Vec::new();
        let mut den = Vec::new();
        for (sym, exp) in bases {
            if exp > 0 {
                num.push(if exp == 1 { sym.to_string() } else { format!("{}^{}", sym, exp) });
            } else if exp < 0 {
                let p = -exp;
                den.push(if p == 1 { sym.to_string() } else { format!("{}^{}", sym, p) });
            }
        }
        match (num.is_empty(), den.is_empty()) {
            (false, true) => num.join("·"),
            (true, false) => format!("1/{}", den.join("·")),
            (false, false) => format!("{}/{}", num.join("·"), den.join("·")),
            (true, true) => String::new(),
        }
    }
}

/// Physical unit definition relative to SI base units (`value_si = value * to_si + offset_si`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UnitDef {
    pub symbol: String,
    pub dimension: Dimension,
    pub to_si: f64,
    pub offset_si: f64,
}

/// Physical quantity stored internally in canonical SI value + dimension.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Quantity {
    pub si_value: f64,
    pub dimension: Dimension,
    pub display_unit: Option<String>,
}

impl Quantity {
    pub fn dimensionless(v: f64) -> Self {
        Self {
            si_value: v,
            dimension: Dimension::DIMENSIONLESS,
            display_unit: None,
        }
    }

    pub fn with_unit(value: f64, unit_str: &str) -> Result<Self, String> {
        let u = parse_unit(unit_str)?;
        Ok(Self {
            si_value: value * u.to_si + u.offset_si,
            dimension: u.dimension,
            display_unit: Some(unit_str.trim().to_string()),
        })
    }

    /// Convert this quantity to a target engineering unit (e.g. `"MPa"`, `"km/h"`, `"kJ"`).
    pub fn convert_to(&self, target_unit: &str) -> Result<f64, String> {
        let u = parse_unit(target_unit)?;
        if u.dimension != self.dimension {
            return Err(format!(
                "Boyut uyumsuzluğu: '{}' birimi '{}' birimine dönüştürülemez",
                self.dimension.canonical_si_symbol(),
                target_unit
            ));
        }
        Ok((self.si_value - u.offset_si) / u.to_si)
    }

    /// A reading on a scale whose zero is not 0 K, such as `20 degC`.
    fn is_temperature_point(&self) -> bool {
        self.display_unit
            .as_deref()
            .and_then(|unit| lookup_atomic_unit(unit.trim()))
            .is_some_and(|unit| unit.offset_si != 0.0)
    }

    pub fn add(&self, rhs: &Self) -> Result<Self, String> {
        if self.dimension != rhs.dimension {
            return Err(format!(
                "Boyut uyumsuzluğu: '{}' ile '{}' toplanamaz",
                self.dimension.canonical_si_symbol(),
                rhs.dimension.canonical_si_symbol()
            ));
        }
        if self.is_temperature_point() && rhs.is_temperature_point() {
            return Err("İki sıcaklık noktası toplanamaz; sıcaklık farkını K ile yazın (örn. 20 degC + 5 K)".into());
        }
        Ok(Self {
            si_value: self.si_value + rhs.si_value,
            dimension: self.dimension,
            display_unit: None,
        })
    }

    pub fn sub(&self, rhs: &Self) -> Result<Self, String> {
        if self.dimension != rhs.dimension {
            return Err(format!(
                "Boyut uyumsuzluğu: '{}' ile '{}' çıkarılamaz",
                self.dimension.canonical_si_symbol(),
                rhs.dimension.canonical_si_symbol()
            ));
        }
        Ok(Self {
            si_value: self.si_value - rhs.si_value,
            dimension: self.dimension,
            display_unit: None,
        })
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        Self {
            si_value: self.si_value * rhs.si_value,
            dimension: self.dimension.mul(rhs.dimension),
            display_unit: None,
        }
    }

    pub fn div(&self, rhs: &Self) -> Result<Self, String> {
        if rhs.si_value == 0.0 {
            return Err("Sıfıra bölme hatası".into());
        }
        Ok(Self {
            si_value: self.si_value / rhs.si_value,
            dimension: self.dimension.div(rhs.dimension),
            display_unit: None,
        })
    }

    pub fn pow(&self, exp: &Self) -> Result<Self, String> {
        if !exp.dimension.is_dimensionless() {
            return Err("Üs ifadesi boyutsuz olmalıdır".into());
        }
        let p = exp.si_value;
        if self.dimension.is_dimensionless() {
            let value = self.si_value.powf(p);
            return value
                .is_finite()
                .then(|| Self::dimensionless(value))
                .ok_or_else(|| "Gerçel kuvvet tanımsız veya taşma oluştu".into());
        }
        if (p - p.round()).abs() > 1e-9 {
            return Err("Birimli büyüklük yalnızca tam sayı kuvvete yükseltilebilir".into());
        }
        if p.abs() > 1000.0 {
            return Err("Birimli büyüklüğün üssü çok büyük (en fazla 1000)".into());
        }
        let pi = p.round() as i32;
        let si_value = self.si_value.powi(pi);
        if !si_value.is_finite() {
            return Err(if self.si_value == 0.0 { "Sıfıra bölme hatası" } else { "Sayısal taşma" }.into());
        }
        Ok(Self {
            si_value,
            dimension: self.dimension.pow(pi),
            display_unit: None,
        })
    }

    /// Format nicely in canonical SI (or requested display unit if set).
    pub fn format_pretty(&self) -> String {
        self.format_with_digits(None)
    }

    /// `format_pretty` with a number of significant digits; `None` is the automatic format.
    pub fn format_with_digits(&self, digits: Option<u32>) -> String {
        let fmt_qty = |v: f64| match digits {
            Some(_) => crate::evaluation_scope::format_digits(v, digits),
            None => fmt_qty(v),
        };
        if let Some(ref u) = self.display_unit
            && let Ok(v) = self.convert_to(u) {
                return format!("{} {}", fmt_qty(v), u);
            }
        let sym = self.dimension.canonical_si_symbol();
        if sym.is_empty() {
            fmt_qty(self.si_value)
        } else {
            format!("{} {}", fmt_qty(self.si_value), sym)
        }
    }
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.format_pretty())
    }
}

pub(crate) fn fmt_qty(v: f64) -> String {
    if !v.is_finite() {
        return format!("{}", v);
    }
    let size = v.abs();
    // Six decimals would print `1.6e-19` as 0.
    if size != 0.0 && !(1e-3..1e12).contains(&size) {
        if v.fract() == 0.0 && size < 1e15 {
            return format!("{v:.0}");
        }
        let text = format!("{v:.6e}");
        return match text.split_once('e') {
            Some((mantissa, exponent)) => format!(
                "{}e{exponent}",
                mantissa.trim_end_matches('0').trim_end_matches('.')
            ),
            None => text,
        };
    }
    if (v - v.round()).abs() < 1e-10 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Lookup an atomic engineering unit symbol (e.g. `m`, `mm`, `kg`, `N`, `MPa`, `kJ`, `kW`, `bar`, `psi`, `deg`).
pub fn lookup_atomic_unit(sym: &str) -> Option<UnitDef> {
    let force = Dimension { mass: 1, length: 1, time: -2, ..Dimension::DIMENSIONLESS };
    let pressure = Dimension { mass: 1, length: -1, time: -2, ..Dimension::DIMENSIONLESS };
    let energy = Dimension { mass: 1, length: 2, time: -2, ..Dimension::DIMENSIONLESS };
    let power = Dimension { mass: 1, length: 2, time: -3, ..Dimension::DIMENSIONLESS };
    let freq = Dimension { time: -1, ..Dimension::DIMENSIONLESS };
    let volt = Dimension { mass: 1, length: 2, time: -3, current: -1, ..Dimension::DIMENSIONLESS };
    let ohm = Dimension { mass: 1, length: 2, time: -3, current: -2, ..Dimension::DIMENSIONLESS };

    let (dim, scale, offset) = match sym {
        // Length
        "m" => (Dimension::LENGTH, 1.0, 0.0),
        "km" => (Dimension::LENGTH, 1e3, 0.0),
        "cm" => (Dimension::LENGTH, 1e-2, 0.0),
        "mm" => (Dimension::LENGTH, 1e-3, 0.0),
        "um" | "µm" => (Dimension::LENGTH, 1e-6, 0.0),
        "nm" => (Dimension::LENGTH, 1e-9, 0.0),
        "in" => (Dimension::LENGTH, 0.0254, 0.0),
        "ft" => (Dimension::LENGTH, 0.3048, 0.0),
        "mi" => (Dimension::LENGTH, 1609.344, 0.0),
        // Mass
        "kg" => (Dimension::MASS, 1.0, 0.0),
        "g" => (Dimension::MASS, 1e-3, 0.0),
        "mg" => (Dimension::MASS, 1e-6, 0.0),
        "t" | "ton" => (Dimension::MASS, 1e3, 0.0),
        "lb" | "lbm" => (Dimension::MASS, 0.45359237, 0.0),
        // Time
        "s" | "sec" => (Dimension::TIME, 1.0, 0.0),
        "ms" => (Dimension::TIME, 1e-3, 0.0),
        "us" | "µs" => (Dimension::TIME, 1e-6, 0.0),
        "min" => (Dimension::TIME, 60.0, 0.0),
        "h" | "hr" => (Dimension::TIME, 3600.0, 0.0),
        "day" => (Dimension::TIME, 86400.0, 0.0),
        // Force
        "N" => (force, 1.0, 0.0),
        "kN" => (force, 1e3, 0.0),
        "MN" => (force, 1e6, 0.0),
        "lbf" => (force, 4.4482216152605, 0.0),
        // Pressure / Stress
        "Pa" => (pressure, 1.0, 0.0),
        "kPa" => (pressure, 1e3, 0.0),
        "MPa" => (pressure, 1e6, 0.0),
        "GPa" => (pressure, 1e9, 0.0),
        "bar" => (pressure, 1e5, 0.0),
        "mbar" => (pressure, 1e2, 0.0),
        "atm" => (pressure, 101325.0, 0.0),
        "psi" => (pressure, 6894.757293168, 0.0),
        // Energy / Work / Torque
        "J" => (energy, 1.0, 0.0),
        "kJ" => (energy, 1e3, 0.0),
        "MJ" => (energy, 1e6, 0.0),
        "Wh" => (energy, 3600.0, 0.0),
        "kWh" => (energy, 3.6e6, 0.0),
        "cal" => (energy, 4.184, 0.0),
        "kcal" => (energy, 4184.0, 0.0),
        "eV" => (energy, 1.602176634e-19, 0.0),
        // Power
        "W" => (power, 1.0, 0.0),
        "mW" => (power, 1e-3, 0.0),
        "kW" => (power, 1e3, 0.0),
        "MW" => (power, 1e6, 0.0),
        "hp" => (power, 745.6998715822702, 0.0),
        // Frequency
        "Hz" => (freq, 1.0, 0.0),
        "kHz" => (freq, 1e3, 0.0),
        "MHz" => (freq, 1e6, 0.0),
        "GHz" => (freq, 1e9, 0.0),
        "rpm" => (freq, 1.0 / 60.0, 0.0),
        // Electrical
        "A" => (Dimension::CURRENT, 1.0, 0.0),
        "mA" => (Dimension::CURRENT, 1e-3, 0.0),
        "V" => (volt, 1.0, 0.0),
        "mV" => (volt, 1e-3, 0.0),
        "kV" => (volt, 1e3, 0.0),
        "Ohm" | "Ω" | "ohm" => (ohm, 1.0, 0.0),
        "kOhm" | "kΩ" => (ohm, 1e3, 0.0),
        "MOhm" | "MΩ" => (ohm, 1e6, 0.0),
        // Temperature
        "K" => (Dimension::TEMPERATURE, 1.0, 0.0),
        "C" => (Dimension::CURRENT.mul(Dimension::TIME), 1.0, 0.0),
        "degC" | "°C" => (Dimension::TEMPERATURE, 1.0, 273.15),
        "F" | "degF" | "°F" => (Dimension::TEMPERATURE, 5.0 / 9.0, 273.15 - 32.0 * 5.0 / 9.0),
        // Amount / Volume / Angle
        "mol" => (Dimension::AMOUNT, 1.0, 0.0),
        "L" | "l" => (Dimension { length: 3, ..Dimension::DIMENSIONLESS }, 1e-3, 0.0),
        "mL" | "ml" => (Dimension { length: 3, ..Dimension::DIMENSIONLESS }, 1e-6, 0.0),
        "rad" => (Dimension::DIMENSIONLESS, 1.0, 0.0),
        "deg" | "°" => (Dimension::DIMENSIONLESS, std::f64::consts::PI / 180.0, 0.0),
        _ => return None,
    };
    Some(UnitDef {
        symbol: sym.to_string(),
        dimension: dim,
        to_si: scale,
        offset_si: offset,
    })
}

/// Parse compound unit strings like `"m/s"`, `"m/s^2"`, `"N*m"`, `"N·m"`, `"km/h"`, `"kg*m/s^2"`, `"MPa"`.
pub fn parse_unit(spec: &str) -> Result<UnitDef, String> {
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        return Ok(UnitDef {
            symbol: String::new(),
            dimension: Dimension::DIMENSIONLESS,
            to_si: 1.0,
            offset_si: 0.0,
        });
    }
    if let Some(u) = lookup_atomic_unit(trimmed) {
        return Ok(u);
    }

    let normalized = trimmed
        .replace('·', "*")
        .replace('²', "^2")
        .replace('³', "^3")
        .replace(' ', "");

    let (dim, scale) = unit_product(&normalized, 0)?;
    Ok(UnitDef {
        symbol: trimmed.to_string(),
        dimension: dim,
        to_si: scale,
        offset_si: 0.0,
    })
}

// Keep the established a/b*c = a/(b*c) unit notation. Grouped denominators
// can themselves contain quotients. Bare scales in compounds denote differences.
fn unit_product(mut s: &str, depth: usize) -> Result<(Dimension, f64), String> {
    let invalid = || "Geçersiz bileşik birim".to_string();
    if depth > 24 || s.is_empty() {
        return Err(invalid());
    }
    let (mut dim, mut scale) = (Dimension::DIMENSIONLESS, 1.);
    let mut sign = 1;
    loop {
        let (unit, factor) = if s.starts_with('(') {
            let mut level = 0;
            let end = s
                .char_indices()
                .find_map(|(i, c)| {
                    match c {
                        '(' => level += 1,
                        ')' => level -= 1,
                        _ => {}
                    }
                    (level == 0).then_some(i)
                })
                .ok_or_else(invalid)?;
            let group = unit_product(&s[1..end], depth + 1)?;
            s = &s[end + 1..];
            group
        } else {
            let end = s.find(['*', '/', '^']).unwrap_or(s.len());
            let sym = &s[..end];
            s = &s[end..];
            if sym == "1" {
                (Dimension::DIMENSIONLESS, 1.)
            } else {
                let u = lookup_atomic_unit(sym)
                    .ok_or_else(|| format!("Bilinmeyen mühendislik birimi: '{sym}'"))?;
                (u.dimension, u.to_si)
            }
        };
        let mut power = sign;
        if let Some(rest) = s.strip_prefix('^') {
            let end = rest.find(['*', '/']).unwrap_or(rest.len());
            power *= rest[..end]
                .parse::<i32>()
                .ok()
                .filter(|n| n.unsigned_abs() <= 1000)
                .ok_or_else(invalid)?;
            s = &rest[end..];
        }
        let add = |a: i32, b: i32| {
            b.checked_mul(power)
                .and_then(|v| a.checked_add(v))
                .ok_or_else(invalid)
        };
        dim = Dimension {
            length: add(dim.length, unit.length)?,
            mass: add(dim.mass, unit.mass)?,
            time: add(dim.time, unit.time)?,
            current: add(dim.current, unit.current)?,
            temperature: add(dim.temperature, unit.temperature)?,
            amount: add(dim.amount, unit.amount)?,
            luminosity: add(dim.luminosity, unit.luminosity)?,
        };
        scale *= factor.powi(power);
        if !scale.is_finite() || scale == 0. {
            return Err(invalid());
        }
        if s.is_empty() {
            return Ok((dim, scale));
        }
        match s.as_bytes()[0] {
            b'/' => sign = -1,
            b'*' => {}
            _ => return Err(invalid()),
        }
        s = &s[1..];
    }
}

/// Evaluate a symbolic `Expr` with physical quantities (`HashMap<String, Quantity>`),
/// checking dimensional consistency and automatically recognizing unit identifiers.
pub fn eval_quantity(expr: &Expr, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    match temperature_point(expr, vars) {
        Some(point) => Ok(point),
        None => eval_quantity_node(expr, vars),
    }
}

/// Read `20 degC` as a point on its scale (293.15 K). A bare unit or a compound such as
/// `J/(kg degC)` only means a temperature difference and keeps the plain scale factor.
fn temperature_point(expr: &Expr, vars: &HashMap<String, Quantity>) -> Option<Quantity> {
    if let Expr::Neg(inner) = expr {
        let Expr::Mul(value, unit) = inner.as_ref() else { return None };
        return temperature_point(&Expr::Mul(Box::new(Expr::Neg(value.clone())), unit.clone()), vars);
    }
    // Products parse to the left; a product on the right side was written in parentheses.
    let mut factors = Vec::new();
    let mut rest = expr;
    while let Expr::Mul(left, right) = rest {
        factors.push(right.as_ref());
        rest = left;
    }
    factors.push(rest);
    factors.reverse();

    let mut symbol = String::new();
    let mut found = None;
    for (i, factor) in factors.iter().enumerate().skip(1).rev().take(5) {
        let Expr::Var(name) = factor else { break };
        if vars.contains_key(name) {
            break;
        }
        symbol.insert_str(0, name);
        if let Some(unit) = lookup_atomic_unit(&symbol) {
            found = Some((i, unit));
        }
    }
    let (count, unit) = found.filter(|(_, unit)| unit.offset_si != 0.0)?;
    let mut value = 1.0;
    for factor in &factors[..count] {
        let q = eval_quantity_node(factor, vars).ok()?;
        if !q.dimension.is_dimensionless() {
            return None;
        }
        value *= q.si_value;
    }
    Some(Quantity {
        si_value: value * unit.to_si + unit.offset_si,
        dimension: unit.dimension,
        display_unit: Some(unit.symbol),
    })
}

thread_local! {
    /// The source spelled out its unit words, so neighbouring symbols are separate units.
    static SPELLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// [`eval_quantity`] for typed text. Words decide the units: `m s` is metre times second and
/// `ms` is a millisecond, also inside `\frac{…}{…}`, where the parsed formula no longer shows it.
pub fn eval_quantity_text(source: &str, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    eval_quantity_typed(source, vars, |e| e)
}

/// [`eval_quantity_text`] with a rewrite of the parsed formula, such as inlining functions.
pub(crate) fn eval_quantity_typed(
    source: &str,
    vars: &HashMap<String, Quantity>,
    rewrite: impl FnOnce(Expr) -> Expr,
) -> Result<Quantity, String> {
    let latex = source.contains('\\') || source.contains("^{") || source.contains("_{");
    let spelled = if latex { spell_units(source, &|name| vars.contains_key(name), false) } else { source.to_string() };
    let expr = rewrite(crate::cas::mathlist_to_expr(&crate::parser::parse_auto(&spelled))?);
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            SPELLED.with(|s| s.set(self.0));
        }
    }
    let _restore = Restore(SPELLED.with(|s| s.replace(true)));
    eval_quantity(&expr, vars)
}

/// Wrap the unit words of a LaTeX source in `\mathrm{…}` and join neighbours with `\cdot`.
///
/// Letters that name variables stay variables, except in a unit written after a number:
/// `300 mm` is a length also when `m` is a mass. `only_measured` limits the rewrite to those.
pub(crate) fn spell_units(source: &str, bound: &dyn Fn(&str) -> bool, only_measured: bool) -> String {
    let letter = |c: char| c.is_alphabetic() || c == '°';
    // `kNm` is `kN m`: the longest unit first, and the whole word must be used up.
    fn split(word: &str) -> Option<Vec<&str>> {
        if word.is_empty() {
            return Some(Vec::new());
        }
        let mut ends: Vec<usize> = word.char_indices().map(|(i, c)| i + c.len_utf8()).collect();
        ends.reverse();
        ends.into_iter().filter(|&n| lookup_atomic_unit(&word[..n]).is_some()).find_map(|n| {
            let mut rest = split(&word[n..])?;
            rest.insert(0, &word[..n]);
            Some(rest)
        })
    }
    const NAMES: [&str; 14] =
        ["sin", "cos", "tan", "exp", "ln", "log", "sqrt", "abs", "pi", "arcsin", "arccos", "arctan", "sinh", "tanh"];
    let mut out = String::new();
    let mut rest = source;
    let mut after_unit = false;
    while let Some(c) = rest.chars().next() {
        let run = |s: &str| s.find(|c: char| !letter(c)).unwrap_or(s.len());
        if c == '\\' {
            let mut end = 1 + run(&rest[1..]).max(usize::from(rest.len() > 1 && rest.is_char_boundary(2)));
            if matches!(&rest[1..end], "text" | "mathrm" | "mathbf" | "mathit" | "operatorname" | "textrm")
                && let Some(close) = rest[end..].find('}')
            {
                end += close + 1;
            }
            out.push_str(&rest[..end]);
            rest = &rest[end..];
            after_unit = false;
        } else if letter(c) {
            let end = run(rest);
            let word = &rest[..end];
            let named = out.ends_with('_')
                || NAMES.contains(&word)
                || bound(word);
            let is_bound = |c: char| bound(c.to_string().as_str());
            let clash = word.chars().any(is_bound);
            // `3ms` can still be 3·m·s when both are defined; `3 ms` and `3mm` cannot.
            let measured = clash
                && word.chars().count() > 1
                && lookup_atomic_unit(word).is_some()
                && out.trim_end().ends_with(|c: char| c.is_ascii_digit())
                && (out.ends_with(' ')
                    || !word.chars().all(is_bound)
                    || word.chars().enumerate().any(|(i, c)| word.chars().skip(i + 1).any(|d| d == c)));
            let units = if measured { Some(vec![word]) } else { split(word) };
            match units.filter(|_| !named && (measured || !clash && !only_measured)) {
                Some(units) => {
                    for unit in units {
                        out.push_str(if after_unit { "\\cdot \\mathrm{" } else { "\\mathrm{" });
                        out.push_str(unit);
                        out.push('}');
                        after_unit = true;
                    }
                }
                None => {
                    out.push_str(word);
                    after_unit = false;
                }
            }
            rest = &rest[end..];
        } else {
            // A power belongs to the unit before it: `m^2 s`.
            let end = if after_unit && c == '^' {
                match rest[1..].chars().next() {
                    Some('{') => rest.find('}').map_or(1, |i| i + 1),
                    Some(d) => 1 + d.len_utf8(),
                    None => 1,
                }
            } else {
                after_unit &= c.is_whitespace();
                c.len_utf8()
            };
            out.push_str(&rest[..end]);
            rest = &rest[end..];
        }
    }
    out
}

fn eval_factor(expr: &Expr, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    if temperature_point(expr, vars).is_some() {
        return Err("Sıcaklık noktası çarpma veya bölmede belirsiz; değeri K ile yazın veya önce bir değişkene atayın".into());
    }
    eval_quantity_node(expr, vars)
}

fn eval_quantity_node(expr: &Expr, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    match expr {
        Expr::Num(v) => Ok(Quantity::dimensionless(*v)),
        Expr::ExactInt(digits) => digits
            .parse()
            .map(Quantity::dimensionless)
            .map_err(|_| format!("Geçersiz tam sayı: {digits}")),
        Expr::Var(name) => {
            if let Some(q) = vars.get(name) {
                return Ok(q.clone());
            }
            match name.as_str() {
                "pi" | "π" => Ok(Quantity::dimensionless(std::f64::consts::PI)),
                "e" => Ok(Quantity::dimensionless(std::f64::consts::E)),
                "g_0" => Ok(Quantity {
                    si_value: 9.80665,
                    dimension: Dimension { length: 1, time: -2, ..Dimension::DIMENSIONLESS },
                    display_unit: Some("m/s^2".into()),
                }),
                _ => {
                    if let Some(u) = lookup_atomic_unit(name) {
                        return Ok(Quantity {
                            si_value: u.to_si,
                            dimension: u.dimension,
                            display_unit: Some(u.symbol),
                        });
                    }
                    Err(format!("Tanımsız değişken veya birim: {}", name))
                }
            }
        }
        Expr::Neg(a) => {
            let q = eval_quantity(a, vars)?;
            Ok(Quantity {
                si_value: -q.si_value,
                dimension: q.dimension,
                display_unit: q.display_unit,
            })
        }
        Expr::Add(a, b) => eval_quantity(a, vars)?.add(&eval_quantity(b, vars)?),
        Expr::Sub(a, b) => eval_quantity(a, vars)?.sub(&eval_quantity(b, vars)?),
        Expr::Mul(a, b) => {
            for side in [a, b] {
                if matches!(side.as_ref(), Expr::Mul(..) | Expr::Neg(..)) && temperature_point(side, vars).is_some() {
                    return eval_factor(side, vars);
                }
            }
            // Recombine adjacent single/multi-letter symbol chains into compound unit symbols
            // (e.g., `k * g` -> `kg`, `M * P * a` -> `MPa`, `k * N` -> `kN`),
            // UNLESS any individual variable in the chain is already defined (e.g., `m * g` != `mg`).
            let spelled = SPELLED.with(std::cell::Cell::get);
            if let Some(combined) = flatten_var_chain(expr).filter(|_| !spelled)
                && !vars.contains_key(&combined) && !any_var_defined(expr, vars)
                    && let Some(u) = lookup_atomic_unit(&combined) {
                        return Ok(Quantity {
                            si_value: u.to_si,
                            dimension: u.dimension,
                            display_unit: Some(u.symbol),
                        });
                    }
            // Also check `expr * (k * g)` pattern when right-associated or left-associated
            if !spelled
                && !any_var_defined(b, vars)
                && let Some(q) = try_eval_mul_with_unit_merge(a, b, vars) {
                    return q;
                }
            Ok(eval_factor(a, vars)?.mul(&eval_factor(b, vars)?))
        }
        Expr::Div(a, b) => eval_factor(a, vars)?.div(&eval_factor(b, vars)?),
        Expr::Pow(a, b) => eval_factor(a, vars)?.pow(&eval_factor(b, vars)?),
        Expr::Abs(a) => {
            let q = eval_quantity(a, vars)?;
            Ok(Quantity {
                si_value: q.si_value.abs(),
                dimension: q.dimension,
                display_unit: q.display_unit,
            })
        }
        Expr::Call(name, arg) => {
            let q = eval_quantity(arg, vars)?;
            if name == "sqrt" {
                if q.si_value < 0.0 || !q.si_value.is_finite() {
                    return Err("Gerçel karekök için sonlu, negatif olmayan değer gerekir".into());
                }
                let d = q.dimension;
                if d.mass % 2 != 0
                    || d.length % 2 != 0
                    || d.time % 2 != 0
                    || d.current % 2 != 0
                    || d.temperature % 2 != 0
                    || d.amount % 2 != 0
                    || d.luminosity % 2 != 0
                {
                    return Err("Karekök yalnızca çift boyut üslerine uygulanabilir".into());
                }
                return Ok(Quantity {
                    si_value: q.si_value.sqrt(),
                    dimension: Dimension {
                        mass: d.mass / 2,
                        length: d.length / 2,
                        time: d.time / 2,
                        current: d.current / 2,
                        temperature: d.temperature / 2,
                        amount: d.amount / 2,
                        luminosity: d.luminosity / 2,
                    },
                    display_unit: None,
                });
            }
            if !q.dimension.is_dimensionless() {
                return Err(format!("`{}` fonksiyonu boyutsuz argüman gerektirir", name));
            }
            let x = q.si_value;
            let v = match name.as_str() {
                "sin" => x.sin(),
                "cos" => x.cos(),
                "tan" => x.tan(),
                "exp" => x.exp(),
                "ln" => x.ln(),
                "log" => x.log10(),
                "arcsin" => x.asin(),
                "arccos" => x.acos(),
                "arctan" => x.atan(),
                "sinh" => x.sinh(),
                "cosh" => x.cosh(),
                "tanh" => x.tanh(),
                _ => return Err(format!("Birim motorunda `{}` desteklenmiyor", name)),
            };
            Ok(Quantity::dimensionless(v))
        }
        Expr::Equation(_, rhs) => eval_quantity(rhs, vars),
        _ => Err("Bu ifade birim motorunda değerlendirilemedi".into()),
    }
}

fn flatten_var_chain(expr: &Expr) -> Option<String> {
    match expr {
        Expr::Var(s) => Some(s.clone()),
        Expr::Mul(a, b) => {
            let mut left = flatten_var_chain(a)?;
            let right = flatten_var_chain(b)?;
            left.push_str(&right);
            Some(left)
        }
        _ => None,
    }
}

/// Handle left-associated multiplication chains like `((10 * k) * g)` where `k` and `g`
fn any_var_defined(expr: &Expr, vars: &HashMap<String, Quantity>) -> bool {
    match expr {
        Expr::Var(s) => vars.contains_key(s),
        Expr::Mul(a, b) => any_var_defined(a, vars) || any_var_defined(b, vars),
        _ => false,
    }
}

/// form the unit `kg`, or `((5 * M) * P) * a` -> `5 * MPa`.
fn try_eval_mul_with_unit_merge(
    a: &Expr,
    b: &Expr,
    vars: &HashMap<String, Quantity>,
) -> Option<Result<Quantity, String>> {
    // Flatten multiplication chain into factors
    let mut factors: Vec<&Expr> = Vec::new();
    collect_mul_factors(a, &mut factors);
    collect_mul_factors(b, &mut factors);

    if factors.len() < 2 {
        return None;
    }

    // Greedily merge consecutive Var factors that form an atomic unit (not shadowed by user var)
    let mut merged: Vec<Result<Quantity, String>> = Vec::new();
    let mut i = 0;
    let mut did_merge = false;
    while i < factors.len() {
        let mut matched_len = 0usize;
        let mut matched_unit: Option<UnitDef> = None;
        let mut power: Option<&Expr> = None;

        if matches!(factors[i], Expr::Var(_)) {
            let mut acc = String::new();
            for (j, fac) in factors.iter().enumerate().take(factors.len().min(i + 5)).skip(i) {
                if let Expr::Var(s) = fac {
                    if vars.contains_key(s) {
                        break;
                    }
                    acc.push_str(s);
                    if j > i && !vars.contains_key(&acc)
                        && let Some(u) = lookup_atomic_unit(&acc) {
                            matched_len = j - i + 1;
                            matched_unit = Some(u);
                        }
                } else if let Expr::Pow(base, exponent) = fac
                    && let Expr::Var(s) = base.as_ref()
                    && j > i
                    && !vars.contains_key(s)
                    // `c m²` and `m m²` can only be cm² and mm²; `m s²` is metre times second².
                    && (acc == *s || lookup_atomic_unit(&acc).is_none())
                    && let Some(u) = lookup_atomic_unit(&format!("{acc}{s}"))
                {
                    matched_len = j - i + 1;
                    matched_unit = Some(u);
                    power = Some(exponent);
                    break;
                } else {
                    break;
                }
            }
        }

        if let Some(u) = matched_unit {
            did_merge = true;
            let unit = Quantity {
                si_value: u.to_si,
                dimension: u.dimension,
                display_unit: Some(u.symbol),
            };
            merged.push(match power {
                Some(exponent) => eval_factor(exponent, vars).and_then(|k| unit.pow(&k)),
                None => Ok(unit),
            });
            i += matched_len;
        } else {
            merged.push(eval_quantity_node(factors[i], vars));
            i += 1;
        }
    }

    if !did_merge {
        return None;
    }

    let mut iter = merged.into_iter();
    let first = match iter.next()? {
        Ok(q) => q,
        Err(e) => return Some(Err(e)),
    };
    let mut acc = first;
    for item in iter {
        match item {
            Ok(q) => acc = acc.mul(&q),
            Err(e) => return Some(Err(e)),
        }
    }
    Some(Ok(acc))
}

fn collect_mul_factors<'a>(expr: &'a Expr, out: &mut Vec<&'a Expr>) {
    match expr {
        Expr::Mul(l, r) => {
            collect_mul_factors(l, out);
            collect_mul_factors(r, out);
        }
        other => out.push(other),
    }
}
