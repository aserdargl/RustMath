//! Physical units, dimensions and quantities.
//!
//! This crate reads the text of a unit box, converts between units and keeps the exponents of
//! the SI base units. It knows nothing of formulas: the math engine sees numbers only, and
//! asks this crate for scales and dimensions.
use std::fmt;

use serde::{Deserialize, Serialize};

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

    /// The dimension to a real power, when every resulting exponent is whole.
    pub fn powf(self, exp: f64) -> Option<Self> {
        let scale = |n: i32| {
            let value = f64::from(n) * exp;
            let whole = value.round();
            ((value - whole).abs() < 1e-9 && whole.abs() <= 1000.0).then_some(whole as i32)
        };
        Some(Self {
            mass: scale(self.mass)?,
            length: scale(self.length)?,
            time: scale(self.time)?,
            current: scale(self.current)?,
            temperature: scale(self.temperature)?,
            amount: scale(self.amount)?,
            luminosity: scale(self.luminosity)?,
        })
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
            (-1, -2, 4, 2, 0, 0, 0) => return "F".into(),
            (1, 2, -2, -2, 0, 0, 0) => return "H".into(),
            (1, 0, -2, -1, 0, 0, 0) => return "T".into(),
            (1, 2, -2, -1, 0, 0, 0) => return "Wb".into(),
            (-1, -2, 3, 2, 0, 0, 0) => return "S".into(),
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
            (empty, false) => {
                let num = if empty { "1".to_string() } else { num.join("·") };
                if den.len() == 1 { format!("{num}/{}", den[0]) } else { format!("{num}/({})", den.join("·")) }
            }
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
                "Boyut uyumsuzluğu: '{}' boyutundaki değer '{}' birimine dönüştürülemez",
                self.dimension.canonical_si_symbol(),
                target_unit
            ));
        }
        // Kelvin can represent either kind. Only reject explicitly incompatible scales.
        if self.dimension == Dimension::TEMPERATURE
            && ((self.is_temperature_point() && has_temperature_delta(target_unit))
                || (u.offset_si != 0.0 && self.display_unit.as_deref().is_some_and(has_temperature_delta)))
        {
            return Err("Sıcaklık değeri ile sıcaklık farkı birbirine dönüştürülemez.".into());
        }
        Ok((self.si_value - u.offset_si) / u.to_si)
    }

    /// A reading on a scale whose zero is not 0 K, such as `20 degC`.
    pub fn is_temperature_point(&self) -> bool {
        self.display_unit.as_deref().and_then(lookup_atomic_unit).is_some_and(|unit| unit.offset_si != 0.0)
    }

    /// Format nicely in canonical SI (or requested display unit if set).
    pub fn format_pretty(&self) -> String {
        self.format_with(format_value)
    }

    /// [`Self::format_pretty`] with another way to write the number.
    pub fn format_with(&self, number: impl Fn(f64) -> String) -> String {
        let (value, unit) = self.shown();
        if unit.is_empty() { number(value) } else { format!("{} {unit}", number(value)) }
    }

    /// The value and the unit it is shown in; the unit is empty for a plain number.
    pub fn shown(&self) -> (f64, String) {
        if let Some(unit) = &self.display_unit
            && let Ok(value) = self.convert_to(unit)
        {
            return (value, unit.clone());
        }
        (self.si_value, self.dimension.canonical_si_symbol())
    }
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.format_pretty())
    }
}

/// A number with up to six decimals, or in scientific form when that would hide it.
pub fn format_value(v: f64) -> String {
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

fn has_temperature_delta(unit: &str) -> bool {
    // Grouped units such as (Δ°C) are accepted by the product parser too.
    unit.contains(['Δ', '∆']) || unit.contains("delta_")
}

/// Look up one unit symbol: `mm`, `kg`, `MPa`, `degC`, `Δ°C`.
///
/// Names that would also read as prefix + unit (`min`, `ft`, `cd`) keep their own meaning.
/// `°C` and `°F` are readings on a scale; with `Δ` in front they are temperature differences.
pub fn lookup_atomic_unit(symbol: &str) -> Option<UnitDef> {
    let symbol = symbol.trim();
    let name = symbol.replace(['µ', '\u{3bc}'], "u").replace(['\u{3a9}', '\u{2126}'], "Ohm").replace("ohm", "Ohm");
    let plain = |(dimension, to_si): (Dimension, f64)| UnitDef { symbol: symbol.to_string(), dimension, to_si, offset_si: 0.0 };
    let difference = name.strip_prefix('Δ').or_else(|| name.strip_prefix('∆')).or_else(|| name.strip_prefix("delta_"));
    let scale = match difference.unwrap_or(&name) {
        "degC" | "°C" | "℃" => Some((1.0, 273.15)),
        "degF" | "°F" | "℉" => Some((5.0 / 9.0, 273.15 - 32.0 * 5.0 / 9.0)),
        _ => None,
    };
    if let Some((to_si, offset)) = scale {
        let offset_si = if difference.is_some() { 0.0 } else { offset };
        return Some(UnitDef { offset_si, ..plain((Dimension::TEMPERATURE, to_si)) });
    }
    if difference.is_some() {
        return None;
    }
    if let Some(unit) = own_name(&name).or_else(|| prefixable(&name)) {
        return Some(plain(unit));
    }
    const PREFIXES: [(&str, f64); 14] = [
        ("da", 1e1), ("f", 1e-15), ("p", 1e-12), ("n", 1e-9), ("u", 1e-6), ("m", 1e-3), ("c", 1e-2),
        ("d", 1e-1), ("h", 1e2), ("k", 1e3), ("M", 1e6), ("G", 1e9), ("T", 1e12), ("P", 1e15),
    ];
    PREFIXES.iter().find_map(|(prefix, factor)| {
        let (dimension, to_si) = prefixable(name.strip_prefix(prefix)?)?;
        // Divide by the exact power for the small prefixes, so that 1 mm is the f64 0.001.
        let to_si = if *factor < 1.0 { to_si / (1.0 / factor).round() } else { to_si * factor };
        Some(plain((dimension, to_si)))
    })
}

const fn dim(mass: i32, length: i32, time: i32, current: i32) -> Dimension {
    Dimension { mass, length, time, current, ..Dimension::DIMENSIONLESS }
}

/// Units that take SI prefixes.
fn prefixable(name: &str) -> Option<(Dimension, f64)> {
    Some(match name {
        "m" => (Dimension::LENGTH, 1.0),
        "g" => (Dimension::MASS, 1e-3),
        "s" => (Dimension::TIME, 1.0),
        "A" => (Dimension::CURRENT, 1.0),
        "K" => (Dimension::TEMPERATURE, 1.0),
        "mol" => (Dimension::AMOUNT, 1.0),
        "cd" => (Dimension { luminosity: 1, ..Dimension::DIMENSIONLESS }, 1.0),
        "rad" => (Dimension::DIMENSIONLESS, 1.0),
        "Hz" => (dim(0, 0, -1, 0), 1.0),
        "N" => (dim(1, 1, -2, 0), 1.0),
        "Pa" => (dim(1, -1, -2, 0), 1.0),
        "bar" => (dim(1, -1, -2, 0), 1e5),
        "J" => (dim(1, 2, -2, 0), 1.0),
        "Wh" => (dim(1, 2, -2, 0), 3600.0),
        "cal" => (dim(1, 2, -2, 0), 4.184),
        "eV" => (dim(1, 2, -2, 0), 1.602176634e-19),
        "W" => (dim(1, 2, -3, 0), 1.0),
        "C" => (dim(0, 0, 1, 1), 1.0),
        "V" => (dim(1, 2, -3, -1), 1.0),
        "Ohm" => (dim(1, 2, -3, -2), 1.0),
        "S" => (dim(-1, -2, 3, 2), 1.0),
        "F" => (dim(-1, -2, 4, 2), 1.0),
        "H" => (dim(1, 2, -2, -2), 1.0),
        "T" => (dim(1, 0, -2, -1), 1.0),
        "Wb" => (dim(1, 2, -2, -1), 1.0),
        "L" | "l" => (dim(0, 3, 0, 0), 1e-3),
        _ => return None,
    })
}

/// Units without prefixes.
fn own_name(name: &str) -> Option<(Dimension, f64)> {
    Some(match name {
        "kg" => (Dimension::MASS, 1.0),
        "in" => (Dimension::LENGTH, 0.0254),
        "ft" => (Dimension::LENGTH, 0.3048),
        "yd" => (Dimension::LENGTH, 0.9144),
        "mi" => (Dimension::LENGTH, 1609.344),
        "t" | "ton" => (Dimension::MASS, 1e3),
        "lb" | "lbm" => (Dimension::MASS, 0.45359237),
        "sec" => (Dimension::TIME, 1.0),
        "min" => (Dimension::TIME, 60.0),
        "h" | "hr" => (Dimension::TIME, 3600.0),
        "day" => (Dimension::TIME, 86400.0),
        "lbf" => (dim(1, 1, -2, 0), 4.4482216152605),
        "atm" => (dim(1, -1, -2, 0), 101325.0),
        "psi" => (dim(1, -1, -2, 0), 6894.757293168),
        "hp" => (dim(1, 2, -3, 0), 745.6998715822702),
        "rpm" => (dim(0, 0, -1, 0), 1.0 / 60.0),
        "deg" | "°" => (Dimension::DIMENSIONLESS, std::f64::consts::PI / 180.0),
        "%" => (Dimension::DIMENSIONLESS, 0.01),
        _ => return None,
    })
}

/// Parse the text of a unit box, such as `"m/s"`, `"m/s^2"`, `"N*m"`, `"N·m"`, `"km/h"`, `"kg*m/s^2"`, `"MPa"`.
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

    let normalized = join_words(trimmed);

    let (dim, scale) = unit_product(&normalized, 0)?;
    Ok(UnitDef {
        symbol: trimmed.to_string(),
        dimension: dim,
        to_si: scale,
        offset_si: 0.0,
    })
}

/// One spelling for every way to write a product or a power: `m s^-1`, `m·s⁻¹` and `m*s**-1`.
/// A space between two units is a product, so `m s` never becomes `ms`.
fn join_words(text: &str) -> String {
    let mut out = String::new();
    let mut raised = false;
    let mut gap = false;
    for c in text.replace("**", "^").chars() {
        const POWERS: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
        let digit = POWERS.chars().position(|p| p == c).map(|n| char::from(b'0' + n as u8)).or((c == '⁻').then_some('-'));
        if let Some(digit) = digit {
            if !raised {
                out.push('^');
            }
            out.push(digit);
            raised = true;
            continue;
        }
        raised = false;
        let c = match c {
            '·' | '×' | '⋅' => '*',
            '−' => '-',
            c if c.is_whitespace() => {
                gap = true;
                continue;
            }
            c => c,
        };
        let joined = |c: char| matches!(c, '*' | '/' | '^');
        if gap && !joined(c) && c != ')' && !out.is_empty() && !out.ends_with(|p| joined(p) || p == '(' || p == '-') {
            out.push('*');
        }
        gap = false;
        out.push(c);
    }
    out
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
                    .ok_or_else(|| format!("Bilinmeyen birim: '{sym}'"))?;
                (u.dimension, u.to_si)
            }
        };
        let mut power = sign;
        if let Some(rest) = s.strip_prefix('^') {
            let end = if rest.starts_with('(') {
                rest.find(')').map_or(rest.len(), |i| i + 1)
            } else {
                rest.find(['*', '/', ')']).unwrap_or(rest.len())
            };
            power *= rest[..end]
                .trim_start_matches('(')
                .trim_end_matches(')')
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

/// The unit named by siunitx macros or plain text: `\\kilo\\newton\\per\\metre\\squared` is `kN/m^2`.
pub fn from_siunitx(source: &str) -> String {
    const PREFIX: [(&str, &str); 12] = [
        ("femto", "f"), ("pico", "p"), ("nano", "n"), ("micro", "µ"), ("milli", "m"), ("centi", "c"),
        ("deci", "d"), ("hecto", "h"), ("kilo", "k"), ("mega", "M"), ("giga", "G"), ("tera", "T"),
    ];
    const UNIT: [(&str, &str); 34] = [
        ("metre", "m"), ("meter", "m"), ("gram", "g"), ("kilogram", "kg"), ("second", "s"), ("ampere", "A"),
        ("kelvin", "K"), ("mole", "mol"), ("candela", "cd"), ("newton", "N"), ("pascal", "Pa"), ("bar", "bar"),
        ("joule", "J"), ("watt", "W"), ("volt", "V"), ("ohm", "Ω"), ("Omega", "Ω"), ("hertz", "Hz"),
        ("coulomb", "C"), ("farad", "F"), ("henry", "H"), ("tesla", "T"), ("weber", "Wb"), ("siemens", "S"),
        ("litre", "L"), ("liter", "L"), ("minute", "min"), ("hour", "h"), ("degree", "°"), ("celsius", "°C"),
        ("degreeCelsius", "°C"), ("radian", "rad"), ("electronvolt", "eV"), ("percent", "%"),
    ];
    let find = |table: &[(&str, &'static str)], name: &str| table.iter().find(|(n, _)| *n == name).map(|(_, u)| *u);
    let mut out = String::new();
    // The next unit follows a complete one, so the two multiply.
    let mut complete = false;
    let mut rest = source;
    while let Some(c) = rest.chars().next() {
        let Some(after) = rest.strip_prefix('\\') else {
            if !matches!(c, '{' | '}' | '$') {
                if complete && c.is_alphabetic() {
                    out.push('·');
                }
                complete = false;
                out.push(c);
            }
            rest = &rest[c.len_utf8()..];
            continue;
        };
        let end = after.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(after.len()).max(usize::from(!after.is_empty()));
        let end = if after.is_char_boundary(end) { end } else { after.len() };
        let name = &after[..end];
        rest = &after[end..];
        let prefix = find(&PREFIX, name);
        let unit = find(&UNIT, name).or(match name {
            "mu" => Some("µ"),
            "Delta" => Some("Δ"),
            "circ" => Some("°"),
            _ => None,
        });
        match name {
            "per" => out.push('/'),
            "cdot" | "times" | "," | " " | ";" | ":" => out.push('·'),
            "squared" => out.push_str("^2"),
            "cubed" => out.push_str("^3"),
            "mathrm" | "text" | "mathring" => {}
            _ => {
                if complete {
                    out.push('·');
                }
                out.push_str(prefix.or(unit).unwrap_or(name));
            }
        }
        complete = unit.is_some() && !matches!(name, "mu" | "Delta" | "circ") || complete && matches!(name, "squared" | "cubed");
    }
    // `^\circ C` is a degree sign, not a power.
    out.trim().replace("^°", "°").replace("° C", "°C").replace("° F", "°F")
}
