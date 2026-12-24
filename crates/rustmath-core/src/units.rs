//! Formulas with units, in two separate passes.
//!
//! A unit is written only in a unit box: `300 [mm^2]` in text, `\unit{mm^2}` in LaTeX. Every
//! letter outside a box is a variable, so nothing has to be guessed. In an [`Expr`] a box is the
//! symbol `[mm^2]`, a name no variable can have.
//!
//! 1. [`to_si`] replaces the boxes by their SI scales, and the engine computes a plain number.
//! 2. [`Shapes`] walks the same formula and follows its dimensions with `rustmath-units`.
use std::collections::HashMap;

pub use rustmath_units::*;

use crate::ast::{MathList, Node, StyleKind, SymbolClass};
use crate::cas::{Condition, Expr};

/// The symbol that stands for a unit box in an expression.
pub fn unit_symbol(unit: &str) -> Expr {
    Expr::Var(format!("[{}]", unit.trim()))
}

/// The unit of a symbol made by [`unit_symbol`].
pub fn boxed_unit(name: &str) -> Option<&str> {
    name.strip_prefix('[')?.strip_suffix(']')
}

/// The expression with every unit box replaced by an ordinary parameter, and the pairs
/// `(parameter, box)` that restore it. Integration and equation solving check their
/// answers numerically; a unit takes part there as an unknown constant factor.
pub(crate) fn units_as_parameters(expr: &Expr) -> (Expr, Vec<(Expr, Expr)>) {
    let mut names: Vec<String> = Vec::new();
    crate::build::walk(expr, &mut |e| {
        if let Expr::Var(name) = e && boxed_unit(name).is_some() && !names.contains(name) {
            names.push(name.clone());
        }
    });
    let pairs: Vec<(Expr, Expr)> = names
        .into_iter()
        .enumerate()
        .map(|(i, name)| (Expr::Var(format!("unitparameter{}", char::from(b'A' + (i % 26) as u8)).repeat(1 + i / 26)), Expr::Var(name)))
        .collect();
    (swap_symbols(expr, &pairs, true), pairs)
}

/// The dimension `var` needs for both sides of `equation` to agree, when the units in the
/// equation determine it. Tries products of powers of those units.
pub(crate) fn unknown_dimension(equation: &Expr, var: &str) -> Option<Dimension> {
    let Expr::Equation(lhs, rhs) = equation else { return None };
    let difference = Expr::Sub(lhs.clone(), rhs.clone());
    let mut units: Vec<Dimension> = Vec::new();
    crate::build::walk(equation, &mut |e| {
        if let Expr::Var(name) = e
            && let Some(Ok(unit)) = boxed_unit(name).map(parse_unit)
            && !unit.dimension.is_dimensionless()
            && !units.contains(&unit.dimension)
        {
            units.push(unit.dimension);
        }
    });
    // Twelfths, because `sqrt(J/kg)` is m/s although `sqrt(J)` alone has no whole exponents.
    let powers: &[i32] = match units.len() {
        0..=2 => &[0, 12, -12, 6, -6, 24, -24, 36, -36, 3, -3, 4, -4],
        3..=4 => &[0, 12, -12, 6, -6],
        _ => return None,
    };
    let mut candidates = vec![Dimension::default()];
    for unit in units {
        let mut next: Vec<Dimension> = Vec::new();
        for start in &candidates {
            for &power in powers {
                let candidate = start.mul(unit.pow(power));
                if !next.contains(&candidate) {
                    next.push(candidate);
                }
            }
        }
        candidates = next;
    }
    let mut fits = candidates.into_iter().filter_map(|c| c.powf(1.0 / 12.0)).filter(|&dimension| {
        let probe = Quantity { si_value: 1.0, dimension, display_unit: None };
        eval_quantity(&difference, &HashMap::from([(var.to_string(), probe)])).is_ok()
    });
    let found = fits.next()?;
    fits.next().is_none().then_some(found)
}

/// Put the boxes back (`to_parameters == false`) or take them out.
pub(crate) fn swap_symbols(expr: &Expr, pairs: &[(Expr, Expr)], to_parameters: bool) -> Expr {
    for (parameter, unit) in pairs {
        let (from, to) = if to_parameters { (unit, parameter) } else { (parameter, unit) };
        if expr == from {
            return to.clone();
        }
    }
    expr.map_children(&mut |child| swap_symbols(child, pairs, to_parameters))
}

/// `mm^2` or `(N/m)^2`: the unit of a power whose base is a box. The exponent of a box is
/// written inside it.
pub(crate) fn unit_power(base: &Expr, exponent: &Expr) -> Option<String> {
    let (Expr::Var(name), Expr::Num(n)) = (base, exponent) else { return None };
    let unit = boxed_unit(name)?;
    let power = if unit.contains(['/', '*', '·', '^', ' ']) { format!("({unit})^{n}") } else { format!("{unit}^{n}") };
    parse_unit(&power).is_ok().then_some(power)
}

/// The rightmost factor of `left` is a number and `right` begins with a unit box: `3 [mm]`.
pub(crate) fn measured_pair(left: &Expr, right: &Expr) -> bool {
    let number = match left {
        Expr::Mul(_, last) => matches!(**last, Expr::Num(_) | Expr::ExactInt(_)),
        other => matches!(other, Expr::Num(_) | Expr::ExactInt(_)),
    };
    let mut first = right;
    while let Expr::Mul(head, _) = first {
        first = head;
    }
    let unit = match first {
        Expr::Var(name) => boxed_unit(name).is_some(),
        Expr::Pow(base, exponent) => unit_power(base, exponent).is_some(),
        _ => false,
    };
    number && unit
}

pub fn has_units(expr: &Expr) -> bool {
    let mut found = false;
    crate::build::walk(expr, &mut |e| found |= matches!(e, Expr::Var(name) if boxed_unit(name).is_some()));
    found
}

/// Whether the text in `[ ]` after a number is a unit and not a matrix such as `2[1, 2]`.
pub(crate) fn looks_like_unit(text: &str) -> bool {
    let text = text.trim();
    let start = text.strip_prefix("1/").map_or(text, |rest| rest.trim_start_matches('('));
    start.starts_with(|c: char| c.is_alphabetic() || matches!(c, '°' | '%' | '∆' | '\\')) && !text.contains([',', ';', '[', '=', '+'])
}

/// The formula nodes of a unit box: `mm^2` with a raised exponent.
pub fn unit_node(unit: &str) -> Node {
    if matches!(unit.trim(), "" | "□" | "square") {
        return Node::Styled { style: StyleKind::Unit, body: MathList::single(Node::Placeholder) };
    }
    let mut nodes: Vec<Node> = Vec::new();
    let chars: Vec<char> = unit.trim().replace("**", "^").chars().collect();
    let symbol = |c: char| match c {
        '*' | '·' | '⋅' => Node::symbol("·", "\\cdot", SymbolClass::Binary),
        c if c.is_whitespace() => Node::symbol("·", "\\cdot", SymbolClass::Binary),
        c => Node::Symbol { display: c.to_string(), latex: c.to_string(), class: SymbolClass::Ordinary },
    };
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        i += 1;
        if c == '^' && let Some(base) = nodes.pop() {
            let open = chars.get(i) == Some(&'(');
            i += usize::from(open);
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || i == start && matches!(chars[i], '-' | '−')) {
                i += 1;
            }
            let power = chars[start..i].iter().map(|&c| symbol(c)).collect();
            i += usize::from(open && chars.get(i) == Some(&')'));
            nodes.push(Node::Script { base: MathList::single(base), sup: Some(MathList::from_nodes(power)), sub: None });
        } else if c.is_whitespace() {
            // One gap is one product, and none next to a written operator.
            let next = chars[i..].iter().find(|c| !c.is_whitespace());
            let after_operator = matches!(nodes.last(), Some(Node::Symbol { display, .. }) if matches!(display.as_str(), "·" | "/" | "("));
            if !chars[i].is_whitespace() && !after_operator && next.is_some_and(|c| !matches!(c, '*' | '·' | '⋅' | '/' | '^' | ')')) {
                nodes.push(symbol(' '));
            }
        } else {
            nodes.push(symbol(c));
        }
    }
    Node::Styled { style: StyleKind::Unit, body: MathList::from_nodes(nodes) }
}

/// The unit written in a box, as `rustmath-units` reads it.
pub fn unit_text(body: &MathList) -> String {
    let mut out = String::new();
    for node in &body.nodes {
        match node {
            Node::Styled { style: StyleKind::Space(_), .. } => out.push(' '),
            Node::Placeholder => {}
            other => out.push_str(&crate::export::to_unicode_plain(&MathList::single(other.clone()))),
        }
    }
    out.trim().to_string()
}

/// A quantity as formula nodes, with its unit in a box.
pub fn quantity_nodes(q: &Quantity, digits: Option<u32>) -> MathList {
    let (value, unit) = q.shown();
    let mut list = crate::evaluation_scope::display_symbols(&number_text(value, digits));
    if !unit.is_empty() {
        list.push(unit_node(&unit));
    }
    list
}

fn number_text(value: f64, digits: Option<u32>) -> String {
    match digits {
        Some(_) => crate::evaluation_scope::format_digits(value, digits),
        None => format_value(value),
    }
}

/// A quantity as text with at most `digits` significant digits.
pub fn format_quantity(q: &Quantity, digits: Option<u32>) -> String {
    q.format_with(|value| number_text(value, digits))
}

/// Pass 1: the formula in SI numbers, without any unit.
pub fn to_si(expr: &Expr) -> Result<Expr, String> {
    if !has_units(expr) {
        return Ok(expr.clone());
    }
    let scale = |name: &str| -> Result<Option<UnitDef>, String> { boxed_unit(name).map(parse_unit).transpose() };
    if let Some((value, unit)) = reading(expr) {
        let scaled = Expr::Mul(Box::new(to_si(&value)?), Box::new(Expr::Num(unit.to_si)));
        return Ok(Expr::Add(Box::new(scaled), Box::new(Expr::Num(unit.offset_si))));
    }
    if let Expr::Var(name) = expr
        && let Some(unit) = scale(name)?
    {
        // π/180 instead of its rounded value: sin(30°) is exactly 1/2.
        return Ok(if matches!(unit.symbol.as_str(), "deg" | "°") {
            Expr::Div(Box::new(Expr::Var("pi".into())), Box::new(Expr::Num(180.0)))
        } else {
            Expr::Num(unit.to_si)
        });
    }
    let mut error = None;
    let out = expr.map_children(&mut |child| to_si(child).unwrap_or_else(|e| {
        error.get_or_insert(e);
        Expr::Num(0.0)
    }));
    error.map_or(Ok(out), Err)
}

/// `20 [°C]`: a value on a scale whose zero is not 0 K. `-5 [°C]` is the reading −5.
fn reading(expr: &Expr) -> Option<(Expr, UnitDef)> {
    match expr {
        Expr::Mul(value, unit) => {
            let Expr::Var(name) = unit.as_ref() else { return None };
            let unit = parse_unit(boxed_unit(name)?).ok().filter(|unit| unit.offset_si != 0.0)?;
            Some((value.as_ref().clone(), unit))
        }
        Expr::Var(name) => {
            let unit = parse_unit(boxed_unit(name)?).ok().filter(|unit| unit.offset_si != 0.0)?;
            Some((Expr::Num(1.0), unit))
        }
        Expr::Neg(inner) => reading(inner).map(|(value, unit)| (Expr::Neg(Box::new(value)), unit)),
        _ => None,
    }
}

/// The unit a result is shown in when nothing else is asked: `12 [kN]` stays in kN.
fn shown_unit(expr: &Expr, vars: &HashMap<String, Quantity>) -> Option<String> {
    let offset = |unit: &String| parse_unit(unit).is_ok_and(|u| u.offset_si != 0.0);
    match expr {
        Expr::Var(name) => match boxed_unit(name) {
            Some(unit) => Some(unit.to_string()),
            None => vars.get(name)?.display_unit.clone(),
        },
        Expr::Neg(a) if reading(expr).is_some() => shown_unit(a, vars),
        Expr::Neg(a) | Expr::Abs(a) => shown_unit(a, vars).filter(|u| !offset(u)),
        Expr::Mul(value, unit) if matches!(unit.as_ref(), Expr::Var(name) if boxed_unit(name).is_some()) => {
            (!has_units(value)).then(|| shown_unit(unit, vars))?
        }
        Expr::Mul(a, b) if matches!(a.as_ref(), Expr::Num(_)) => shown_unit(b, vars).filter(|u| !offset(u)),
        Expr::Mul(a, b) | Expr::Div(a, b) if matches!(b.as_ref(), Expr::Num(_)) => {
            shown_unit(a, vars).filter(|u| !offset(u))
        }
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let unit = shown_unit(a, vars).filter(|u| !offset(u))?;
            (shown_unit(b, vars).as_ref() == Some(&unit)).then_some(unit)
        }
        Expr::Equation(_, rhs) => shown_unit(rhs, vars),
        _ => None,
    }
}

/// Dimension of a subformula.
#[derive(Clone, Copy)]
struct Shape {
    dim: Dimension,
    /// A literal 0 fits every dimension: `max(0, F)`.
    zero: bool,
    /// A temperature on the °C or °F scale, written here or stored in a variable.
    point: bool,
}

impl Shape {
    const NUMBER: Self = Self { dim: Dimension::DIMENSIONLESS, zero: false, point: false };
    fn of(dim: Dimension) -> Self {
        Self { dim, ..Self::NUMBER }
    }
}

fn dim_name(dim: Dimension) -> String {
    if dim.is_dimensionless() { "birimsiz".into() } else { dim.canonical_si_symbol() }
}

/// Pass 2: dimensions only. Numbers are needed for exponents and come from the engine.
struct Shapes<'a> {
    vars: &'a HashMap<String, Quantity>,
    point: &'a HashMap<String, f64>,
    bound: Vec<(String, Dimension)>,
}

impl Shapes<'_> {
    fn same(&mut self, items: &[&Expr], verb: &str) -> Result<Shape, String> {
        let mut known: Option<Shape> = None;
        for item in items {
            let shape = self.of(item)?;
            match known {
                Some(k) if !shape.zero && k.dim != shape.dim => {
                    return Err(format!("Boyut uyumsuzluğu: '{}' ile '{}' {verb}", dim_name(k.dim), dim_name(shape.dim)));
                }
                None if !shape.zero => known = Some(shape),
                _ => {}
            }
        }
        Ok(Shape::of(known.map_or(Dimension::DIMENSIONLESS, |k| k.dim)))
    }

    fn number(&mut self, item: &Expr, what: &str) -> Result<(), String> {
        let shape = self.of(item)?;
        if shape.dim.is_dimensionless() { Ok(()) } else { Err(format!("{what} boyutsuz olmalıdır; '{}' verildi", dim_name(shape.dim))) }
    }

    fn factor(&mut self, item: &Expr) -> Result<Dimension, String> {
        let shape = self.of(item)?;
        if reading(item).is_some() {
            return Err("Sıcaklık noktası çarpma veya bölmede belirsiz; fark için [Δ°C], mutlak sıcaklık için [K] kullanın".into());
        }
        Ok(shape.dim)
    }

    fn with_index<T>(&mut self, var: &str, dim: Dimension, run: impl FnOnce(&mut Self) -> T) -> T {
        self.bound.push((var.to_string(), dim));
        let out = run(self);
        self.bound.pop();
        out
    }

    fn check(&mut self, condition: &Condition) -> Result<(), String> {
        match condition {
            Condition::Always => Ok(()),
            Condition::Compare(a, _, b) => self.same(&[a, b], "karşılaştırılamaz").map(|_| ()),
            Condition::And(a, b) | Condition::Or(a, b) => self.check(a).and_then(|_| self.check(b)),
        }
    }

    fn power(&mut self, base: &Expr, exponent: &Expr) -> Result<Shape, String> {
        self.number(exponent, "Üs ifadesi")?;
        let dim = self.factor(base)?;
        if dim.is_dimensionless() {
            return Ok(Shape::NUMBER);
        }
        let power = crate::cas::eval(&to_si(exponent)?, self.point)?;
        dim.powf(power).map(Shape::of).ok_or_else(|| {
            format!("'{}' boyutunun {} kuvveti bir birim değil", dim_name(dim), crate::tools::show(power))
        })
    }

    fn of(&mut self, expr: &Expr) -> Result<Shape, String> {
        if let Some((value, unit)) = reading(expr) {
            self.number(&value, "Sıcaklık değeri")?;
            return Ok(Shape { point: true, ..Shape::of(unit.dimension) });
        }
        Ok(match expr {
            Expr::Num(v) => Shape { zero: *v == 0.0, ..Shape::NUMBER },
            Expr::ExactInt(_) => Shape::NUMBER,
            Expr::Var(name) => {
                if let Some((_, dim)) = self.bound.iter().rev().find(|(n, _)| n == name) {
                    Shape::of(*dim)
                } else if let Some(unit) = boxed_unit(name) {
                    Shape::of(parse_unit(unit)?.dimension)
                } else if matches!(name.as_str(), "pi" | "π" | "e" | "γ" | "euler_gamma") {
                    Shape::NUMBER
                } else if let Some(q) = self.vars.get(name) {
                    Shape { point: q.is_temperature_point(), ..Shape::of(q.dimension) }
                } else {
                    let hint = if parse_unit(name).is_ok() { format!(". Birimse kutuya yazın: 5 [{name}]") } else { String::new() };
                    return Err(format!("Tanımsız değişken: {name}{hint}"));
                }
            }
            Expr::Neg(a) | Expr::Abs(a) => Shape { point: false, ..self.of(a)? },
            Expr::Add(a, b) => {
                let shape = self.same(&[a, b], "toplanamaz")?;
                if self.of(a)?.point && self.of(b)?.point {
                    return Err("İki sıcaklık noktası toplanamaz; farkı [Δ°C] veya [K] ile yazın: 20 [°C] + 5 [Δ°C]".into());
                }
                shape
            }
            Expr::Sub(a, b) => self.same(&[a, b], "çıkarılamaz")?,
            Expr::Mul(a, b) => Shape::of(self.factor(a)?.mul(self.factor(b)?)),
            Expr::Div(a, b) => Shape::of(self.factor(a)?.div(self.factor(b)?)),
            Expr::Pow(a, b) => self.power(a, b)?,
            Expr::Call(name, a) => match name.as_str() {
                "sqrt" => self.power(a, &Expr::Num(0.5))?,
                "cbrt" => self.power(a, &Expr::Num(1.0 / 3.0))?,
                "abs" | "conj" | "re" => Shape { point: false, ..self.of(a)? },
                "sign" | "sgn" | "signum" | "heaviside" | "step" | "unit_step" => {
                    self.of(a)?;
                    Shape::NUMBER
                }
                _ => {
                    self.number(a, &format!("`{name}` fonksiyonunun argümanı"))?;
                    Shape::NUMBER
                }
            },
            Expr::CallMulti(name, args) => {
                let all: Vec<&Expr> = args.iter().collect();
                match (name.as_str(), all.as_slice()) {
                    ("min" | "max" | "hypot" | "mod" | "clamp", _) => self.same(&all, "birlikte kullanılamaz")?,
                    ("atan2" | "div", _) => {
                        self.same(&all, "oranlanamaz")?;
                        Shape::NUMBER
                    }
                    ("pow", [a, b]) => self.power(a, b)?,
                    ("root", [a, n]) => self.power(a, &Expr::Div(Box::new(Expr::Num(1.0)), Box::new((*n).clone())))?,
                    _ => {
                        for a in args {
                            self.number(a, &format!("`{name}` fonksiyonunun argümanı"))?;
                        }
                        Shape::NUMBER
                    }
                }
            }
            Expr::Factorial(a) => {
                self.number(a, "Faktöriyel")?;
                Shape::NUMBER
            }
            Expr::Sum { var, start, end, body } | Expr::Prod { var, start, end, body } => {
                self.number(start, "Toplam sınırı")?;
                self.number(end, "Toplam sınırı")?;
                let shape = self.with_index(var, Dimension::DIMENSIONLESS, |s| s.of(body))?;
                if matches!(expr, Expr::Prod { .. }) && !shape.dim.is_dimensionless() {
                    return Err("Birimli çarpım (∏) desteklenmiyor".into());
                }
                Shape::of(shape.dim)
            }
            Expr::Integral { var, lower, upper, body } => {
                let step = self.same(&[lower, upper], "integral sınırı olamaz")?.dim;
                let height = self.with_index(var, step, |s| s.factor(body))?;
                Shape::of(height.mul(step))
            }
            Expr::Piecewise(branches) => {
                for (_, condition) in branches {
                    self.check(condition)?;
                }
                self.same(&branches.iter().map(|(value, _)| value).collect::<Vec<_>>(), "aynı parçalı ifadede olamaz")?
            }
            Expr::Compare(a, _, b) => {
                self.same(&[a, b], "karşılaştırılamaz")?;
                Shape::NUMBER
            }
            Expr::Equation(_, rhs) => self.of(rhs)?,
            Expr::Index(..) => return Err("İndisli ifade birimle hesaplanamaz. Birim kutusu yalnız sayıdan sonra gelir: x * 1 [kN]".into()),
        })
    }
}

/// Evaluate a formula with units: its number from the engine, its dimension from the units.
pub fn eval_quantity(expr: &Expr, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    let expr = if let Expr::Equation(_, rhs) = expr { rhs.as_ref() } else { expr };
    // Standard gravity, unless the sheet defines its own.
    let mut names = std::collections::BTreeSet::new();
    crate::cas::collect_vars(expr, &mut names);
    let mut with_gravity;
    let vars = if names.contains("g_0") && !vars.contains_key("g_0") {
        with_gravity = vars.clone();
        with_gravity.insert("g_0".into(), Quantity::with_unit(9.80665, "m/s^2")?);
        &with_gravity
    } else {
        vars
    };
    let point: HashMap<String, f64> = vars.iter().map(|(name, q)| (name.clone(), q.si_value)).collect();
    let shape = Shapes { vars, point: &point, bound: Vec::new() }.of(expr)?;
    let value = crate::precision::eval_accurate(&to_si(expr)?, &point)?;
    if !value.is_finite() {
        return Err("Sonuç tanımsız veya çok büyük (sıfıra bölme olabilir)".into());
    }
    let display_unit = shown_unit(expr, vars).filter(|unit| parse_unit(unit).is_ok_and(|u| u.dimension == shape.dim));
    Ok(Quantity { si_value: value, dimension: shape.dim, display_unit })
}

/// [`eval_quantity`] for typed text, with an optional result unit: `F/A -> [MPa]`.
pub fn eval_quantity_text(source: &str, vars: &HashMap<String, Quantity>) -> Result<Quantity, String> {
    let (source, target) = match split_conversion(source) {
        Some((source, target)) => (source, Some(target?)),
        None => (source, None),
    };
    let expr = crate::cas::mathlist_to_expr(&crate::parser::parse_auto(source))?;
    let mut q = eval_quantity(&expr, vars).map_err(|e| {
        if e.contains("Tanımsız değişken") && !e.contains("kutuya") && !has_units(&expr) {
            format!("{e}. Birim kutuya yazılır: 300 [mm^2]")
        } else {
            e
        }
    })?;
    if let Some(target) = target {
        q.convert_to(&target)?;
        q.display_unit = Some(target);
    }
    Ok(q)
}

/// `F/A -> [MPa]`: the formula and the unit its result is shown in.
pub fn split_conversion(source: &str) -> Option<(&str, Result<String, String>)> {
    let mut depth = 0i32;
    for (i, c) in source.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ if depth == 0 => {
                for arrow in ["->", "→", r"\rightarrow", r"\to"] {
                    let Some(after) = source[i..].strip_prefix(arrow) else { continue };
                    if arrow.starts_with('\\') && after.starts_with(|c: char| c.is_ascii_alphabetic()) {
                        continue;
                    }
                    let (left, target) = (source[..i].trim(), after.trim().trim_start_matches(r"\,").trim());
                    if left.is_empty() || target.is_empty() {
                        continue;
                    }
                    let boxed = target
                        .strip_prefix('[')
                        .and_then(|t| t.strip_suffix(']'))
                        .or_else(|| {
                            let open = target.strip_prefix(r"\unit").or_else(|| target.strip_prefix(r"\si"))?;
                            open.trim_start().strip_prefix('{')?.strip_suffix('}')
                        });
                    if let Some(unit) = boxed {
                        let unit = from_siunitx(unit);
                        return Some((left, parse_unit(&unit).map(|_| unit)));
                    }
                    if parse_unit(target).is_ok() {
                        return Some((left, Err(format!("Hedef birimi kutuya yazın: -> [{target}]"))));
                    }
                }
            }
            _ => {}
        }
    }
    None
}
