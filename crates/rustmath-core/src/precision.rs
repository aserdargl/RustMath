//! Decimal evaluation without a binary floating-point conversion of source digits.
use crate::{
    BigFloat, BigInt, BigRational, Expr, FractionKind, MathList, Node, SymbolClass,
    mathlist_to_expr, parse_auto,
};
use std::cell::Cell;
use std::collections::HashMap;

fn decimal_parts(s: &str) -> Result<(String, String), String> {
    let err = "Geçersiz ondalık sayı veya üs";
    let (body, exp) = match s.split_once(['e', 'E']) {
        Some((body, e)) => (body, e.parse::<i32>().map_err(|_| err)?),
        None => (s, 0),
    };
    let (whole, frac) = body.split_once('.').unwrap_or((body, ""));
    let mut num = format!("{whole}{frac}");
    if num.is_empty()
        || !num.bytes().all(|c| c.is_ascii_digit())
        || num.len() > 10000
        || exp.unsigned_abs() > 10000
    {
        return Err(err.into());
    }
    let scale = frac.len() as i32 - exp;
    let mut den = String::from("1");
    if scale > 0 {
        den.push_str(&"0".repeat(scale as usize));
    } else {
        num.push_str(&"0".repeat((-scale) as usize));
    }
    Ok((num, den))
}

// Preserve literal digits while sharing the normal parser and operator precedence.
pub(crate) fn preserve_literals(list: &mut MathList) -> Result<(), String> {
    let mut nodes = std::mem::take(&mut list.nodes).into_iter().peekable();
    while let Some(mut node) = nodes.next() {
        if let Node::Symbol {
            display,
            class: SymbolClass::Number,
            ..
        } = &node
        {
            let mut text = display.clone();
            while let Some(Node::Symbol {
                display,
                class: SymbolClass::Number,
                ..
            }) = nodes.peek()
            {
                text.push_str(display);
                nodes.next();
            }
            let (num, den) = decimal_parts(&text)?;
            let integer = |s: String| Node::symbol(&s, &s, SymbolClass::Number);
            node = if den == "1" {
                integer(num)
            } else {
                Node::Fraction {
                    num: MathList::single(integer(num)),
                    den: MathList::single(integer(den)),
                    kind: FractionKind::Standard,
                }
            };
        } else {
            for slot in node.slots() {
                if let Some(inner) = node.slot_mut(slot) {
                    preserve_literals(inner)?;
                }
            }
        }
        list.push(node);
    }
    Ok(())
}

pub(crate) fn exact_expression(source: &str) -> Result<Expr, String> {
    let mut list = if source.contains('\\') || source.contains("^{") || source.contains("_{") {
        parse_auto(source)
    } else {
        crate::try_parse_datenburg_formula(source)?
    };
    preserve_literals(&mut list)?;
    mathlist_to_expr(&list)
}

/// Parse an equation with the general parser, keeping decimal literals exact.
pub(crate) fn exact_equation(source: &str) -> Result<(MathList, Expr), String> {
    let mut list = parse_auto(source);
    preserve_literals(&mut list)?;
    let expr = mathlist_to_expr(&list)?;
    Ok((list, expr))
}

/// Value of `e` at `var = at` to about 13 significant digits, computed with as many working
/// digits as cancellation requires. `None` if the expression is not supported or not defined.
pub(crate) fn sample(e: &Expr, var: &str, at: &BigRational) -> Option<f64> {
    significant(e, &HashMap::from([(var.to_string(), at.clone())]))
}

fn significant(e: &Expr, vars: &HashMap<String, BigRational>) -> Option<f64> {
    if let Some(r) = crate::eval_exact_big_rational(e, vars) {
        return Some(r.to_f64()).filter(|v| v.is_finite());
    }
    let mut previous: Option<f64> = None;
    let mut zeros = 0;
    // The cost of the gamma function grows steeply with the number of digits.
    let steps: &[u32] = if calls_gamma(e) { &[40, 80] } else { &[40, 80, 160, 320, 640] };
    for &p in steps {
        // A tiny denominator can still round to zero here and be resolved by the next step.
        let Ok(value) = decimal_eval(e, vars, p, &Cell::new(0)) else {
            previous = None;
            zeros = 0;
            continue;
        };
        let digits = value.mantissa.abs().to_string().len() as u32;
        // Only rounding residue is left, or too few digits to mean anything.
        if value.mantissa.is_zero() || digits <= 15 {
            zeros += 1;
            previous = None;
            continue;
        }
        zeros = 0;
        let v = value.to_f64();
        if !v.is_finite() {
            return None;
        }
        if previous.is_some_and(|last| (v - last).abs() <= 1e-13 * v.abs()) {
            return Some(v);
        }
        previous = Some(v);
    }
    (zeros == steps.len()).then_some(0.0)
}

fn calls_gamma(e: &Expr) -> bool {
    let mut found = matches!(e, Expr::Factorial(_)) || matches!(e, Expr::Call(f, _) if f.eq_ignore_ascii_case("gamma"));
    e.map_children(&mut |child| {
        found |= calls_gamma(child);
        Expr::Num(0.0)
    });
    found
}

/// `eval`, repeated with more digits when an addition or subtraction loses most of them
/// (`e^{\pi\sqrt{163}} - 262537412640768744`, `ln(1 + 10^{-18})`).
pub fn eval_accurate(e: &Expr, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let rounded = crate::cas::eval(e, vars)?;
    let mut nodes = 400;
    if !rounded.is_finite() || !loses_digits(e, vars, &mut nodes) {
        return Ok(rounded);
    }
    let exact: Option<HashMap<_, _>> =
        vars.iter().map(|(k, v)| Some((k.clone(), BigRational::from_f64_exact(*v)?))).collect();
    let refined = exact.and_then(|vars| significant(e, &vars));
    Ok(match refined {
        Some(v) if (v - rounded).abs() > 1e-13 * v.abs() => v,
        _ => rounded,
    })
}

fn loses_digits(e: &Expr, vars: &HashMap<String, f64>, nodes: &mut u32) -> bool {
    if *nodes == 0 {
        return false;
    }
    *nodes -= 1;
    match e {
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let value = |e: &Expr| crate::cas::eval(e, vars).ok();
            if let (Some(x), Some(y), Some(sum)) = (value(a), value(b), value(e)) {
                let (large, small) = (x.abs().max(y.abs()), x.abs().min(y.abs()));
                if small > 0.0 && (sum.abs() < 1e-4 * large || large + small == large) {
                    return true;
                }
            }
            loses_digits(a, vars, nodes) || loses_digits(b, vars, nodes)
        }
        Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            loses_digits(a, vars, nodes) || loses_digits(b, vars, nodes)
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Call(_, a) => loses_digits(a, vars, nodes),
        // Bound variables of sums and integrals have no value here.
        _ => false,
    }
}

/// Evaluate with a requested number of fractional decimal places. Exact rational
/// subtrees are evaluated first. Transcendentals use extra working digits.
pub fn evaluate_decimal(
    source: &str,
    vars: &HashMap<String, String>,
    digits: u32,
) -> Result<String, String> {
    evaluate_decimal_with_rounding(source, vars, digits, Rounding::HalfAway)
}

/// Nearest decimal with an explicit rule for exact half-way values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rounding {
    HalfAway,
    HalfEven,
}

impl std::str::FromStr for Rounding {
    type Err = String;
    fn from_str(text: &str) -> Result<Self, String> {
        match text {
            "half-away" => Ok(Self::HalfAway),
            "half-even" => Ok(Self::HalfEven),
            _ => Err("half-even veya half-away seçin".into()),
        }
    }
}

fn finish(
    mut q: BigInt,
    negative: bool,
    cmp: std::cmp::Ordering,
    digits: u32,
    mode: Rounding,
) -> String {
    if cmp.is_gt()
        || (cmp.is_eq()
            && (mode == Rounding::HalfAway
                || !q.div_rem(&BigInt::from_i64(2)).unwrap().1.is_zero()))
    {
        q = q + BigInt::one();
    }
    BigFloat {
        mantissa: if negative { -q } else { q },
        scale: digits,
        prec: digits.max(10),
    }
    .to_decimal_string(digits)
}

fn round_ratio(r: BigRational, digits: u32, mode: Rounding) -> String {
    let scaled = r.num.abs() * BigInt::from_i64(10).pow(digits);
    let (q, rem) = scaled.div_rem(&r.den).unwrap();
    finish(
        q,
        r.num.is_negative(),
        (rem * BigInt::from_i64(2)).cmp(&r.den),
        digits,
        mode,
    )
}

// For sqrt(a/b) compare 4*a*10^(2d) with b*(2q+1)^2.
// No approximation is needed even one source digit away from the midpoint.
fn round_root(
    r: BigRational,
    negative: bool,
    digits: u32,
    mode: Rounding,
) -> Result<String, String> {
    if r.num.is_negative() {
        return Err("Negatif sayının gerçel karekökü yok".into());
    }
    let scaled = r.num * BigInt::from_i64(10).pow(2 * digits);
    let q = crate::bigint::integer_sqrt_floor(&(scaled.clone() / r.den.clone()))
        .ok_or("Karekök hatası")?;
    let midpoint = q.clone() * BigInt::from_i64(2) + BigInt::one();
    let cmp = (scaled * BigInt::from_i64(4)).cmp(&(midpoint.pow(2) * r.den));
    Ok(finish(q, negative, cmp, digits, mode))
}

pub fn evaluate_decimal_with_rounding(
    source: &str,
    vars: &HashMap<String, String>,
    digits: u32,
    mode: Rounding,
) -> Result<String, String> {
    evaluate(source, vars, digits, mode, None)
}

/// Write `mantissa · 10^exponent` without trailing zeros, positionally while the digits reach
/// the decimal point and in `e` notation otherwise.
pub(crate) fn place_digits(mantissa: &str, exponent: i32, digits: u32) -> String {
    let (sign, body) = mantissa.strip_prefix('-').map_or(("", mantissa), |m| ("-", m));
    let all: String = body.chars().filter(char::is_ascii_digit).collect();
    let kept = all.trim_end_matches('0');
    if kept.is_empty() {
        return "0".into();
    }
    if exponent < -5 || exponent >= digits as i32 {
        let (first, rest) = kept.split_at(1);
        let point = if rest.is_empty() { "" } else { "." };
        return format!("{sign}{first}{point}{rest}e{exponent}");
    }
    if exponent < 0 {
        return format!("{sign}0.{}{kept}", "0".repeat((-exponent - 1) as usize));
    }
    let whole = exponent as usize + 1;
    if kept.len() <= whole {
        return format!("{sign}{kept}{}", "0".repeat(whole - kept.len()));
    }
    format!("{sign}{}.{}", &kept[..whole], &kept[whole..])
}

/// `digits` proven significant digits of `expr`. `near` is a rough value that only starts the
/// search for the leading digit. `None` when no enclosure settles the rounding.
pub(crate) fn significant_text(
    expr: &Expr,
    vars: &HashMap<String, BigRational>,
    digits: u32,
    near: f64,
) -> Option<String> {
    let digits = digits.clamp(1, 100);
    let mut exponent = if near != 0.0 && near.is_finite() { near.abs().log10().floor() as i32 } else { 0 };
    for step in 0..6 {
        let power = Expr::ExactInt(format!("1{}", "0".repeat(exponent.unsigned_abs() as usize)));
        let scaled = if exponent < 0 {
            Expr::Mul(Box::new(expr.clone()), Box::new(power))
        } else {
            Expr::Div(Box::new(expr.clone()), Box::new(power))
        };
        let mantissa = match crate::eval_exact_big_rational(&scaled, vars) {
            Some(r) => round_ratio(r, digits - 1, Rounding::HalfAway),
            None => certified::rounded(&scaled, vars, digits - 1, Rounding::HalfAway).ok()?,
        };
        // Count on the text: `f64` cannot tell 0.999…9 from 1.
        let (whole, fraction) = mantissa.trim_start_matches('-').split_once('.')
            .unwrap_or((mantissa.trim_start_matches('-'), ""));
        if whole != "0" {
            if whole.len() == 1 {
                return Some(place_digits(&mantissa, exponent, digits));
            }
            exponent += whole.len() as i32 - 1;
        } else if let Some(zeros) = fraction.find(|c| c != '0') {
            exponent -= zeros as i32 + 1;
        } else if step == 5 {
            // Nothing is left this far down.
            return (near.abs() < 1e-9).then(|| "0".into());
        } else {
            // Cancellation hid the leading digit: look further down.
            exponent -= digits.max(20) as i32;
        }
    }
    None
}

mod certified;
mod functions;
/// Return only when exact arithmetic or both endpoints establish the rounding.
pub fn evaluate_decimal_certified(
    source: &str,
    vars: &HashMap<String, String>,
    digits: u32,
    mode: Rounding,
) -> Result<String, String> {
    evaluate_decimal_traced(source, vars, digits, mode, &mut Vec::new())
}
/// Certified rounding with the sequence of attempted interval precisions.
/// Exact rational and direct radical rounding need no interval attempts.
pub fn evaluate_decimal_traced(
    source: &str,
    vars: &HashMap<String, String>,
    digits: u32,
    mode: Rounding,
    attempts: &mut Vec<u32>,
) -> Result<String, String> {
    attempts.clear();
    evaluate(source, vars, digits, mode, Some(attempts))
}
fn evaluate(
    source: &str,
    vars: &HashMap<String, String>,
    digits: u32,
    mode: Rounding,
    attempts: Option<&mut Vec<u32>>,
) -> Result<String, String> {
    crate::evaluation_scope::check_bindings(vars)?;
    if digits > 10000 {
        return Err("En fazla 10000 ondalık basamak".into());
    }
    let expr = exact_expression(source)?;
    let mut exact = HashMap::new();
    for (name, v) in vars {
        let v = v.trim();
        let (n, d) = decimal_parts(v.strip_prefix(['-', '+']).unwrap_or(v))?;
        let n = BigInt::parse_str(&n).ok_or("Geçersiz sayı")?;
        let n = if v.starts_with('-') { -n } else { n };
        exact.insert(
            name.clone(),
            BigRational::new(n, BigInt::parse_str(&d).unwrap()).unwrap(),
        );
    }
    let (body, negative) = match &expr {
        Expr::Neg(e) => (e.as_ref(), true),
        _ => (&expr, false),
    };
    if let Expr::Call(name, arg) = body
        && name == "sqrt"
        && let Some(r) = crate::eval_exact_big_rational(arg, &exact)
    {
        return round_root(r, negative, digits, mode);
    }
    if let Some(r) = crate::eval_exact_big_rational(&expr, &exact) {
        return Ok(round_ratio(r, digits, mode));
    }
    if let Some(attempts) = attempts {
        return certified::traced(&expr, &exact, digits, mode, attempts);
    }
    // Require agreement at two precisions away from a rounding boundary.
    // This is a stability check, not a certified enclosure for transcendental functions.
    let peak = Cell::new(0u32);
    let mut previous = None;
    let mut guard = 20;
    for _ in 0..8 {
        let p = digits + peak.get() + guard;
        if p > 30000 {
            break;
        }
        let value = match decimal_eval(&expr, &exact, p, &peak) {
            Ok(v) => v,
            // Special functions (Bessel, Airy, ζ, Si, …) exist only as certified enclosures.
            Err(e) if e.starts_with("Desteklenmeyen") => {
                return certified::rounded(&expr, &exact, digits, mode).map_err(|_| e);
            }
            Err(e) => return Err(e),
        };
        if p < digits + peak.get() + 12 {
            continue;
        }
        let slack = BigFloat {
            mantissa: BigInt::one(),
            scale: p - peak.get() - 6,
            prec: p,
        };
        let lo = value.sub(&slack).rounded(digits);
        let hi = value.add(&slack).rounded(digits);
        if lo.mantissa == hi.mantissa {
            if previous.as_ref() == Some(&lo.mantissa) {
                return Ok(lo.to_decimal_string(digits));
            }
            previous = Some(lo.mantissa);
        } else {
            previous = None;
        }
        guard *= 2;
    }
    Err("İstenen basamakta yuvarlama kararlı değil".into())
}

fn decimal_eval(
    e: &Expr,
    vars: &HashMap<String, BigRational>,
    p: u32,
    peak: &Cell<u32>,
) -> Result<BigFloat, String> {
    let value = decimal_inner(e, vars, p, peak)?;
    if !value.mantissa.is_zero() {
        let width = value.mantissa.abs().to_string().len() as u32;
        peak.set(peak.get().max(width.saturating_sub(value.scale)));
    }
    Ok(value)
}

fn decimal_inner(
    e: &Expr,
    vars: &HashMap<String, BigRational>,
    p: u32,
    peak: &Cell<u32>,
) -> Result<BigFloat, String> {
    if let Some(r) = crate::eval_exact_big_rational(e, vars) {
        let extra = r
            .den
            .to_string()
            .len()
            .saturating_sub(r.num.abs().to_string().len()) as u32;
        return Ok(BigFloat::from_big_rational(&r, p + extra));
    }
    let run = |a: &Expr| decimal_eval(a, vars, p, peak);
    let one = BigFloat::from_i64(1, p);
    let domain = "Tanım kümesi dışında veya sıfıra bölme";
    Ok(match e {
        Expr::Var(v) if v == "pi" || v == "π" => BigFloat::pi(p),
        Expr::Var(v) if v == "e" => one.exp(),
        Expr::Var(v) if v == "γ" || v == "euler_gamma" => functions::euler_gamma(p),
        Expr::Var(v) => return Err(format!("Tanımsız değişken: {v}")),
        Expr::Factorial(a) => {
            // Integer factorials are exact above; other arguments use Γ(x+1).
            let x = run(a)?;
            functions::gamma(&x.add(&one)).ok_or(domain)?
        }
        Expr::Sum { var, start, end, body } | Expr::Prod { var, start, end, body } => {
            let is_sum = matches!(e, Expr::Sum { .. });
            let bound = |b: &Expr| -> Result<i64, String> {
                let r = crate::eval_exact_big_rational(b, vars)
                    .filter(BigRational::is_integer)
                    .ok_or("Toplam/çarpım sınırları tam sayı olmalı")?;
                r.num.to_i128().and_then(|v| i64::try_from(v).ok()).ok_or_else(|| "Sınır çok büyük".to_string())
            };
            let (lo, hi) = (bound(start)?, bound(end)?);
            if hi.saturating_sub(lo) > 100_000 {
                return Err("En fazla 100000 terim".into());
            }
            let mut inner = vars.clone();
            let mut acc = if is_sum { BigFloat::zero(p) } else { one.clone() };
            for k in lo..=hi {
                inner.insert(var.clone(), BigRational::from_int(BigInt::from_i64(k)));
                let term = decimal_eval(body, &inner, p, peak)?;
                acc = if is_sum { acc.add(&term) } else { acc.mul(&term) };
            }
            acc
        }
        Expr::CallMulti(name, args) => {
            let vals = args.iter().map(&run).collect::<Result<Vec<_>, _>>()?;
            match (name.as_str(), vals.as_slice()) {
                ("log", [x, b]) => x
                    .ln()
                    .ok_or(domain)?
                    .div(&b.ln().ok_or(domain)?)
                    .ok_or(domain)?,
                ("root" | "nthroot", [n, x]) => {
                    let n = functions::to_rational(n);
                    let k = n
                        .is_integer()
                        .then(|| n.num.to_i128())
                        .flatten()
                        .and_then(|v| i64::try_from(v).ok())
                        .ok_or("Kök derecesi tam sayı olmalı")?;
                    functions::nth_root(x, k).ok_or(domain)?
                }
                ("atan2", [y, x]) => {
                    let pi = BigFloat::pi(p);
                    if x.mantissa.is_positive() {
                        functions::atan(&y.div(x).ok_or(domain)?)
                    } else if x.mantissa.is_negative() {
                        let base = functions::atan(&y.div(x).ok_or(domain)?);
                        if y.mantissa.is_negative() { base.sub(&pi) } else { base.add(&pi) }
                    } else if y.mantissa.is_zero() {
                        return Err(domain.into());
                    } else {
                        let half = pi.div(&BigFloat::from_i64(2, p)).unwrap();
                        if y.mantissa.is_negative() { half.neg() } else { half }
                    }
                }
                ("hypot", [a, b]) => a.mul(a).add(&b.mul(b)).sqrt().ok_or(domain)?,
                ("beta", [a, b]) => functions::gamma(a)
                    .ok_or(domain)?
                    .mul(&functions::gamma(b).ok_or(domain)?)
                    .div(&functions::gamma(&a.add(b)).ok_or(domain)?)
                    .ok_or(domain)?,
                ("min", _) if !vals.is_empty() => vals
                    .iter()
                    .cloned()
                    .reduce(|m, v| if v.sub(&m).mantissa.is_negative() { v } else { m })
                    .unwrap(),
                ("max", _) if !vals.is_empty() => vals
                    .iter()
                    .cloned()
                    .reduce(|m, v| if v.sub(&m).mantissa.is_positive() { v } else { m })
                    .unwrap(),
                _ => {
                    return Err(format!(
                        "Desteklenmeyen yüksek hassasiyetli fonksiyon: {name}"
                    ));
                }
            }
        }
        Expr::Neg(a) => run(a)?.neg(),
        Expr::Abs(a) => run(a)?.abs(),
        Expr::Add(a, b) => run(a)?.add(&run(b)?),
        Expr::Sub(a, b) => run(a)?.sub(&run(b)?),
        Expr::Mul(a, b) => run(a)?.mul(&run(b)?),
        Expr::Div(a, b) => run(a)?.div(&run(b)?).ok_or(domain)?,
        Expr::Pow(a, b) => {
            let exact_power = crate::eval_exact_big_rational(b, vars);
            // An exact base and integer power would already have returned above unless
            // the operation exceeded the size budget or divided by zero. Do not retry it.
            if exact_power.as_ref().is_some_and(BigRational::is_integer)
                && let Some(r) = crate::eval_exact_big_rational(a, vars)
            {
                return Err(if r.is_zero() {
                    domain
                } else {
                    "Üs sonucu çok büyük"
                }
                .into());
            }
            let base = run(a)?;
            let power = run(b)?;
            if power.mantissa.is_zero() {
                return Ok(one);
            }
            if base.mantissa.is_zero() && power.mantissa.is_positive() {
                return Ok(BigFloat::zero(p));
            }
            if let Some(integer) = exact_power.as_ref().filter(|v| v.is_integer()) {
                let k = integer.num.to_i128().ok_or("Üs çok büyük")?;
                if k.unsigned_abs() > 10000 {
                    return Err("Üs çok büyük".into());
                }
                // The fallback also squares unscaled integer digits, even for reciprocal powers.
                let width = base.mantissa.decimal_digits().abs_diff(base.scale as usize);
                if width.saturating_mul(k.unsigned_abs() as usize) > crate::bigint::POWER_DIGITS {
                    return Err("Üs sonucu çok büyük".into());
                }
                let mut n = k.unsigned_abs();
                let mut factor = base;
                let mut result = one.clone();
                while n > 0 {
                    if n % 2 == 1 {
                        result = result.mul(&factor);
                    }
                    n /= 2;
                    if n > 0 {
                        factor = factor.mul(&factor);
                    }
                }
                if k < 0 {
                    one.div(&result).ok_or(domain)?
                } else {
                    result
                }
            } else if base.mantissa.is_negative() {
                let ratio = exact_power.ok_or(domain)?;
                let odd = |n: &BigInt| !(n.clone() % BigInt::from_i64(2)).is_zero();
                if !odd(&ratio.den) {
                    return Err(domain.into());
                }
                let magnitude = checked_exp(&base.abs().ln().ok_or(domain)?.mul(&power))?;
                if odd(&ratio.num) {
                    magnitude.neg()
                } else {
                    magnitude
                }
            } else {
                checked_exp(&base.ln().ok_or(domain)?.mul(&power))?
            }
        }
        Expr::Call(name, a) => {
            let x = run(a)?;
            match name.as_str() {
                "sqrt" => x.sqrt().ok_or(domain)?,
                "ln" => x.ln().ok_or(domain)?,
                "log" => x
                    .ln()
                    .ok_or(domain)?
                    .div(&BigFloat::from_i64(10, p).ln().unwrap())
                    .ok_or(domain)?,
                "exp" => checked_exp(&x)?,
                "sin" => x.sin(),
                "cos" => x.cos(),
                "tan" => x.sin().div(&x.cos()).ok_or(domain)?,
                "cot" => x.cos().div(&x.sin()).ok_or(domain)?,
                "sec" => one.div(&x.cos()).ok_or(domain)?,
                "csc" => one.div(&x.sin()).ok_or(domain)?,
                "arcsin" | "asin" => functions::asin(&x).ok_or(domain)?,
                "arccos" | "acos" => functions::acos(&x).ok_or(domain)?,
                "arctan" | "atan" => functions::atan(&x),
                "arccot" | "acot" => functions::acot(&x),
                "sinh" => functions::sinh(&x),
                "cosh" => functions::cosh(&x),
                "tanh" => functions::tanh(&x),
                "coth" => one.div(&functions::tanh(&x)).ok_or(domain)?,
                "sech" => one.div(&functions::cosh(&x)).ok_or(domain)?,
                "csch" => one.div(&functions::sinh(&x)).ok_or(domain)?,
                "arsinh" | "asinh" | "arcsinh" => functions::asinh(&x),
                "arcosh" | "acosh" | "arccosh" => functions::acosh(&x).ok_or(domain)?,
                "artanh" | "atanh" | "arctanh" => functions::atanh(&x).ok_or(domain)?,
                "log10" => x
                    .ln()
                    .ok_or(domain)?
                    .div(&BigFloat::from_i64(10, p).ln().unwrap())
                    .ok_or(domain)?,
                "log2" | "lg" => x
                    .ln()
                    .ok_or(domain)?
                    .div(&BigFloat::from_i64(2, p).ln().unwrap())
                    .ok_or(domain)?,
                "cbrt" => functions::nth_root(&x, 3).ok_or(domain)?,
                "floor" => functions::floor(&x),
                "ceil" => functions::ceil(&x),
                "round" => functions::round(&x),
                "sign" | "sgn" => BigFloat::from_i64(
                    if x.mantissa.is_positive() { 1 } else if x.mantissa.is_negative() { -1 } else { 0 },
                    p,
                ),
                "gamma" | "Gamma" => functions::gamma(&x).ok_or(domain)?,
                "erf" => functions::erf(&x),
                "erfc" => functions::erfc(&x),
                "abs" => x.abs(),
                _ => {
                    return Err(format!(
                        "Desteklenmeyen yüksek hassasiyetli fonksiyon: {name}"
                    ));
                }
            }
        }
        _ => return Err("Yüksek hassasiyetli ifade desteklenmiyor".into()),
    })
}

fn checked_exp(x: &BigFloat) -> Result<BigFloat, String> {
    if x.abs()
        .sub(&BigFloat::from_i64(10000, x.prec))
        .mantissa
        .is_positive()
    {
        return Err("Üstel fonksiyon kaynak sınırını aştı".into());
    }
    Ok(x.exp())
}
