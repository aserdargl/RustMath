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
fn preserve_literals(list: &mut MathList) -> Result<(), String> {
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
    if let Expr::Call(name, arg) = body {
        if name == "sqrt"
            && let Some(r) = crate::eval_exact_big_rational(arg, &exact)
        {
            return round_root(r, negative, digits, mode);
        }
        if !exact.contains_key("pi")
            && let Some(special) = crate::assumptions::exact_trig_pi_multiple(name, arg)
            && let Some(r) = crate::eval_exact_big_rational(&special, &exact)
        {
            return Ok(round_ratio(if negative { -r } else { r }, digits, mode));
        }
    }
    if let Some(r) = crate::eval_exact_big_rational(&expr, &exact) {
        return Ok(round_ratio(r, digits, mode));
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
        let value = decimal_eval(&expr, &exact, p, &peak)?;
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
        Expr::Var(v) => return Err(format!("Tanımsız değişken: {v}")),
        Expr::Neg(a) => run(a)?.neg(),
        Expr::Abs(a) => run(a)?.abs(),
        Expr::Add(a, b) => run(a)?.add(&run(b)?),
        Expr::Sub(a, b) => run(a)?.sub(&run(b)?),
        Expr::Mul(a, b) => run(a)?.mul(&run(b)?),
        Expr::Div(a, b) => run(a)?.div(&run(b)?).ok_or(domain)?,
        Expr::Pow(a, b) => {
            let base = run(a)?;
            let power = run(b)?;
            if power.mantissa.is_zero() {
                return Ok(one);
            }
            if base.mantissa.is_zero() && power.mantissa.is_positive() {
                return Ok(BigFloat::zero(p));
            }
            if let Some(k) = crate::eval_exact_big_rational(b, vars)
                .filter(|v| v.is_integer())
                .and_then(|v| v.num.to_i128())
            {
                if k.unsigned_abs() > 10000 {
                    return Err("Üs çok büyük".into());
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
