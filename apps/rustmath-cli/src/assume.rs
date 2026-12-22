use rustmath_core::{Assumption::*, AssumptionContext};

pub(super) fn add(ctx: &mut AssumptionContext, text: &str) -> Result<(), String> {
    let invalid = || format!("Geçersiz varsayım: {text} (örnek: x>0 veya x real)");
    let text = text.trim();
    let (var, a) = [
        (">=", NonNegative),
        ("!=", NonZero),
        (">", Positive),
        ("<", Negative),
    ]
    .into_iter()
    .find_map(|(op, a)| {
        let (v, t) = text.split_once(op)?;
        (t.trim() == "0").then_some((v, a))
    })
    .or_else(|| {
        let (v, t) = text.split_once([' ', ':', '='])?;
        match t.trim() {
            "real" => Some((v, Real)),
            "integer" => Some((v, Integer)),
            _ => None,
        }
    })
    .ok_or_else(invalid)?;
    let v = var.trim();
    if !v.starts_with(char::is_alphabetic) || !v.chars().all(|c| c.is_alphanumeric() || c == '_') {
        return Err(invalid());
    }
    if (a == Negative && ctx.has(v, NonNegative))
        || (matches!(a, Positive | NonNegative) && ctx.has(v, Negative))
    {
        return Err(format!("Çelişkili varsayım: {text}"));
    }
    ctx.assume(v, a);
    Ok(())
}
