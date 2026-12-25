use super::*;
/// Exact Gaussian rational arithmetic. Decimal rounding only occurs on output.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigComplex {
    pub re: Q,
    pub im: Q,
}
impl BigComplex {
    pub fn parse(re: &str, im: &str) -> Option<Self> {
        Some(Self {
            re: real(re)?,
            im: real(im)?,
        })
    }
    pub fn plus(&self, b: &Self) -> Self {
        Self {
            re: self.re.clone() + b.re.clone(),
            im: self.im.clone() + b.im.clone(),
        }
    }
    pub fn minus(&self, b: &Self) -> Self {
        Self {
            re: self.re.clone() - b.re.clone(),
            im: self.im.clone() - b.im.clone(),
        }
    }
    pub fn times(&self, b: &Self) -> Self {
        Self {
            re: self.re.clone() * b.re.clone() - self.im.clone() * b.im.clone(),
            im: self.re.clone() * b.im.clone() + self.im.clone() * b.re.clone(),
        }
    }
    pub fn quotient(&self, b: &Self) -> Option<Self> {
        let norm = b.re.clone() * b.re.clone() + b.im.clone() * b.im.clone();
        let z = self.times(&Self {
            re: b.re.clone(),
            im: -b.im.clone(),
        });
        Some(Self {
            re: (z.re / norm.clone())?,
            im: (z.im / norm)?,
        })
    }
    /// Round each component independently, ties away from zero.
    pub fn decimal(&self, digits: u32) -> [String; 2] {
        let scale = Q::from_int(Z::from_i64(10).pow(digits));
        let round = |r: &Q| {
            let z = (r.clone() * scale.clone()).round_half_away();
            let mut s = format!(
                "{:0>width$}",
                z.abs().to_string(),
                width = digits as usize + 1
            );
            if digits > 0 {
                s.insert(s.len() - digits as usize, '.')
            }
            if z.to_string().starts_with('-') {
                s.insert(0, '-')
            }
            s
        };
        [round(&self.re), round(&self.im)]
    }
}
fn real(s: &str) -> Option<Q> {
    let s = s.trim();
    if let Some((a, b)) = s.split_once('/') {
        return Q::new(Z::parse_str(a)?, Z::parse_str(b)?);
    }
    if let Some((a, b)) = s.split_once('.') {
        if b.is_empty() || !b.bytes().all(|x| x.is_ascii_digit()) {
            return None;
        }
        return Q::new(
            Z::parse_str(&format!("{a}{b}"))?,
            Z::from_i64(10).pow(b.len().try_into().ok()?),
        );
    }
    Some(Q::from_int(Z::parse_str(s)?))
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    let &[op, x, y, u, v, n] = args else {
        return Err(syntax());
    };
    let n = size(n, 2048)? as u32;
    let x = BigComplex::parse(x, y).ok_or_else(syntax)?;
    let y = BigComplex::parse(u, v).ok_or_else(syntax)?;
    let z = match op {
        "add" => x.plus(&y),
        "sub" => x.minus(&y),
        "mul" => x.times(&y),
        "div" => x.quotient(&y).ok_or_else(domain)?,
        _ => return Err(syntax()),
    };
    let [re, im] = z.decimal(n);
    a.domain = Domain::Complex;
    a.components = vec![
        vec![z.re.to_string(), z.im.to_string()],
        vec![re.clone(), im.clone()],
    ];
    a.step("Tam rasyonel bileşenler ve yarımda sıfırdan uzağa yuvarlama");
    a.success(format!("({re}, {im})"), Evidence::Exact);
    Ok(())
}
