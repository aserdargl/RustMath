//! Elliptic curves `y² = x³ + a x + b` over the rationals and over prime fields.
use crate::rational::Rational;

pub type Point = Option<(Rational, Rational)>;

#[derive(Debug, Clone, Copy)]
pub struct Curve {
    pub a: i128,
    pub b: i128,
}

impl Curve {
    pub fn new(a: i128, b: i128) -> Result<Self, String> {
        if a.abs() > 1_000_000_000 || b.abs() > 1_000_000_000 {
            return Err("Katsayılar çok büyük".into());
        }
        let c = Self { a, b };
        if c.discriminant() == 0 { Err("Eğri tekil (diskriminant 0)".into()) } else { Ok(c) }
    }
    pub fn discriminant(&self) -> i128 {
        -16 * (4 * self.a.pow(3) + 27 * self.b * self.b)
    }
    /// The j-invariant.
    pub fn j(&self) -> Option<Rational> {
        let a3 = 4 * self.a.pow(3);
        Rational::new(a3.checked_mul(1728)?, a3 + 27 * self.b * self.b)
    }
    pub fn contains(&self, p: &Point) -> bool {
        let Some((x, y)) = p else { return true };
        let int = Rational::from_int;
        let run = || Some((*y * *y)? == ((((*x * *x)? * *x)? + (int(self.a) * *x)?)? + int(self.b))?);
        run().unwrap_or(false)
    }
    /// Sum of two points; `Err` when the numbers outgrow 128 bits.
    pub fn add(&self, p: &Point, q: &Point) -> Result<Point, String> {
        let (Some((x1, y1)), Some((x2, y2))) = (p, q) else { return Ok(p.or(*q)) };
        let int = Rational::from_int;
        if x1 == x2 && (*y1 + *y2).is_some_and(|s| s.is_zero()) {
            return Ok(None);
        }
        let run = || {
            let slope = if x1 == x2 {
                (((int(3) * (*x1 * *x1)?)? + int(self.a))? / (int(2) * *y1)?)?
            } else {
                ((*y2 - *y1)? / (*x2 - *x1)?)?
            };
            let x3 = (((slope * slope)? - *x1)? - *x2)?;
            Some((x3, ((slope * (*x1 - x3)?)? - *y1)?))
        };
        run().map(Some).ok_or_else(|| "Noktanın koordinatları 128 biti aştı".into())
    }
    pub fn multiply(&self, k: i64, p: &Point) -> Result<Point, String> {
        let base = if k < 0 { p.map(|(x, y)| (x, -y)) } else { *p };
        let mut sum = None;
        for bit in (0..64 - k.unsigned_abs().leading_zeros()).rev() {
            sum = self.add(&sum, &sum)?;
            if k.unsigned_abs() >> bit & 1 == 1 {
                sum = self.add(&sum, &base)?;
            }
        }
        Ok(sum)
    }
    /// Order of a rational point, `None` for infinite order (Mazur: at most 12).
    pub fn order(&self, p: &Point) -> Option<u32> {
        let mut q = *p;
        for k in 1..=12 {
            // Torsion points are integral (Nagell–Lutz).
            match q {
                None => return Some(k),
                Some((x, y)) if x.den != 1 || y.den != 1 => return None,
                _ => q = self.add(&q, p).ok()?,
            }
        }
        None
    }
    /// All rational points of finite order, with their orders.
    pub fn torsion(&self) -> Result<Vec<(Point, u32)>, String> {
        let mut out = vec![(None, 1)];
        // y = 0 or y² divides 4a³ + 27b²
        let d = (4 * self.a.pow(3) + 27 * self.b * self.b).unsigned_abs();
        let mut ys = vec![0i128];
        let factors = crate::number_theory::prime_factors_big(&crate::bigint::BigInt::from_u128(d))?;
        let mut roots = vec![1i128];
        for (p, k) in factors {
            let p = p.to_i128().ok_or("Diskriminant çok büyük")?;
            roots = roots.iter().flat_map(|r| (0..=k / 2).map(move |e| r * p.pow(e))).collect();
        }
        ys.extend(roots);
        for y in ys {
            // Integer roots of x³ + a x + (b − y²)
            let c = self.b - y * y;
            let cubic = crate::poly::UniPoly::from_coeffs([c, self.a, 0, 1].map(Rational::from_int).to_vec());
            for x in cubic.rational_roots() {
                for y in if y == 0 { vec![0] } else { vec![y, -y] } {
                    let p = Some((x, Rational::from_int(y)));
                    if let Some(order) = self.order(&p)
                        && !out.iter().any(|(q, _)| *q == p)
                    {
                        out.push((p, order));
                    }
                }
            }
        }
        Ok(out)
    }
    /// Structure of the torsion group from the number of points of order 2.
    pub fn torsion_name(points: &[(Point, u32)]) -> String {
        let size = points.len();
        match points.iter().filter(|p| p.1 == 2).count() {
            3 => format!("\\mathbb{{Z}}/2 \\times \\mathbb{{Z}}/{}", size / 2),
            _ if size == 1 => "0".into(),
            _ => format!("\\mathbb{{Z}}/{size}"),
        }
    }
    /// Number of points over `F_p`, the point at infinity included.
    pub fn count(&self, p: u64) -> Result<u64, String> {
        if !crate::number_theory::is_prime(p) || p < 5 {
            return Err("p, 3'ten büyük bir asal olmalı".into());
        }
        if self.discriminant() % p as i128 == 0 {
            return Err(format!("Eğri {p} modunda tekil"));
        }
        if p > 20_000_000 {
            return Err("p en fazla 2·10⁷ olabilir".into());
        }
        let mut squares = vec![false; p as usize];
        for y in 1..=p / 2 {
            squares[(y * y % p) as usize] = true;
        }
        let reduce = |k: i128| k.rem_euclid(p as i128) as u64;
        let (a, b) = (reduce(self.a), reduce(self.b));
        let points: u64 = (0..p)
            .map(|x| {
                let s = ((x * x % p + a) % p * x + b) % p;
                if s == 0 { 1 } else if squares[s as usize] { 2 } else { 0 }
            })
            .sum();
        Ok(points + 1)
    }
}
