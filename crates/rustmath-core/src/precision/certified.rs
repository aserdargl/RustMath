//! Closed intervals in units of 10^-p. All endpoint operations use integer
//! arithmetic. A failed enclosure never falls back to the heuristic evaluator.
use super::*;
type Z = BigInt;
fn z(n: i64) -> Z {
    Z::from_i64(n)
}
#[derive(Clone)]
struct I(Z, Z);
fn point(n: Z) -> I {
    I(n.clone(), n)
}
fn floor(a: Z, b: &Z) -> Z {
    let (q, r) = a.div_rem(b).unwrap();
    if !r.is_zero() && r.is_negative() != b.is_negative() {
        q - z(1)
    } else {
        q
    }
}
fn ceil(a: Z, b: &Z) -> Z {
    -floor(-a, b)
}
impl I {
    fn neg(&self) -> Self {
        I(-self.1.clone(), -self.0.clone())
    }
    fn add(&self, b: &Self) -> Self {
        I(self.0.clone() + b.0.clone(), self.1.clone() + b.1.clone())
    }
    fn norm(&self) -> Z {
        self.0.abs().max(self.1.abs())
    }
    fn times(&self, n: i64) -> Self {
        if n < 0 {
            return self.neg().times(-n);
        }
        I(self.0.clone() * z(n), self.1.clone() * z(n))
    }
    fn over(&self, n: &Z) -> Self {
        debug_assert!(n.is_positive());
        I(floor(self.0.clone(), n), ceil(self.1.clone(), n))
    }
    fn corners<'a>(&'a self, b: &'a Self) -> [(&'a Z, &'a Z); 4] {
        [
            (&self.0, &b.0),
            (&self.0, &b.1),
            (&self.1, &b.0),
            (&self.1, &b.1),
        ]
    }
    fn mul(&self, b: &Self, s: &Z) -> Self {
        let a = self.corners(b).map(|(x, y)| x.clone() * y.clone());
        I(
            a.iter().min().unwrap().clone(),
            a.into_iter().max().unwrap(),
        )
        .over(s)
    }
    fn div(&self, b: &Self, s: &Z) -> Option<Self> {
        if b.0 <= z(0) && b.1 >= z(0) {
            return None;
        }
        let a = self.corners(b);
        Some(I(
            a.iter()
                .map(|(x, y)| floor((*x).clone() * s.clone(), y))
                .min()?,
            a.iter()
                .map(|(x, y)| ceil((*x).clone() * s.clone(), y))
                .max()?,
        ))
    }
    fn abs(&self) -> Self {
        I(
            if self.0 <= z(0) && self.1 >= z(0) {
                z(0)
            } else {
                self.0.abs().min(self.1.abs())
            },
            self.norm(),
        )
    }
}
#[derive(Clone, Copy)]
enum Series {
    Exp,
    Sin,
    Cos,
    Atanh,
    Atan,
}
// After reduction |x| <= 1/2. Successive terms shrink by at least
// a factor of two, so the omitted tail is bounded by the last term.
fn series(x: &I, k: Series, s: &Z) -> Option<I> {
    use Series::*;
    if x.norm() * z(2) > *s {
        return None;
    }
    let mut t = match k {
        Exp | Cos => point(s.clone()),
        _ => x.clone(),
    };
    let mut sum = t.clone();
    let sq = x.mul(x, s);
    for j in 1..=10000i64 {
        let n = 2 * j;
        t = match k {
            Exp => t.mul(x, s).over(&z(j)),
            Sin => t.mul(&sq, s).neg().over(&z(n * (n + 1))),
            Cos => t.mul(&sq, s).neg().over(&z(n * (n - 1))),
            Atanh | Atan => {
                let u = t.mul(&sq, s).times(n - 1).over(&z(n + 1));
                if matches!(k, Atan) { u.neg() } else { u }
            }
        };
        sum = sum.add(&t);
        if t.norm() <= z(4) {
            return Some(sum.add(&I(z(-4), z(4))));
        }
    }
    None
}
fn reduce(x: &I, s: &Z) -> Option<(I, usize)> {
    let mut v = x.clone();
    for n in 0..=256 {
        if v.norm() * z(2) <= *s {
            return Some((v, n));
        }
        v = v.over(&z(2))
    }
    None
}
fn exp(x: &I, s: &Z) -> Option<I> {
    if x.norm() > s.clone() * z(10000) {
        return None;
    }
    let (v, n) = reduce(x, s)?;
    let mut y = series(&v, Series::Exp, s)?;
    for _ in 0..n {
        y = y.mul(&y, s)
    }
    Some(y)
}
fn trig(x: &I, s: &Z) -> Option<(I, I)> {
    let (v, n) = reduce(x, s)?;
    let mut a = series(&v, Series::Sin, s)?;
    let mut b = series(&v, Series::Cos, s)?;
    for _ in 0..n {
        (a, b) = (a.mul(&b, s).times(2), b.mul(&b, s).add(&a.mul(&a, s).neg()));
        // Intersect with the known range before the next doubling.
        for t in [&mut a, &mut b] {
            t.0 = t.0.clone().max(-s.clone());
            t.1 = t.1.clone().min(s.clone());
        }
    }
    Some((a, b))
}
fn ln(x: &I, s: &Z) -> Option<I> {
    if !x.0.is_positive() {
        return None;
    }
    let one = point(s.clone());
    let ln2 = series(&one.over(&z(3)), Series::Atanh, s)?.times(2);
    let endpoint = |v: &Z| -> Option<I> {
        let mut y = point(v.clone());
        let mut k = 0i64;
        while y.0 < *s {
            y = y.times(2);
            k -= 1;
        }
        while y.0 >= s.clone() * z(2) {
            y = y.over(&z(2));
            k += 1;
        }
        let t = y.add(&one.neg()).div(&y.add(&one), s)?;
        Some(series(&t, Series::Atanh, s)?.times(2).add(&ln2.times(k)))
    };
    Some(I(endpoint(&x.0)?.0, endpoint(&x.1)?.1))
}
fn eval(e: &Expr, vars: &HashMap<String, BigRational>, s: &Z) -> Option<I> {
    use Expr::*;
    let one = point(s.clone());
    if let Some(r) = crate::eval_exact_big_rational(e, vars) {
        return Some(point(r.num * s.clone()).over(&r.den));
    }
    let run = |arg| eval(arg, vars, s);
    Some(match e {
        Var(v) if v == "e" => exp(&one, s)?,
        Var(v) if v == "pi" || v == "π" => series(&one.over(&z(5)), Series::Atan, s)?
            .times(16)
            .add(&series(&one.over(&z(239)), Series::Atan, s)?.times(-4)),
        Neg(a) => run(a)?.neg(),
        Abs(a) => run(a)?.abs(),
        Add(a, b) => run(a)?.add(&run(b)?),
        Sub(a, b) => run(a)?.add(&run(b)?.neg()),
        Mul(a, b) => run(a)?.mul(&run(b)?, s),
        Div(a, b) => run(a)?.div(&run(b)?, s)?,
        Pow(a, b) => {
            let mut x = run(a)?;
            if let Some(p) = crate::eval_exact_big_rational(b, vars).filter(|p| p.is_integer()) {
                let n = p.num.to_i128()?;
                let mut k = n.unsigned_abs();
                if k > 10000 {
                    return None;
                }
                let mut y = one.clone();
                while k > 0 {
                    if x.norm().decimal_digits() > 20000 {
                        return None;
                    }
                    if k % 2 == 1 {
                        y = y.mul(&x, s)
                    }
                    k /= 2;
                    if k > 0 {
                        x = x.mul(&x, s)
                    }
                }
                if n < 0 { one.div(&y, s)? } else { y }
            } else if x.1.is_negative() {
                let exponent = crate::eval_exact_big_rational(b, vars)?;
                if (exponent.den % z(2)).is_zero() {
                    return None;
                }
                let y = exp(&ln(&x.neg(), s)?.mul(&run(b)?, s), s)?;
                if (exponent.num % z(2)).is_zero() {
                    y
                } else {
                    y.neg()
                }
            } else if x.0.is_zero() && x.1.is_zero() && run(b)?.0.is_positive() {
                point(z(0))
            } else {
                exp(&ln(&x, s)?.mul(&run(b)?, s), s)?
            }
        }
        Call(f, a) => {
            let x = run(a)?;
            match f.as_str() {
                "abs" => x.abs(),
                "sqrt" => I(
                    crate::bigint::integer_sqrt_floor(&(x.0 * s.clone()))?,
                    crate::bigint::integer_sqrt_floor(&(x.1 * s.clone()))? + z(1),
                ),
                "exp" => exp(&x, s)?,
                "ln" => ln(&x, s)?,
                "log" => ln(&x, s)?.div(&ln(&one.times(10), s)?, s)?,
                "sin" => trig(&x, s)?.0,
                "cos" => trig(&x, s)?.1,
                "tan" => {
                    let (a, b) = trig(&x, s)?;
                    a.div(&b, s)?
                }
                _ => return None,
            }
        }
        _ => return None,
    })
}
pub(super) fn rounded(
    expr: &Expr,
    vars: &HashMap<String, BigRational>,
    digits: u32,
    mode: Rounding,
) -> Result<String, String> {
    for guard in [16, 32, 64, 128, 256] {
        let s = z(10).pow(digits + guard);
        if let Some(I(l, h)) = eval(expr, vars, &s) {
            let round = |v| {
                round_ratio(
                    BigRational {
                        num: v,
                        den: s.clone(),
                    },
                    digits,
                    mode,
                )
            };
            let a = round(l);
            if a == round(h) {
                return Ok(a);
            }
        }
    }
    Err("Yuvarlama doğrulanamadı: tanım kümesi, desteklenmeyen ifade veya hassasiyet sınırı".into())
}
