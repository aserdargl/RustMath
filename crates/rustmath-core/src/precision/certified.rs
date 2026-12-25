//! Closed intervals in units of 10^-p. All endpoint operations use integer
//! arithmetic. A failed enclosure never falls back to the heuristic evaluator.
use super::*;
mod special;
mod lambert;
mod polylog;
mod elliptic;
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
fn pi(s: &Z) -> Option<I> {
    let one = point(s.clone());
    Some(
        series(&one.over(&z(5)), Series::Atan, s)?
            .times(16)
            .add(&series(&one.over(&z(239)), Series::Atan, s)?.times(-4)),
    )
}
fn sqrt(x: &I, s: &Z) -> Option<I> {
    if x.0.is_negative() {
        return None;
    }
    Some(I(
        crate::bigint::integer_sqrt_floor(&(x.0.clone() * s.clone()))?,
        crate::bigint::integer_sqrt_floor(&(x.1.clone() * s.clone()))? + z(1),
    ))
}
// Scale v/s to v*s^2 before taking its cube root. Integer Newton
// iteration starts above the root and stops at the integer floor.
fn cbrt_point(v: &Z, s: &Z) -> Option<I> {
    if v.is_zero() {
        return Some(point(z(0)));
    }
    let n = v.abs() * s.clone() * s.clone();
    let mut x = z(10).pow((n.decimal_digits() as u32).div_ceil(3));
    loop {
        crate::limits::tick();
        let next = (z(2) * x.clone() + n.clone() / x.pow(2)) / z(3);
        if next >= x {
            break;
        }
        x = next;
    }
    let y = if x.pow(3) == n {
        point(x)
    } else {
        I(x.clone(), x + z(1))
    };
    Some(if v.is_negative() { y.neg() } else { y })
}

/// Enclosure of an increasing function from enclosures at the two endpoints.
fn increasing(x: &I, f: impl Fn(&Z) -> Option<I>) -> Option<I> {
    Some(I(f(&x.0)?.0, f(&x.1)?.1))
}
fn atan_point(v: &Z, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if v.abs() > *s {
        // atan v = ±π/2 − atan(1/v)
        let r = one.div(&point(v.clone()), s)?;
        let inner = increasing(&r, |w| atan_point(w, s))?;
        let half_pi = pi(s)?.over(&z(2));
        let side = if v.is_positive() { half_pi } else { half_pi.neg() };
        return Some(side.add(&inner.neg()));
    }
    // atan x = 2 atan(x / (1 + √(1 + x²))) until |x| ≤ 1/2.
    let mut x = point(v.clone());
    let mut k = 1i64;
    while x.norm() * z(2) > *s {
        let root = sqrt(&one.add(&x.mul(&x, s)), s)?;
        x = x.div(&one.add(&root), s)?;
        k *= 2;
        if k > 64 {
            return None;
        }
    }
    Some(series(&x, Series::Atan, s)?.times(k))
}
fn asin_point(v: &Z, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if v.abs() > *s {
        return None;
    }
    if v.abs() == *s {
        let h = pi(s)?.over(&z(2));
        return Some(if v.is_positive() { h } else { h.neg() });
    }
    let x = point(v.clone());
    let d = sqrt(&one.add(&x.mul(&x, s).neg()), s)?;
    increasing(&x.div(&d, s)?, |w| atan_point(w, s))
}
/// erf on a point by e^{−x²} Σ 2ⁿ x^{2n+1} / (1·3···(2n+1)), all terms positive for x > 0.
fn erf_point(v: &Z, s: &Z) -> Option<I> {
    if v.is_zero() {
        return Some(point(z(0)));
    }
    if v.is_negative() {
        return erf_point(&-v.clone(), s).map(|r| r.neg());
    }
    if *v > s.clone() * z(30) {
        return None;
    }
    let x = point(v.clone());
    let x2 = x.mul(&x, s);
    let mut t = x.clone();
    let mut sum = t.clone();
    for n in 1..=200_000i64 {
        t = t.mul(&x2, s).times(2).over(&z(2 * n + 1));
        sum = sum.add(&t);
        // ratio of the next terms 2x²/(2n+3) ≤ 1/2 ⇒ tail ≤ current term
        if x2.1.clone() * z(4) <= s.clone() * z(2 * n + 3) && t.1 <= z(4) {
            sum = sum.add(&I(z(0), t.1.clone() + z(4)));
            let factor = exp(&x2.neg(), s)?.mul(&point(s.clone()).times(2).div(&sqrt(&pi(s)?, s)?, s)?, s);
            let r = sum.mul(&factor, s);
            return Some(I(r.0.max(-s.clone()), r.1.min(s.clone())));
        }
    }
    None
}
/// Γ(x) for x > 0: γ(x, N) = exp(x ln N − N + ln S), S = Σ N^k / (x(x+1)···(x+k)),
/// plus the tail Γ(x, N) ≤ N^{x−1} e^{−N} / (1 − (x−1)/N). Reflection-free shift for x < 0.
fn gamma(x: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if !x.0.is_positive() {
        // Γ(x) = Γ(x + m) / (x(x+1)···(x+m−1))
        if x.1.clone() < -s.clone() * z(1000) {
            return None;
        }
        let mut den = one.clone();
        let mut y = x.clone();
        while !y.0.is_positive() {
            den = den.mul(&y, s);
            y = y.add(&one);
        }
        return gamma(&y, s)?.div(&den, s);
    }
    if x.1 > s.clone() * z(1000) {
        return None;
    }
    let p = s.decimal_digits() as i64;
    let xmax = (x.1.clone() / s.clone()).to_i128()? as i64 + 1;
    let n = p * 24 / 10 + 2 * xmax + 30;
    let big_n = one.times(n);
    let mut t = one.div(x, s)?;
    let mut sum = t.clone();
    for k in 1..=1_000_000i64 {
        t = t.mul(&big_n, s).div(&x.add(&one.times(k)), s)?;
        sum = sum.add(&t);
        if k >= 2 * n && t.1 <= z(4) {
            sum = sum.add(&I(z(0), t.1.clone() + z(4)));
            break;
        }
        if k == 1_000_000 {
            return None;
        }
    }
    let ln_n = ln(&big_n, s)?;
    let lower = exp(&x.mul(&ln_n, s).add(&big_n.neg()).add(&ln(&sum, s)?), s)?;
    // tail bound (n > 2x so 1/(1 − (x−1)/N) ≤ 2)
    let tail = exp(&x.add(&one.neg()).mul(&ln_n, s).add(&big_n.neg()), s)?.times(2);
    Some(lower.add(&I(z(0), tail.1 + z(4))))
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
        Var(v) if v == "pi" || v == "π" => pi(s)?,
        Var(v) if (v == "γ" || v == "euler_gamma") && !vars.contains_key(v) => special::euler_gamma(s)?,
        Factorial(a) => gamma(&run(a)?.add(&one), s)?,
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
                "sqrt" => sqrt(&x, s)?,
                "cbrt" => increasing(&x, |v| cbrt_point(v,s))?,
                "expm1" => exp(&x,s)?.add(&one.neg()),
                "log1p" => ln(&one.add(&x),s)?,
                "logistic" => one.div(&one.add(&exp(&x.neg(),s)?),s)?,
                "sinc" if x.0.is_zero() && x.1.is_zero() => one,
                "sinc" => trig(&x,s)?.0.div(&x,s)?,
                "normalcdf" => one.add(&increasing(&x.div(&sqrt(&one.times(2),s)?,s)?,|v| erf_point(v,s))?).over(&z(2)),
                "softplus" => ln(&one.add(&exp(&x, s)?), s)?,
                "logit" if x.0.is_positive() && x.1 < *s => ln(&x.div(&one.add(&x.neg()), s)?, s)?,
                "normalpdf" => exp(&x.mul(&x, s).neg().over(&z(2)), s)?
                    .div(&sqrt(&pi(s)?.times(2), s)?, s)?,
                "erfcx" => exp(&x.mul(&x, s), s)?.mul(
                    &one.add(&increasing(&x, |v| erf_point(v, s))?.neg()), s),
                "exp" => exp(&x, s)?,
                "ln" => ln(&x, s)?,
                "log" => ln(&x, s)?.div(&ln(&one.times(10), s)?, s)?,
                "sin" => trig(&x, s)?.0,
                "cos" => trig(&x, s)?.1,
                "tan" => {
                    let (a, b) = trig(&x, s)?;
                    a.div(&b, s)?
                }
                "cot" => {
                    let (a, b) = trig(&x, s)?;
                    b.div(&a, s)?
                }
                "sec" => one.div(&trig(&x, s)?.1, s)?,
                "csc" => one.div(&trig(&x, s)?.0, s)?,
                "arctan" | "atan" => increasing(&x, |v| atan_point(v, s))?,
                "arcsin" | "asin" => increasing(&x, |v| asin_point(v, s))?,
                "arccos" | "acos" => pi(s)?.over(&z(2)).add(&increasing(&x, |v| asin_point(v, s))?.neg()),
                "arccot" | "acot" => {
                    let a = increasing(&x, |v| atan_point(v, s))?;
                    if x.0.is_positive() { pi(s)?.over(&z(2)).add(&a.neg()) } else if x.1.is_negative() { pi(s)?.over(&z(2)).neg().add(&a.neg()) } else { return None }
                }
                "sinh" | "cosh" | "tanh" | "coth" | "sech" | "csch" => {
                    let (ep, em) = (exp(&x, s)?, exp(&x.neg(), s)?);
                    let sh = ep.add(&em.neg()).over(&z(2));
                    let ch = ep.add(&em).over(&z(2));
                    match f.as_str() {
                        "sinh" => sh,
                        "cosh" => ch,
                        "tanh" => sh.div(&ch, s)?,
                        "coth" => ch.div(&sh, s)?,
                        "sech" => one.div(&ch, s)?,
                        _ => one.div(&sh, s)?,
                    }
                }
                "arsinh" | "asinh" | "arcsinh" => {
                    // odd: asinh x = sign · ln(|x| + √(x² + 1))
                    let r = |v: &Z| -> Option<I> {
                        let a = point(v.abs());
                        let y = ln(&a.add(&sqrt(&a.mul(&a, s).add(&one), s)?), s)?;
                        Some(if v.is_negative() { y.neg() } else { y })
                    };
                    increasing(&x, r)?
                }
                "arcosh" | "acosh" | "arccosh" => {
                    if x.0 < *s {
                        return None;
                    }
                    ln(&x.add(&sqrt(&x.mul(&x, s).add(&one.neg()), s)?), s)?
                }
                "artanh" | "atanh" | "arctanh" => {
                    if x.norm() >= *s {
                        return None;
                    }
                    ln(&one.add(&x).div(&one.add(&x.neg()), s)?, s)?.over(&z(2))
                }
                "log2" => ln(&x, s)?.div(&ln(&one.times(2), s)?, s)?,
                "erf" => increasing(&x, |v| erf_point(v, s))?,
                "erfc" => one.add(&increasing(&x, |v| erf_point(v, s))?.neg()),
                "gamma" | "Gamma" => gamma(&x, s)?,
                "Si" => special::si(&x, s)?,
                "Ci" => special::ci(&x, s)?,
                "Ei" => special::ei(&x, s)?,
                "E1" | "E_1" => special::e1(&x, s)?,
                "li" => special::li(&x, s)?,
                "zeta" => special::zeta(&x, s)?,
                "elliptic_k" | "ellipk" | "K" | "EllipticK" | "ellipticK" => elliptic::complete(false, &x, s)?,
                "elliptic_e" | "ellipe" | "E" | "EllipticE" | "ellipticE" => elliptic::complete(true, &x, s)?,
                "lambertw" | "W" | "W_0" => lambert::w(0, a, &x, s)?,
                "W_-1" => lambert::w(-1, a, &x, s)?,
                "dilog" | "Li2" => polylog::li(&one.times(2), &x, s)?,
                other if other.starts_with("Li_") => {
                    let n = other[3..].parse::<i32>().ok()?;
                    polylog::li(&one.times(i64::from(n)), &x, s)?
                }
                "airy_ai" | "Ai" => special::airy(false, false, &x, s)?,
                "airy_ai_prime" => special::airy(false, true, &x, s)?,
                "airy_bi" | "Bi" => special::airy(true, false, &x, s)?,
                "airy_bi_prime" => special::airy(true, true, &x, s)?,
                // plain-text `J_0(x)`
                other => {
                    let (kind, n) = other.split_once('_')?;
                    if !matches!(kind, "J" | "Y" | "I" | "K") {
                        return None;
                    }
                    special::bessel(kind, &one.times(n.parse().ok()?), &x, s)?
                }
            }
        }
        CallMulti(f, args) => match (f.as_str(), args.as_slice()) {
            ("EllipticF" | "ellipticF" | "elliptic_f" | "F", [p,m]) =>
                elliptic::incomplete(elliptic::Kind::First, &run(p)?, &run(m)?, s)?,
            ("EllipticE" | "ellipticE" | "elliptic_e_inc" | "E", [p,m]) =>
                elliptic::incomplete(elliptic::Kind::Second, &run(p)?, &run(m)?, s)?,
            ("EllipticPi" | "ellipticPi" | "elliptic_pi" | "Pi", [n,m]) =>
                elliptic::third(&run(n)?, &run(m)?, s)?,
            ("EllipticPi" | "ellipticPi" | "elliptic_pi" | "Pi", [n,p,m]) =>
                elliptic::incomplete(elliptic::Kind::Third(&run(n)?), &run(p)?, &run(m)?, s)?,
            ("sn" | "cn" | "dn", [u,m]) => {
                let (sn,cn,dn) = elliptic::jacobi(&run(u)?, &run(m)?, s)?;
                match f.as_str() { "sn" => sn, "cn" => cn, _ => dn }
            }
            ("lambertw" | "W", [k, x]) => lambert::w(special::as_integer(&run(k)?,s)?, x, &run(x)?, s)?,
            ("polylog" | "Li", [n, x]) => {
                crate::eval_exact_big_rational(n, vars)?;
                polylog::li(&run(n)?, &run(x)?, s)?
            }
            ("log", [x, base]) => ln(&run(x)?, s)?.div(&ln(&run(base)?, s)?, s)?,
            ("atan2", [y, x]) => {
                let (yv, xv) = (run(y)?, run(x)?);
                if xv.0.is_positive() {
                    increasing(&yv.div(&xv, s)?, |v| atan_point(v, s))?
                } else if yv.0.is_positive() || yv.1.is_negative() {
                    let half = pi(s)?.over(&z(2));
                    let axis = if yv.0.is_positive() { half } else { half.neg() };
                    axis.add(&increasing(&xv.div(&yv, s)?, |v| atan_point(v, s))?.neg())
                } else if xv.1.is_negative() && yv.0.is_zero() && yv.1.is_zero() {
                    pi(s)?
                } else {
                    return None;
                }
            }
            ("bessel_j" | "besselj" | "J", [n, x]) => special::bessel("J", &run(n)?, &run(x)?, s)?,
            ("bessel_y" | "bessely" | "Y", [n, x]) => special::bessel("Y", &run(n)?, &run(x)?, s)?,
            ("bessel_i" | "besseli" | "I", [n, x]) => special::bessel("I", &run(n)?, &run(x)?, s)?,
            ("bessel_k" | "besselk" | "K", [n, x]) => special::bessel("K", &run(n)?, &run(x)?, s)?,
            ("hypot", [a, b]) => {
                let (a, b) = (run(a)?, run(b)?);
                sqrt(&a.mul(&a, s).abs().add(&b.mul(&b, s).abs()), s)?
            }
            ("beta" | "B", [a, b]) => {
                let (a, b) = (run(a)?, run(b)?);
                gamma(&a, s)?.mul(&gamma(&b, s)?, s).div(&gamma(&a.add(&b), s)?, s)?
            }
            _ => return None,
        },
        _ => return None,
    })
}
pub(super) fn rounded(
    expr: &Expr,
    vars: &HashMap<String, BigRational>,
    digits: u32,
    mode: Rounding,
) -> Result<String, String> {
    traced(expr, vars, digits, mode, &mut Vec::new())
}
pub(super) fn traced(
    expr: &Expr,
    vars: &HashMap<String, BigRational>,
    digits: u32,
    mode: Rounding,
    attempts: &mut Vec<u32>,
) -> Result<String, String> {
    for guard in [16, 32, 64, 128, 256] {
        crate::limits::tick();
        attempts.push(digits + guard);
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
