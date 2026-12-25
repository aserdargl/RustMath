use super::*;

/// A distinct real zero, indexed from one in increasing order. The
/// square-free defining polynomial need not be irreducible.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RealAlgebraic {
    polynomial: P,
    index: usize,
    interval: (R, R),
}
impl RealAlgebraic {
    pub fn roots(p: &P) -> Option<Vec<Self>> {
        if p.is_zero() || p.degree() > 32 {
            return None;
        }
        if p.degree() == 0 {
            return Some(vec![]);
        }
        let square = p.div_rem(&p.gcd(&p.derivative()?)?)?.0.monic()?;
        Some(
            exact::isolate(&square, None)?
                .into_iter()
                .enumerate()
                .map(|(i, interval)| Self {
                    polynomial: square.clone(),
                    index: i + 1,
                    interval,
                })
                .collect(),
        )
    }
    pub fn index(&self) -> usize {
        self.index
    }
    pub fn interval(&self) -> (R, R) {
        self.interval
    }
    pub fn polynomial(&self) -> &P {
        &self.polynomial
    }
    pub fn approximate(&self) -> Option<f64> {
        use rm::BigRational as Big;
        let (mut l, mut h) = self.interval;
        if l == h {
            return Some(l.to_f64());
        }
        // Each isolated zero of the square-free polynomial changes sign.
        // Keep Horner products exact even after the dyadic denominator grows.
        let sign = |at| {
            let x = Big::from_rational(at);
            self.polynomial
                .coeffs
                .iter()
                .rev()
                .fold(Big::from_rational(R::from_int(0)), |v, &c| {
                    v * x.clone() + Big::from_rational(c)
                })
                .signum()
        };
        let left = sign(l);
        for _ in 0..100 {
            if l.to_f64() == h.to_f64() {
                break;
            }
            let m = ((l + h)? / R::from_int(2))?;
            match sign(m) {
                0 => return Some(m.to_f64()),
                s if s == left => l = m,
                _ => h = m,
            }
        }
        Some(l.to_f64().midpoint(h.to_f64()))
    }
    /// Exact sign of g(alpha). A common root is detected first. Otherwise
    /// interval Horner evaluation eventually separates the result from 0.
    pub fn sign_of(&self, g: &P) -> Option<i128> {
        if g.is_zero() {
            return Some(0);
        }
        let (mut l, mut h) = self.interval;
        if l == h {
            return Some(g.eval_rational(l)?.signum());
        }
        let d = self.polynomial.gcd(g)?;
        if d.eval_rational(l)?.signum() != d.eval_rational(h)?.signum() {
            return Some(0);
        }
        let left = self.polynomial.eval_rational(l)?.signum();
        for _ in 0..96 {
            let (mut lo, mut hi) = (R::from_int(0), R::from_int(0));
            for &c in g.coeffs.iter().rev() {
                let products = [(lo * l)?, (lo * h)?, (hi * l)?, (hi * h)?];
                lo = (*products.iter().min()? + c)?;
                hi = (*products.iter().max()? + c)?;
            }
            if lo.signum() > 0 {
                return Some(1);
            }
            if hi.signum() < 0 {
                return Some(-1);
            }
            let m = ((l + h)? / R::from_int(2))?;
            let sign = self.polynomial.eval_rational(m)?.signum();
            if sign == 0 {
                return Some(g.eval_rational(m)?.signum());
            }
            if sign == left { l = m } else { h = m }
        }
        None
    }
    pub(super) fn label(&self, v: &str) -> String {
        let (l, h) = self.interval;
        if l == h {
            l.to_string()
        } else {
            format!(
                "RootOf({},{v},{})",
                tex(&self.polynomial.to_expr(v)),
                self.index
            )
        }
    }
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    let &[s, v, k] = args else {
        return Err(syntax());
    };
    let p = polynomial(s, v)?;
    if p.is_zero() {
        return Err(syntax());
    }
    let i = k
        .parse::<usize>()
        .ok()
        .and_then(|k| k.checked_sub(1))
        .ok_or_else(syntax)?;
    let roots = RealAlgebraic::roots(&p).ok_or_else(limit)?;
    let root = roots
        .get(i)
        .ok_or_else(|| fail(Reason::Domain, "Gerçel kök indisi aralık dışında"))?;
    let (l, h) = root.interval();
    let label = root.label(v);
    a.variable = v.into();
    a.root_intervals.push([l.to_string(), h.to_string()]);
    a.components.push(
        root.polynomial()
            .coeffs
            .iter()
            .map(ToString::to_string)
            .collect(),
    );
    a.value = root.approximate();
    if let Some(re) = a.value {
        a.roots.push(Root {
            re,
            im: 0.,
            exact: Some(label.clone()),
            residual: p.eval_f64(re).abs(),
        });
    }
    a.step("Karesiz polinom ve artan sırada Sturm kök aralığı");
    a.success(label, Evidence::Exact);
    Ok(())
}
