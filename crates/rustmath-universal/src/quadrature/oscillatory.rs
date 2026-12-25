use super::*;
use numerics::tape::Tape;
use rm::{Complex as C, Interval as I};
fn count(s: &str) -> Run<usize> {
    s.parse()
        .ok()
        .filter(|k| (1..=4096).contains(k))
        .ok_or_else(syntax)
}
// Integrate the panel interpolant on [-1,1] against exp(i theta t).
fn filon([a, b, c]: [f64; 3], t: f64) -> C {
    let (s, d) = t.sin_cos();
    let j0 = 2. * s / t;
    let j1 = (j0 - 2. * d) / t;
    let j2 = j0 - 2. * j1 / t;
    C::new(a * j0 + c * j2, b * j1)
}
// Solve u' + i theta u = a+b t+c t² by backward substitution.
fn levin([a, b, c]: [f64; 3], theta: f64) -> C {
    let z = C::new(0., theta);
    let h = C::from_real(c) / z;
    let g = (C::from_real(b) - h - h) / z;
    let f = (C::from_real(a) - g) / z;
    (f + g + h) * z.exp() - (f - g + h) * (-z).exp()
}
// A pole between interpolation nodes must not be reported as an ordinary integral.
fn regular(e: &Expr, v: &str, b: I) -> Run {
    use Expr::*;
    let range =
        |x: &Expr| -> Run<I> { Ok(Tape::from_expr(x, &[v.into()])?.interval(&[b], None)?.0) };
    match e {
        Div(l, r) => {
            if range(r)?.contains_zero() {
                return Err(domain());
            }
            regular(l, v, b)?
        }
        Pow(x, y) => {
            if rm::eval_exact_rational(y, &HashMap::new()).is_some_and(|r| r.signum() < 0)
                && range(x)?.contains_zero()
            {
                return Err(domain());
            }
            regular(x, v, b)?
        }
        Add(l, r) | Sub(l, r) | Mul(l, r) => {
            regular(l, v, b)?;
            regular(r, v, b)?
        }
        Call(f, x) if f == "ln" => {
            if range(x)?.lo <= 0. {
                return Err(domain());
            }
        }
        Call(f, x) if f == "sqrt" => {
            if range(x)?.lo < 0. {
                return Err(domain());
            }
        }
        Neg(x) | Call(_, x) => regular(x, v, b)?,
        _ => {}
    }
    Ok(())
}
pub(super) fn wave(
    method: &str,
    s: &str,
    v: &str,
    [l, h, w]: [f64; 3],
    k: &str,
    a: &mut Answer,
) -> Run {
    var(v)?;
    let n = count(k)?;
    let expr = parse(s)?;
    let f = Tape::from_expr(&expr, &[v.into()])?;
    regular(&expr, v, I::new(l, h).ok_or_else(domain)?)?;
    let calc = |panels: usize| -> Run<C> {
        let d = (h - l) / (2. * panels as f64);
        let t = w * d;
        if d <= 0. || t.abs() < 0.05 || !t.is_finite() || w.abs() * l.abs().max(h.abs()) > 1e12 {
            return Err(domain());
        }
        let mut sum = C::ZERO;
        for i in 0..panels {
            rm::limits::tick();
            let m = l + (2 * i + 1) as f64 * d;
            let (x, y, z) = (f.value(&[m - d])?, f.value(&[m])?, f.value(&[m + d])?);
            let p = [y, (z - x) / 2., (z + x) / 2. - y];
            let integral = if method == "filon" {
                filon(p, t)
            } else {
                levin(p, t)
            };
            sum = sum + integral * C::new(0., w * m).exp() * C::from_real(d)
        }
        if !sum.is_finite() {
            return Err(domain());
        }
        Ok(sum)
    };
    let coarse = calc(n)?;
    let value = calc(2 * n)?;
    let error = (value - coarse).abs();
    if !error.is_finite() {
        return Err(domain());
    }
    a.estimated_error = Some(error);
    a.components
        .push(vec![value.re.to_string(), value.im.to_string()]);
    a.success(format!("{}{:+}i", value.re, value.im), Evidence::Numeric);
    Ok(())
}
fn point(x: f64) -> I {
    I { lo: x, hi: x }
}
fn checked(y: I) -> Run<I> {
    if !y.lo.is_finite() || !y.hi.is_finite() || y.lo > y.hi {
        return Err(domain());
    }
    Ok(y)
}
fn panel(f: &Tape, b: I) -> Run<I> {
    let m = point(b.midpoint());
    let width = checked(point(b.hi).sub(point(b.lo)))?;
    let mut range = checked(f.interval(&[b], None)?.0.mul(width))?;
    // Integrate the mean-value form on either side separately. The midpoint
    // need not be the exact arithmetic mean of the two floating-point bounds.
    if let Ok((_, d)) = f.interval(&[b], Some(0)) {
        let value = f.interval(&[m], None)?.0;
        let left = checked(m.sub(point(b.lo)))?;
        let right = checked(point(b.hi).sub(m))?;
        let plus = checked(right.mul(right))?.mul(point(0.5));
        let minus = checked(left.mul(left))?.mul(point(0.5));
        let center = checked(value.mul(width))?;
        let y = checked(
            center
                .add(checked(d.mul(plus))?)
                .sub(checked(d.mul(minus))?),
        )?;
        range.lo = range.lo.max(y.lo);
        range.hi = range.hi.min(y.hi);
    }
    checked(range)
}
pub(super) fn cert(s: &str, v: &str, l: f64, h: f64, k: &str, a: &mut Answer) -> Run {
    var(v)?;
    let n = count(k)?;
    if l >= h || !(h - l).is_finite() {
        return Err(domain());
    }
    let f = Tape::new(s, &[v.into()])?;
    let mut sum = point(0.);
    let mut left = l;
    for i in 1..=n {
        let right = if i == n {
            h
        } else {
            l + (h - l) * (i as f64 / n as f64)
        };
        if right <= left || right > h {
            return Err(domain());
        }
        sum = checked(sum.add(panel(
            &f,
            I {
                lo: left,
                hi: right,
            },
        )?))?;
        left = right;
    }
    let mid = sum.midpoint();
    let err = (mid - sum.lo).max(sum.hi - mid).next_up();
    if !err.is_finite() {
        return Err(domain());
    }
    a.enclosure = Some([sum.lo, sum.hi]);
    a.estimated_error = Some(err);
    a.value = Some(mid);
    a.assurance
        .checks
        .push("outward interval integration on binary64 input, mean-value remainder".into());
    a.success(format!("[{}, {}]", sum.lo, sum.hi), Evidence::Certified);
    Ok(())
}
