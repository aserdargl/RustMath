//! Numerical inversion for real causal transforms. The two quadratures have
//! different aliasing and truncation errors. Their agreement is a diagnostic,
//! not a certified enclosure.
use super::{
    Complex, Expr, FloatPoly, HashMap, PI, eval, eval_complex, eval_const_real,
    extract_laplace_delay, has_var, inverse_laplace, polynomial_roots_complex, resolve_input_var,
};
use Expr::*;
mod branches;
mod delays;
mod spectral;

const UNSUPPORTED: &str = "Ters Laplace için kutuplar veya azalma belirlenemedi";
const DECAY: &str = "Dönüşüm sonsuzda azalmıyor (Dirac delta içerebilir)";
const DISAGREE: &str = "Ters Laplace yöntemleri istenen toleransta uyuşmadı";

/// Numerical inverse and a non-rigorous absolute error estimate.
#[derive(Clone, Copy, Debug)]
pub struct InverseLaplaceEstimate {
    /// Function value at the requested positive time.
    pub value: f64,
    /// Largest quadrature discrepancy or estimated roundoff.
    pub error_estimate: f64,
}

/// Use the finite delay expansion when available, otherwise try symbolic
/// inversion followed by checked numerical inversion.
pub fn inverse_laplace_at(
    f: &Expr,
    s: &str,
    t_name: &str,
    t_value: f64,
    params: &HashMap<String, f64>,
) -> Result<f64, String> {
    let (f, s) = prepare(f, s, t_name, t_value, params)?;
    if let Some(result) = super::expansion::evaluate(&f, &s, t_value) {
        return result.map(|v| v.value);
    }
    if let Ok(exact) = inverse_laplace(&f, &s, t_name)
        && let Ok(value) = eval(&exact, &HashMap::from([(t_name.to_owned(), t_value)]))
        && value.is_finite()
    {
        return Ok(value);
    }
    Ok(invert(&f, &s, t_value)?.value)
}

/// Invert a real causal transform by a locally finite delay expansion
/// (refusing jump points), or by a parabolic Bromwich contour and an
/// Euler-accelerated vertical line. Require agreement within 2e-8 (absolute
/// below unit magnitude, relative otherwise). Positive time only. Extracts
/// pure delays before integration and rejects impulses and unresolved poles.
pub fn inverse_laplace_numeric(
    f: &Expr,
    s: &str,
    t_name: &str,
    t_value: f64,
    params: &HashMap<String, f64>,
) -> Result<InverseLaplaceEstimate, String> {
    let (f, s) = prepare(f, s, t_name, t_value, params)?;
    invert(&f, &s, t_value)
}

fn prepare(
    f: &Expr,
    s: &str,
    t_name: &str,
    t: f64,
    params: &HashMap<String, f64>,
) -> Result<(Expr, String), String> {
    if !t.is_finite() || t <= 0. {
        return Err("Ters Laplace için t sonlu ve pozitif olmalıdır".into());
    }
    let s = resolve_input_var(f, s);
    if s.is_empty()
        || t_name.trim().is_empty()
        || s == t_name
        || has_var(f, t_name)
        || params.contains_key(&s)
        || params.contains_key(t_name)
    {
        return Err("Dönüşüm değişkenleri farklı ve serbest olmalıdır".into());
    }
    crate::evaluation_scope::check_bindings(params)?;
    if params.values().any(|v| !v.is_finite()) {
        return Err("Parametre sonlu olmalıdır".into());
    }
    let values: Vec<_> = params.iter().map(|(k, v)| (k.as_str(), Num(*v))).collect();
    let refs: Vec<_> = values.iter().map(|(k, v)| (*k, v)).collect();
    let f = super::expansion::implicit_calls(&crate::substitute_many(f, &refs), &s);
    let mut vars = std::collections::BTreeSet::new();
    crate::cas::collect_vars(&f, &mut vars);
    if let Some(v) = vars
        .iter()
        .find(|v| **v != s && !matches!(v.as_str(), "e" | "pi" | "π" | "tau" | "τ"))
    {
        return Err(format!("Eksik veya gerçel olmayan parametre: {v}"));
    }
    // The formula and LaTeX parsers can represent the same exponential
    // as exp(u) or e^u. Use one representation for singularity analysis.
    fn normalize(e: &Expr, s: &str) -> Expr {
        if s != "e"
            && let Pow(a, b) = e
            && matches!(a.as_ref(),Var(v) if v=="e")
        {
            return Call("exp".into(), Box::new(normalize(b, s)));
        }
        // In plain formulas s(...) can parse as a call. In the
        // transform, s is the explicitly declared scalar variable.
        if let Call(name, a) = e
            && name == s
            && has_var(a, s)
        {
            return Mul(Box::new(Var(s.into())), Box::new(normalize(a, s)));
        }
        e.map_children(&mut |v| normalize(v, s))
    }
    Ok((normalize(&f, &s), s))
}

#[derive(Default)]
struct Bounds {
    right: f64,
    frequency: f64,
}

impl Bounds {
    // Inspect polynomial factors separately so repeated factors and very
    // different frequency scales do not force a high-degree root solve.
    fn zeros(&mut self, e: &Expr, s: &str) -> Option<()> {
        if !has_var(e, s) {
            return (eval_const_real(e)? != 0.).then_some(());
        }
        match e {
            Mul(a, b) | Div(a, b) => {
                self.zeros(a, s)?;
                return self.zeros(b, s);
            }
            Neg(a) | Pow(a, _) => return self.zeros(a, s),
            Call(f, a) if f == "sqrt" => return self.zeros(a, s),
            Call(f, a) if hyperbolic(f).is_some() => {
                let k = self.root_scale(a, s)?;
                return (k != 0. || matches!(f.as_str(), "cosh" | "sech")).then_some(());
            }
            Call(f, _) if f == "exp" => return Some(()),
            Call(f, a) if matches!(f.as_str(), "ln" | "log" | "log2" | "log10") => {
                return self.log_zeros(a, s);
            }
            Add(a, b) | Sub(a, b) => {
                // A positive sum of shifted powers with exponents in (0,1]
                // has positive real part to the right of their branch points.
                if matches!(e, Add(..)) && sector(a, s, self.right) && sector(b, s, self.right) {
                    return Some(());
                }
                // (a*s+b)^p = c, on the principal sheet.
                let (power, c) = if !has_var(b, s) {
                    (
                        a,
                        Some(if matches!(e, Add(..)) {
                            -eval_const_real(b)?
                        } else {
                            eval_const_real(b)?
                        }),
                    )
                } else if !has_var(a, s) {
                    (
                        b,
                        Some(if matches!(e, Add(..)) {
                            -eval_const_real(a)?
                        } else {
                            eval_const_real(a)?
                        }),
                    )
                } else {
                    (a, None)
                };
                if let Some(c) = c
                    && let Some((base, p)) = fractional_power(power)
                    && p > 0.
                    && p <= 64.
                    && let Some((slope, offset)) = linear(base, s)
                {
                    let radius = c.abs().powf(p.recip());
                    for k in -32..=32 {
                        let angle = (2. * k as f64 + if c < 0. { 1. } else { 0. }) * PI / p;
                        if angle.abs() <= PI {
                            self.right = self.right.max((radius * angle.cos() - offset) / slope);
                            self.frequency = self.frequency.max(radius * angle.sin().abs() / slope);
                        }
                    }
                    return Some(());
                }
            }
            _ => {}
        }
        let poly = polynomial(e, s)?;
        if poly.degree() == 1 {
            self.right = self.right.max(-poly.coeffs[0] / poly.leading_coeff());
            return Some(());
        }
        self.roots(&poly.coeffs)
    }

    // Leading growth exp(k sqrt(s)) s^d along the positive axis, up to
    // logarithmic factors. Keep k separate: the exponential growth of
    // a hyperbolic numerator may be cancelled by its denominator.
    fn order(&mut self, e: &Expr, s: &str) -> Option<f64> {
        let (k, d) = self.growth(e, s)?;
        if !k.is_finite() || d.is_nan() {
            return None;
        }
        Some(if k > 0. {
            f64::INFINITY
        } else if k < 0. {
            f64::NEG_INFINITY
        } else {
            d
        })
    }

    fn root_scale(&mut self, e: &Expr, s: &str) -> Option<f64> {
        // For z = c sqrt(a*s+b), a>0, the branch point and every
        // preimage of an imaginary sinh/cosh zero lie on (-inf,-b/a].
        let (c, p) = scaled_power(e, s)?;
        let (base, 0.5) = fractional_power(p)? else {
            return None;
        };
        let (a, b) = linear(base, s)?;
        self.right = self.right.max(-b / a);
        Some(c * a.sqrt())
    }

    fn growth(&mut self, e: &Expr, s: &str) -> Option<(f64, f64)> {
        if !has_var(e, s) {
            eval_const_real(e)?;
            return Some((0., 0.));
        }
        Some(match e {
            Var(v) if v == s => (0., 1.),
            Neg(a) => self.growth(a, s)?,
            Add(a, b) | Sub(a, b) => {
                let (l, r) = (self.growth(a, s)?, self.growth(b, s)?);
                if l.0 == r.0 {
                    (l.0, l.1.max(r.1))
                } else if l.0 > r.0 {
                    l
                } else {
                    r
                }
            }
            Mul(a, b) | Div(a, b) => {
                let (l, r) = (self.growth(a, s)?, self.growth(b, s)?);
                if matches!(e, Div(..)) {
                    self.zeros(b, s)?;
                    (l.0 - r.0, l.1 - r.1)
                } else {
                    (l.0 + r.0, l.1 + r.1)
                }
            }
            Pow(a, b) if !has_var(b, s) => {
                let p = eval_const_real(b)?;
                if p.abs() > 64. {
                    return None;
                }
                let (k, d) = self.growth(a, s)?;
                if p < 0. || p.fract() != 0. {
                    self.zeros(a, s)?
                }
                (p * k, p * d)
            }
            Call(f, a) if let Some(sign) = hyperbolic(f) => {
                let k = self.root_scale(a, s)?;
                if k == 0. && matches!(f.as_str(), "coth" | "csch") {
                    return None;
                }
                (sign * k.abs(), 0.)
            }
            Call(f, a) if matches!(f.as_str(), "ln" | "log" | "log2" | "log10" | "sqrt") => {
                let (k, d) = self.growth(a, s)?;
                if f != "sqrt" && k != 0. {
                    return None;
                }
                if f != "sqrt" && d == 0. {
                    return Some((0., self.log_order(a, s)?));
                }
                self.zeros(a, s)?;
                if f == "sqrt" {
                    (k / 2., d / 2.)
                } else {
                    (0., 0.)
                }
            }
            Call(f, a) if matches!(f.as_str(), "arctan" | "atan") => {
                self.order(a, s)?;
                (0., self.atan_order(a, s)?)
            }
            Call(f, a) if f == "exp" => {
                let d = self.order(a, s)?;
                if d < 0. || (d == 0. && branches::bounded_ratio(a, s)) {
                    (0., 0.)
                } else if d == 0.5 {
                    (self.root_scale(a, s)?, 0.)
                } else if d > 0. && d < 1. && decaying_exponent(a, s, 1.) {
                    (0., f64::NEG_INFINITY)
                } else {
                    return None;
                }
            }
            _ => return None,
        })
    }
}

fn hyperbolic(name: &str) -> Option<f64> {
    match name {
        "sinh" | "cosh" => Some(1.),
        "sech" | "csch" => Some(-1.),
        "tanh" | "coth" => Some(0.),
        _ => None,
    }
}

fn scaled_power<'a>(e: &'a Expr, s: &str) -> Option<(f64, &'a Expr)> {
    let (scalar, arg) = match e {
        Neg(v) => (-1., v),
        Mul(a, b) if !has_var(a, s) => (eval_const_real(a)?, b),
        Mul(a, b) if !has_var(b, s) => (eval_const_real(b)?, a),
        Div(a, b) if !has_var(b, s) => (eval_const_real(b)?.recip(), a),
        _ => return Some((1., e)),
    };
    let (k, p) = scaled_power(arg, s)?;
    Some((scalar * k, p))
}

// Refuse ambiguous degree loss (including FloatPoly's small-coefficient
// trimming). Cap the intermediate degrees BEFORE expanding nested powers.
fn polynomial(e: &Expr, s: &str) -> Option<FloatPoly> {
    let (p, degree) = if !has_var(e, s) {
        (
            FloatPoly {
                coeffs: vec![eval_const_real(e)?],
            },
            0,
        )
    } else {
        match e {
            Var(v) if v == s => (
                FloatPoly {
                    coeffs: vec![0., 1.],
                },
                1,
            ),
            Neg(a) => {
                let a = polynomial(a, s)?;
                (a.scale(-1.), a.degree())
            }
            Add(a, b) | Sub(a, b) | Mul(a, b) => {
                let (a, b) = (polynomial(a, s)?, polynomial(b, s)?);
                let d = a.degree().max(b.degree());
                match e {
                    Add(..) => (a.add(&b), d),
                    Sub(..) => (a.sub(&b), d),
                    _ => (a.mul(&b), a.degree() + b.degree()),
                }
            }
            Div(a, b) if !has_var(b, s) => {
                let a = polynomial(a, s)?;
                (a.scale(eval_const_real(b)?.recip()), a.degree())
            }
            Pow(a, b) => {
                let a = polynomial(a, s)?;
                let n = eval_const_real(b)?;
                if n.fract() != 0. || !(0.0..=32.).contains(&n) || n * a.degree() as f64 > 32. {
                    return None;
                }
                (a.pow(n as u32), a.degree() * n as usize)
            }
            _ => return None,
        }
    };
    (degree <= 32
        && p.degree() == degree
        && p.leading_coeff() != 0.
        && p.coeffs.iter().all(|v| v.is_finite()))
    .then_some(p)
}

fn decaying_exponent(e: &Expr, s: &str, scale: f64) -> bool {
    match e {
        Neg(a) => decaying_exponent(a, s, -scale),
        Mul(a, b) if !has_var(a, s) => {
            eval_const_real(a).is_some_and(|v| decaying_exponent(b, s, scale * v))
        }
        Mul(a, b) if !has_var(b, s) => {
            eval_const_real(b).is_some_and(|v| decaying_exponent(a, s, scale * v))
        }
        _ => {
            scale < 0.
                && fractional_power(e)
                    .is_some_and(|(b, p)| p > 0. && p < 1. && linear(b, s).is_some())
        }
    }
}

fn fractional_power(e: &Expr) -> Option<(&Expr, f64)> {
    match e {
        Call(f, a) if f == "sqrt" => Some((a, 0.5)),
        Pow(a, b) => Some((a, eval_const_real(b)?)),
        _ => None,
    }
}

fn linear(e: &Expr, s: &str) -> Option<(f64, f64)> {
    let p = polynomial(e, s)?;
    (p.degree() == 1 && p.leading_coeff() > 0.).then(|| (p.leading_coeff(), p.coeffs[0]))
}

// Only use the sector argument in the half-plane already established.
// In particular, an exponent equal to one has no branch point and so
// never caused a shift in growth(). Its base must still pass this check.
fn sector(e: &Expr, s: &str, right: f64) -> bool {
    let inside = |(slope, offset): (f64, f64)| right >= -offset / slope;
    if let Some((a, p)) = fractional_power(e) {
        return p > 0. && p <= 1. && linear(a, s).is_some_and(inside);
    }
    match e {
        Mul(a, b) => {
            sector(a, s, right) && eval_const_real(b).is_some_and(|v| v > 0.)
                || sector(b, s, right) && eval_const_real(a).is_some_and(|v| v > 0.)
        }
        Add(a, b) => sector(a, s, right) && sector(b, s, right),
        _ => linear(e, s).is_some_and(inside) || eval_const_real(e).is_some_and(|v| v > 0.),
    }
}

// A principal power of a quadratic can have a cut extending vertically
// from each root. Continue it from the right half-plane as the product
// of powers of its linear factors, whose cuts point left. The vertical
// cross-check always uses the original expression.
fn continue_powers(e: &Expr, s: &str) -> Expr {
    if let Some((a, p)) = fractional_power(e)
        && p.fract() != 0.
        && let Some(poly) = polynomial(a, s)
        && poly.degree() == 2
        && poly.leading_coeff() > 0.
    {
        let roots = polynomial_roots_complex(&poly.coeffs);
        if roots.len() == 2 {
            let mut product = Num(poly.leading_coeff().powf(p));
            for root in roots {
                let im = Mul(
                    Box::new(Num(root.im)),
                    Box::new(Var(if s == "i" { "j" } else { "i" }.into())),
                );
                let z = Add(Box::new(Num(root.re)), Box::new(im));
                let linear = Sub(Box::new(Var(s.into())), Box::new(z));
                let factor = Pow(Box::new(linear), Box::new(Num(p)));
                product = Mul(Box::new(product), Box::new(factor));
            }
            return product;
        }
    }
    e.map_children(&mut |child| continue_powers(child, s))
}

pub(super) fn invert(f: &Expr, s: &str, t: f64) -> Result<InverseLaplaceEstimate, String> {
    if let Some(result) = super::expansion::evaluate(f, s, t) {
        return result;
    }
    if let Add(a, b) | Sub(a, b) = f {
        let l = invert(a, s, t)?;
        let r = invert(b, s, t)?;
        let v = if matches!(f, Add(..)) {
            l.value + r.value
        } else {
            l.value - r.value
        };
        return checked(v, l.error_estimate + r.error_estimate);
    }
    let delay = extract_laplace_delay(f, s)?;
    let (dt, scale, g) = if let Some((a, b, g)) = &delay {
        let a = eval_const_real(a).ok_or(UNSUPPORTED)?;
        if a < 0. {
            return Err("Negatif gecikme desteklenmiyor".into());
        }
        (t - a, eval_const_real(b).ok_or(UNSUPPORTED)?.exp(), g)
    } else {
        (t, 1., f)
    };
    if matches!(g, Num(0.)) {
        return checked(0., 0.);
    }
    let train = delays::extract(g, s);
    let g = train.as_ref().map_or(g, |v| &v.residual);
    let mut bounds = Bounds::default();
    let order = bounds.order(g, s).ok_or(UNSUPPORTED)?;
    if order.is_nan() || order >= 0. {
        return Err(DECAY.into());
    }
    if dt < 0. {
        return checked(0., 0.);
    }
    if dt == 0. {
        return Err("Gecikme sınırında sayısal ters dönüşüm belirsiz".into());
    }
    let at = |time| {
        let estimate = quadrature(g, s, time, scale, &bounds, order)?;
        if let Some((value, error)) = spectral::residues(g, s, time) {
            let value = scale * value;
            let discrepancy = (estimate.value - value).abs();
            return checked(value, estimate.error_estimate.max(discrepancy + scale.abs() * error));
        }
        Ok(estimate)
    };
    if let Some(train) = &train {
        return train.sum(dt, at);
    }
    at(dt)
}

// In a diffusion transform the numerator and denominator may each
// overflow at small t although their quotient is bounded. Keep the
// dominant exponential separate across products and divisions, cancelling
// exponents before evaluation. Other nodes still use eval_complex.
fn scaled_sample(e: &Expr, vars: &HashMap<String, Complex>) -> Result<(Complex, Complex), String> {
    match e {
        Mul(a, b) | Div(a, b) => {
            let (u, x) = scaled_sample(a, vars)?;
            let (v, y) = scaled_sample(b, vars)?;
            if matches!(e, Div(..)) {
                Ok((u / v, x - y))
            } else {
                Ok((u * v, x + y))
            }
        }
        Neg(a) => {
            let (u, x) = scaled_sample(a, vars)?;
            Ok((-u, x))
        }
        Call(f, a) if f == "exp" => Ok((Complex::ONE, eval_complex(a, vars)?)),
        Call(f, a) if f == "cosh" || f == "sinh" => {
            let z = eval_complex(a, vars)?;
            if z.re.abs() < 1. {
                return Ok((eval_complex(e, vars)?, Complex::ZERO));
            }
            let x = if z.re < 0. { -z } else { z };
            let tail = (-x - x).exp();
            let value = if f == "cosh" {
                Complex::ONE + tail
            } else if z.re < 0. {
                tail - Complex::ONE
            } else {
                Complex::ONE - tail
            };
            Ok((value * Complex::from_real(0.5), x))
        }
        _ => Ok((eval_complex(e, vars)?, Complex::ZERO)),
    }
}

// Compensate cancellation in wide contours, especially when an
// oscillatory inverse is close to a zero at the requested time.
#[derive(Default)]
struct SumWithError {
    sum: f64,
    correction: f64,
}

impl SumWithError {
    fn add(&mut self, term: f64) {
        let next = self.sum + term;
        self.correction += if self.sum.abs() >= term.abs() {
            (self.sum - next) + term
        } else {
            (term - next) + self.sum
        };
        self.sum = next;
    }

    fn value(&self) -> f64 {
        self.sum + self.correction
    }
}

fn quadrature(
    g: &Expr,
    s: &str,
    dt: f64,
    scale: f64,
    bounds: &Bounds,
    order: f64,
) -> Result<InverseLaplaceEstimate, String> {
    let shift = bounds.right * dt;
    let freq = bounds.frequency * dt;
    if shift > 680. || freq > 8000. || !scale.is_finite() || scale == 0. {
        return Err("Kutup veya ölçek sayısal sınırı aşıyor".into());
    }
    let mut vars = HashMap::from([(s.to_string(), Complex::ZERO)]);
    let continued = continue_powers(g, s);
    let mut sample = |expr: &Expr, x: f64, y: f64| -> Result<Complex, String> {
        *vars.get_mut(s).unwrap() = Complex::new((shift + x) / dt, y / dt);
        let v = match eval_complex(expr, &vars) {
            Ok(v) => v,
            Err(_) => {
                let (v, exponent) = scaled_sample(expr, &vars)?;
                v * exponent.exp()
            }
        };
        if !v.is_finite() || (y == 0. && v.im.abs() > 1e-12 * v.abs()) {
            return Err(UNSUPPORTED.into());
        }
        Ok(v)
    };
    // Dimensionless z = (s-right)*dt. Parameterize the Bromwich
    // contour by z=c-(y/B)^2+i*y. At every detected pole height the
    // contour remains at least 2 units to its right. dz/i supplies
    // the imaginary correction. Conjugate symmetry halves both rules.
    let width = freq.max(5.);
    // A wide contour accumulates many terms of size exp(c). Reduce
    // c for oscillatory transforms and tighten the spacing to preserve
    // resolution near the singularities. Check again at half the step.
    let wide = freq >= 32.;
    let (vertex, step) = if wide { (3., 0.375) } else { (7., 1.) };
    let mut parabola = |h: f64| -> Result<(f64, f64), String> {
        let mut sum = SumWithError::default();
        let mut norm = 0.;
        for j in 0..=(8. * width / h).ceil() as usize {
            let y = j as f64 * h;
            let x = vertex - (y / width).powi(2);
            let v = sample(&continued, x, y)? * Complex::new(1., 2. * y / width.powi(2));
            let w = if j == 0 { 0.5 } else { 1. } * x.exp();
            norm += v.abs() * w;
            sum.add((v.re * y.cos() - v.im * y.sin()) * w);
        }
        Ok((sum.value() * h / PI, norm * h / PI))
    };
    let (coarse, _) = parabola(step)?;
    let (fine, norm) = parabola(step / 2.)?;
    // Independent vertical inversion with spacing pi/m. Group m samples
    // into alternating blocks. The first alias is damped by exp(-2*m*line).
    // For wide contours double m so we can lower the abscissa without
    // increasing aliasing. Euler acceleration begins past all pole heights.
    let line = if wide {
        3.25
    } else if order > -1. {
        5.75
    } else {
        6.5
    };
    let n = (freq / PI).ceil() as usize + 48;
    let mut sum = SumWithError::default();
    let mut magnitude = 0.;
    let mut tail = Vec::new();
    for k in 0..=n + 48 {
        let even = sample(g, line, k as f64 * PI)?;
        let odd = sample(g, line, (k as f64 + 0.5) * PI)?;
        let mut norm = even.abs() + odd.abs();
        let mut block = (if k == 0 { 0.5 * even.re } else { even.re }) - odd.im;
        let weight = if wide {
            let a = sample(g, line, (k as f64 + 0.25) * PI)?;
            let b = sample(g, line, (k as f64 + 0.75) * PI)?;
            norm += a.abs() + b.abs();
            block += std::f64::consts::FRAC_1_SQRT_2 * (a.re - a.im - b.re - b.im);
            0.25
        } else {
            0.5
        };
        magnitude += norm * weight;
        sum.add(if k % 2 == 0 {
            weight * block
        } else {
            -weight * block
        });
        if k >= n {
            tail.push(sum.value())
        }
    }
    for len in (1..tail.len()).rev() {
        for j in 0..len {
            tail[j] = (tail[j] + tail[j + 1]) * 0.5
        }
    }
    let vertical = tail[0] * line.exp();
    let factor = scale * shift.exp() / dt;
    let noise = 16. * f64::EPSILON * (norm + magnitude * line.exp());
    if !vertical.is_finite() || !coarse.is_finite() || !noise.is_finite() {
        return Err(DISAGREE.into());
    }
    checked(
        fine * factor,
        factor
            * (fine - vertical)
                .abs()
                .max((fine - coarse).abs())
                .max(noise),
    )
}

pub(super) fn checked(value: f64, error_estimate: f64) -> Result<InverseLaplaceEstimate, String> {
    if value.is_finite()
        && error_estimate.is_finite()
        && error_estimate <= 2e-8 * value.abs().max(1.)
    {
        Ok(InverseLaplaceEstimate {
            value,
            error_estimate,
        })
    } else {
        Err(DISAGREE.into())
    }
}
