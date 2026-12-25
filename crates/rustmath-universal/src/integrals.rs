use super::*;
use rm::poly::UniPoly;

// Rationalize 1/(√A + √B) when A and B are affine with a common slope.
// Keeping the denominator as an expression avoids rounding the coefficient.
fn paired_roots(e: &Expr, v: &str) -> Option<Expr> {
    use Expr::*;
    let Div(n, d) = e else { return None };
    if **n != Num(1.) {
        return None;
    }
    let Add(l, r) = d.as_ref() else { return None };
    let (Call(f, x), Call(g, y)) = (l.as_ref(), r.as_ref()) else {
        return None;
    };
    if f != "sqrt" || g != "sqrt" {
        return None;
    }
    let (a, b) = (UniPoly::from_expr(x, v)?, UniPoly::from_expr(y, v)?);
    if a.degree() != 1
        || b.degree() != 1
        || a.coeffs[1] != b.coeffs[1]
        || a.coeffs[0] == b.coeffs[0]
    {
        return None;
    }
    let conjugate = Div(
        Box::new(Sub(l.clone(), r.clone())),
        Box::new(a.sub(&b)?.to_expr(v)),
    );
    rm::symbolic_integrate(&conjugate, v).ok()
}

pub(super) fn primitive(e: &Expr, v: &str, a: &mut Answer) -> Run<Expr> {
    if let Some((p, domain)) = rm::risch::radical_product(e, v) {
        for c in domain {
            a.condition(c)
        }
        a.step("Algebraic product differential equation");
        return Ok(p);
    }
    if let Some((p, rule)) = quadrature::rule(e, v) {
        a.step(rule);
        return Ok(p);
    }
    if let Some(p) = super::symbolic::legendre(e, v) {
        a.step("Çift kuvvetleri Legendre F, E ve Π biçimlerine indirgeme");
        a.condition(format!("-1 < {v} < 1"));
        return Ok(p);
    }
    if let Some(p) = paired_roots(e, v) {
        a.step("İki doğrusal kökün eşleniği ile rasyonelleştirme");
        return Ok(p);
    }
    if let Some((p, domain)) = fractional_radical(e, v) {
        a.step("Rasyonel üs için polinom türevini ayırma");
        a.condition(domain);
        return Ok(p);
    }
    if let Some(p) = reduce_radical(e, v) {
        a.step("Polinom katsayılarıyla R√Q türevini ayırma");
        return Ok(p);
    }
    match rm::symbolic_integrate(e, v) {
        Ok(p) => Ok(p),
        Err(msg) => {
            let result = rm::risch::risch_integrate_with_conditions(e, v);
            for c in result.conditions {
                a.condition(c);
            }
            use rm::risch::RischOutcome::*;
            match result.outcome {
                Elementary(p) => {
                    a.step("Risch yöntemi");
                    Ok(p)
                }
                NonElementary { proof } => Err(fail(Reason::UnsupportedForm, proof)),
                Undecided { reason } => Err(missing(format!("{msg} ({reason})"))),
            }
        }
    }
}

// For many cycles a fixed grid can alias the oscillation completely.
// Integrate the affine phase analytically with a difference identity.
fn wave(e: &Expr, v: &str, l: f64, h: f64, a: &mut Answer) -> Run<bool> {
    let Expr::Call(name, arg) = e else {
        return Ok(false);
    };
    if !matches!(name.as_str(), "sin" | "cos") || !l.is_finite() || !h.is_finite() {
        return Ok(false);
    }
    let Some(p) = UniPoly::from_expr(arg, v).filter(|p| p.degree() == 1) else {
        return Ok(false);
    };
    let k = p.coeffs[1].to_f64();
    let (left, right) = (p.eval_f64(l), p.eval_f64(h));
    let delta = k * (h - l);
    if delta.abs() < 32. {
        return Ok(false);
    }
    if !delta.is_finite() || left.abs().max(right.abs()) > 1e12 || !k.is_finite() {
        return Err(fail(Reason::ResourceLimit, "Faz hassasiyeti yetersiz"));
    }
    let mid = left + delta / 2.;
    let (center, diff) = if name == "sin" {
        (mid.sin(), left.cos() - right.cos())
    } else {
        (mid.cos(), right.sin() - left.sin())
    };
    let y = 2. * center * (delta / 2.).sin() / k;
    let gap = (y - diff / k).abs();
    if !y.is_finite() || !gap.is_finite() {
        return Err(fail(Reason::NoConvergence, "Sonlu integral elde edilemedi"));
    }
    a.step("Doğrusal fazın ilkel fonksiyonu ve yarım açı ile uç değer farkı");
    a.value = Some(y);
    a.estimated_error = Some(gap + 8. * f64::EPSILON * (1. + left.abs() + right.abs()) / k.abs());
    a.form = Some(SolutionForm::Numerical);
    a.success(y.to_string(), Evidence::Numeric);
    if a.estimated_error.is_some_and(|x| x > 1e-8 * (1. + y.abs())) {
        a.partial(Reason::Unverified, "Faz yuvarlama hatası büyük");
    }
    Ok(true)
}

// x=t² removes the removable endpoint in x/√sin(x). The transformed
// integrand is 2t²/√sinc(t²), extended by zero at the origin.
pub(super) fn sine_root(e: &Expr, v: &str, l: f64, h: f64, a: &mut Answer) -> Run<bool> {
    let Expr::Div(x, d) = e else { return Ok(false) };
    let Expr::Call(root, s) = d.as_ref() else {
        return Ok(false);
    };
    let Expr::Call(sin, z) = s.as_ref() else {
        return Ok(false);
    };
    let b = l.max(h);
    if root != "sqrt"
        || sin != "sin"
        || x != z
        || !matches!(x.as_ref(),Expr::Var(n) if n==v)
        || l.min(h) != 0.
        || b <= 0.
        || b >= std::f64::consts::PI
    {
        return Ok(false);
    }
    let simpson = |n: usize| {
        let step = b.sqrt() / n as f64;
        let mut sum = 0.;
        for i in 1..=n {
            let w = if i == n {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            };
            let x = (step * i as f64).powi(2);
            if x != 0. {
                sum += w * 2. * x / (x.sin() / x).sqrt();
            }
        }
        (h - l).signum() * sum * step / 3.
    };
    let mut old = simpson(64);
    for n in [128, 256, 512, 1024, 2048, 4096, 8192] {
        let y = simpson(n);
        let gap = (y - old).abs();
        if gap <= 1e-11 * (1. + y.abs()) && y.is_finite() {
            a.step("x=t² dönüşümü ve iki çözünürlükte Simpson kuralı");
            a.form = Some(SolutionForm::Numerical);
            a.value = Some(y);
            a.estimated_error = Some(gap);
            a.success(y.to_string(), Evidence::Numeric);
            return Ok(true);
        }
        old = y;
    }
    Err(fail(
        Reason::NoConvergence,
        "Kök tekilliğinde çözünürlük yetersiz",
    ))
}

// Seek P/sqrt(Q) = (R sqrt(Q))' + S/sqrt(Q). Each exact leading
// cancellation lowers the degree of S. Only return a completed primitive.
fn reduce_radical(e: &Expr, v: &str) -> Option<Expr> {
    use Expr::*;
    use rm::Rational as R;
    let radical = |e: &Expr| match e {
        Call(f, x) if f == "sqrt" => UniPoly::from_expr(x, v),
        _ => None,
    };
    let (p, q) = match e {
        Div(n, d) => (UniPoly::from_expr(n, v)?, radical(d)?),
        Mul(x, y) => {
            let (a, q) = if let Some(q) = radical(y) {
                (x, q)
            } else {
                (y, radical(x)?)
            };
            if let Some(b) = radical(a) {
                let both = b.mul(&q)?;
                (both.clone(), both)
            } else {
                (UniPoly::from_expr(a, v)?.mul(&q)?, q)
            }
        }
        _ => return None,
    };
    let degree = q.degree();
    if !(2..=16).contains(&degree) || p.degree() > 32 {
        return None;
    }
    let (r, p) = split_power(p, &q, R::new(1, 2)?)?;
    let root = Call("sqrt".into(), Box::new(q.to_expr(v)));
    let main = Mul(Box::new(r.to_expr(v)), Box::new(root.clone()));
    if p.is_zero() {
        return Some(main);
    }
    let tail = Div(Box::new(p.to_expr(v)), Box::new(root));
    Some(Add(
        Box::new(main),
        Box::new(rm::symbolic_integrate(&tail, v).ok()?),
    ))
}

// Solve P = R' Q + alpha R Q' over rational coefficients.
fn split_power(mut p: UniPoly, q: &UniPoly, alpha: rm::Rational) -> Option<(UniPoly, UniPoly)> {
    let degree = q.degree();
    let mut r = UniPoly::zero();
    let dq = q.derivative()?.scale(alpha)?;
    while !p.is_zero() && p.degree() + 1 >= degree {
        let mon = UniPoly::var().pow((p.degree() + 1 - degree) as u32)?;
        let term = mon.derivative()?.mul(q)?.add(&mon.mul(&dq)?)?;
        let k = (p.leading_coeff() / term.leading_coeff())?;
        r = r.add(&mon.scale(k)?)?;
        p = p.sub(&term.scale(k)?)?;
    }
    (!r.is_zero()).then_some((r, p))
}

fn fractional_radical(e: &Expr, v: &str) -> Option<(Expr, String)> {
    use Expr::*;
    use rm::Rational as R;
    let (p, power, denominator) = match e {
        Div(a, b) => (a, b, true),
        Mul(a, b) if matches!(a.as_ref(), Pow(..)) && UniPoly::from_expr(b, v).is_some() => {
            (b, a, false)
        }
        Mul(a, b) => (a, b, false),
        _ => return None,
    };
    let Pow(base, exponent) = power.as_ref() else {
        return None;
    };
    let beta = rm::eval_exact_rational(exponent, &HashMap::new())?;
    if beta.is_integer() || beta <= R::from_int(0) || beta >= R::from_int(1) {
        return None;
    }
    let q = UniPoly::from_expr(base, v)?;
    let p = UniPoly::from_expr(p, v)?;
    if !(1..=16).contains(&q.degree()) || p.degree() > 32 {
        return None;
    }
    let one = R::from_int(1);
    let alpha = if denominator { (one - beta)? } else { beta };
    let (r, tail) = split_power(if denominator { p } else { p.mul(&q)? }, &q, alpha)?;
    if !tail.is_zero() {
        return None;
    }
    let root = Pow(base.clone(), Box::new(rm::poly::rational_to_expr(alpha)));
    Some((
        Mul(Box::new(r.to_expr(v)), Box::new(root)),
        format!("{} > 0", tex(base)),
    ))
}

// Phase-aware panels prevent two under-resolved regular grids agreeing
// spuriously. The order comparison is a numerical estimate, not an enclosure.
pub(super) fn chirp(e: &Expr, v: &str, l: f64, h: f64, a: &mut Answer, q: &Request) -> Run<bool> {
    if !l.is_finite() || !h.is_finite() || l == h {
        return Ok(false);
    }
    let Some((amp, phase, sine)) = (|| {
        let (amp, wave) = match e {
            Expr::Mul(x, y) if matches!(x.as_ref(), Expr::Call(..)) => {
                (UniPoly::from_expr(y, v)?, x.as_ref())
            }
            Expr::Mul(x, y) => (UniPoly::from_expr(x, v)?, y.as_ref()),
            _ => (UniPoly::constant(rm::Rational::from_int(1)), e),
        };
        let Expr::Call(name, x) = wave else {
            return None;
        };
        if !matches!(name.as_str(), "sin" | "cos") {
            return None;
        }
        Some((amp, UniPoly::from_expr(x, v)?, name == "sin"))
    })() else {
        return Ok(false);
    };
    if phase.degree() == 0 || amp.degree() > 12 {
        return Ok(false);
    }
    // Integrate by parts over Q while each amplitude is divisible by
    // the phase derivative. Every step lowers the remaining degree.
    let mode = q.rounding.unwrap_or_default();
    let endpoint = || {
        if q.input.contains('.')
            || q.input
                .as_bytes()
                .windows(2)
                .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
            || [l, h].iter().any(|x| x.fract() != 0. || x.abs() > 1e12)
            || q.input
                .split(|c: char| !c.is_ascii_digit())
                .any(|d| d.len() > 15)
        {
            return None;
        }
        let d = phase.derivative()?;
        let mut pending = amp.clone();
        let mut is_sin = sine;
        let (mut r, mut s) = (UniPoly::zero(), UniPoly::zero());
        while !pending.is_zero() {
            let (quotient, rem) = pending.div_rem(&d)?;
            if !rem.is_zero() {
                return None;
            }
            if is_sin {
                s = s.sub(&quotient)?;
                pending = quotient.derivative()?;
            } else {
                r = r.add(&quotient)?;
                pending = quotient.derivative()?.scale(rm::Rational::from_int(-1))?;
            }
            is_sin = !is_sin;
        }
        let at = |x| {
            let x = rm::Rational::from_f64_exact(x)?;
            let t = phase.eval_rational(x)?;
            let a = r.eval_rational(x)?;
            let b = s.eval_rational(x)?;
            Some(format!("(({a})*sin({t})+({b})*cos({t}))"))
        };
        let source = format!("{}-{}", at(h)?, at(l)?);
        let text = rm::evaluate_decimal_certified(
            &source,
            &HashMap::new(),
            q.digits,
            match mode {
                RoundMode::HalfEven => rm::Rounding::HalfEven,
                RoundMode::HalfAway => rm::Rounding::HalfAway,
            },
        )
        .ok()?;
        Some((source, text))
    };
    if let Some((source, text)) = endpoint() {
        a.step(format!(
            "Faz türeviyle kesin uç değerler: {source}. Yuvarlama hatası ≤ 0.5 × 10^(-{})",
            q.digits
        ));
        a.form = Some(SolutionForm::Closed);
        a.value = text.parse::<f64>().ok().filter(|v| v.is_finite());
        a.rounding = Some(RoundReport {
            mode,
            digits: q.digits,
            certified: true,
        });
        a.success(text, Evidence::Certified);
        return Ok(true);
    }
    if wave(e, v, l, h, a)? {
        return Ok(true);
    }
    let radius = l.abs().max(h.abs());
    let variation = phase
        .coeffs
        .iter()
        .enumerate()
        .skip(1)
        .map(|(k, c)| k as f64 * c.to_f64().abs() * radius.powi(k as i32 - 1))
        .sum::<f64>()
        * (h - l).abs();
    if variation < 32. {
        return Ok(false);
    }
    if !variation.is_finite() || variation > 65536. || phase.coeffs[0].to_f64().abs() > 1e10 {
        return Err(fail(
            Reason::ResourceLimit,
            "Salınımlı integral bölümleme sınırı aşıldı",
        ));
    }
    let panels = (variation / 2.).ceil() as usize;
    let width = (h - l) / panels as f64;
    // Convert rational coefficients once, outside the panel loop.
    let coefficients = |p: &UniPoly| {
        p.coeffs
            .iter()
            .rev()
            .map(|c| c.to_f64())
            .collect::<Vec<_>>()
    };
    let phase = coefficients(&phase);
    let amp = coefficients(&amp);
    let eval = |p: &[f64], x: f64| p.iter().fold(0., |y, c| y * x + c);
    let integrate = |rule: &(Vec<f64>, Vec<f64>)| -> Run<f64> {
        let (nodes, weights) = rule;
        let (mut sum, mut compensation) = (0., 0.);
        for i in 0..panels {
            let mid = l + (i as f64 + 0.5) * width;
            for (&z, &w) in nodes.iter().zip(weights) {
                let x = mid + 0.5 * width * z;
                let t = eval(&phase, x);
                let value = w * eval(&amp, x) * if sine { t.sin() } else { t.cos() };
                let term = value - compensation;
                let next = sum + term;
                compensation = (next - sum) - term;
                sum = next;
            }
        }
        let y = sum * width / 2.;
        if y.is_finite() {
            Ok(y)
        } else {
            Err(fail(Reason::NoConvergence, "Sonlu integral elde edilemedi"))
        }
    };
    use std::sync::OnceLock;
    static LOW: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    static HIGH: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    let low = integrate(LOW.get_or_init(|| rm::calculus::quadrature_rule(12).unwrap()))?;
    let y = integrate(HIGH.get_or_init(|| rm::calculus::quadrature_rule(20).unwrap()))?;
    let err = (low - y).abs();
    a.step(format!(
        "Faz türeviyle {panels} alt aralık, 12 ve 20 noktalı Gauss–Legendre"
    ));
    a.form = Some(SolutionForm::Numerical);
    a.value = Some(y);
    a.estimated_error = Some(err);
    a.success(y.to_string(), Evidence::Numeric);
    if err > 1e-9 * (1. + y.abs()) {
        a.partial(Reason::Unverified, "İki integral tahmini uyuşmadı");
    }
    Ok(true)
}

pub(super) fn definite(e: &Expr, v: &str, q: &Request, a: &mut Answer) -> Run {
    let [l, h] = q
        .bounds
        .ok_or_else(|| fail(Reason::MissingParameter, "İki integral sınırı gerekli"))?;
    if l.is_nan() || h.is_nan() || l == h && l.is_infinite() {
        return Err(fail(Reason::Domain, "Geçersiz integral sınırları"));
    }
    if sine_root(e, v, l, h, a)? || chirp(e, v, l, h, a, q)? {
        return Ok(());
    }
    if let Some(y) = exact::integral(e, v, l, h) {
        a.form = Some(SolutionForm::Closed);
        a.step("Rasyonel ilkel fonksiyonun türevi ve uç değer farkı");
        exact::scalar(a, y);
        a.estimated_error = Some(0.);
        return Ok(());
    }
    a.form = Some(SolutionForm::Numerical);
    if l.is_infinite() || h.is_infinite() {
        a.step("Sonsuz uçlar için değişken dönüşümü");
    }
    a.step("Belirli integral ve bağımsız orta nokta kuralı");
    let ((y, err, _), grids) = verification::with_midpoints(e, v, l, h, || {
        rm::calculus::definite_integrate_with_error(e, v, l, h, &HashMap::new()).map_err(missing)
    })?;
    if !y.is_finite() || !err.is_finite() {
        return Err(fail(Reason::NoConvergence, "Sonlu integral elde edilemedi"));
    }
    if let Some(expected) = checks::exponential_area(e, v, l, h) {
        let difference = (expected - y).abs();
        if difference > err.abs() + 1e-10 * expected.abs().max(f64::MIN_POSITIVE) {
            return Err(fail(
                Reason::FailedCheck,
                "Analitik üstel integral ile sonuç uyuşmadı",
            ));
        }
        a.step("Doğrusal üstel integrali uç noktalarda taşma ve çıkarma kaybı olmadan denetlendi");
        a.value = Some(y);
        a.estimated_error = Some(err.abs().max(difference));
        a.success(y.to_string(), Evidence::Sampled);
        return checks::integral(e, v, l, h, y, a);
    }
    let grids = grids.or_else(|| {
        verification::integral(e, v, l, h, 128).zip(verification::integral(e, v, l, h, 512))
    });
    let mut evidence = Evidence::Numeric;
    if let Some((b, c)) = grids {
        let gap = (c - b).abs();
        if gap < 1e-4 * (1. + c.abs()) {
            if (y - c).abs() > 2. * gap + 1e-7 * (1. + c.abs()) + err.abs() {
                return Err(fail(Reason::FailedCheck, "Bağımsız integral uyuşmuyor"));
            }
            evidence = Evidence::Sampled;
        }
    }
    a.value = Some(y);
    a.estimated_error = Some(err);
    a.success(y.to_string(), evidence);
    if evidence == Evidence::Numeric {
        a.partial(Reason::Unverified, "Orta nokta denetimi kararsız")
    }
    checks::integral(e, v, l, h, y, a)
}
