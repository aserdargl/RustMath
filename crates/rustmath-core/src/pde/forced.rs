//! Interval and rectangle problems with sources, time-dependent or Robin boundary data, and
//! Duhamel solutions on the line and half-line.
//!
//! Interval: `u = w + v`. `w` takes the boundary values, `v` has homogeneous ends and is expanded
//! in eigenfunctions, so each amplitude solves one linear initial value problem
//! `q' + λq = g(t)` (heat) or `q'' + W²q = g(t)` (wave). On a rectangle the amplitude solves
//! `q'' − ω²q = g(y)` with conditions on the two remaining sides.
//!
//! Resonant modes (a source that oscillates or decays exactly like a mode) are split off the
//! infinite sum and get their own secular term.
use super::*;

const NEGATIVE: &str = "Robin katsayısı sınırdan dışarı ısı akışına karşılık gelmeli (solda u_x − h u, sağda u_x + h u, h ≥ 0).";

// ---- small constructors that keep the trees free of 0 and 1 -------------------------------

fn zero(e: &Expr) -> bool {
    matches!(e, Expr::Num(v) if *v == 0.)
}
fn one(e: &Expr) -> bool {
    matches!(e, Expr::Num(v) if *v == 1.)
}
fn plus(a: Expr, b: Expr) -> Expr {
    match (zero(&a), zero(&b)) {
        (true, _) => b,
        (_, true) => a,
        _ => match b {
            Expr::Neg(b) => sub(a, *b),
            b => add(a, b),
        },
    }
}
fn minus(a: Expr) -> Expr {
    match a {
        Expr::Num(0.) => num(0.),
        Expr::Num(v) => num(-v),
        Expr::Neg(a) => *a,
        a => neg(a),
    }
}
fn less(a: Expr, b: Expr) -> Expr {
    plus(a, minus(b))
}
fn times(a: Expr, b: Expr) -> Expr {
    match (a, b) {
        (a, b) if zero(&a) || zero(&b) => num(0.),
        (a, b) if one(&a) => b,
        (a, b) if one(&b) => a,
        (Expr::Neg(a), Expr::Neg(b)) => mul(*a, *b),
        (Expr::Neg(a), b) | (b, Expr::Neg(a)) => neg(mul(*a, b)),
        (a, b) => mul(a, b),
    }
}
fn over(a: Expr, b: Expr) -> Expr {
    match a {
        a if zero(&a) || one(&b) => a,
        Expr::Neg(a) => neg(div(*a, b)),
        a => div(a, b),
    }
}

/// Real and imaginary part.
#[derive(Clone, Debug)]
struct Cx(Expr, Expr);

impl Cx {
    fn real(a: Expr) -> Self {
        Cx(a, num(0.))
    }
    fn plus(&self, b: &Cx) -> Cx {
        Cx(plus(self.0.clone(), b.0.clone()), plus(self.1.clone(), b.1.clone()))
    }
    fn times(&self, b: &Cx) -> Cx {
        let m = |a: &Expr, b: &Expr| times(a.clone(), b.clone());
        Cx(less(m(&self.0, &b.0), m(&self.1, &b.1)), plus(m(&self.0, &b.1), m(&self.1, &b.0)))
    }
    fn scale(&self, k: f64) -> Cx {
        self.times(&Cx::real(num(k)))
    }
    fn over(&self, b: &Cx) -> Cx {
        if zero(&b.1) {
            return Cx(over(self.0.clone(), b.0.clone()), over(self.1.clone(), b.0.clone()));
        }
        if zero(&b.0) {
            return Cx(over(self.1.clone(), b.1.clone()), over(minus(self.0.clone()), b.1.clone()));
        }
        let size = add(pow(b.0.clone(), num(2.)), pow(b.1.clone(), num(2.)));
        let top = self.times(&Cx(b.0.clone(), minus(b.1.clone())));
        Cx(over(top.0, size.clone()), over(top.1, size))
    }
    fn tidy(self) -> Cx {
        Cx(simplify(&self.0), simplify(&self.1))
    }
    fn vanishes(&self) -> bool {
        [&self.0, &self.1].iter().all(|e| zero(e) || value(e).is_some_and(|v| v.abs() < 1e-9))
    }
}

/// `Re[amplitude · t^power · e^{(rate + i·frequency) t}]`
#[derive(Clone, Debug)]
struct Signal {
    amplitude: Cx,
    power: usize,
    rate: Expr,
    frequency: Expr,
}

/// `a + b·v`
fn linear(e: &Expr, v: &str) -> Option<(Expr, Expr)> {
    let slope = simplify(&differentiate(e, v).ok()?);
    if free(&slope).contains(v) {
        return None;
    }
    Some((simplify(&substitute(e, v, &num(0.))), slope))
}

fn factors(e: &Expr, out: &mut Vec<(Expr, bool)>, below: bool) {
    match e {
        Expr::Mul(a, b) => {
            factors(a, out, below);
            factors(b, out, below);
        }
        Expr::Div(a, b) => {
            factors(a, out, below);
            factors(b, out, !below);
        }
        Expr::Neg(a) => {
            out.push((num(-1.), below));
            factors(a, out, below);
        }
        Expr::Pow(a, k) if matches!(**k, Expr::Num(v) if v.fract() == 0. && (1.0..=8.).contains(&v)) && !matches!(**a, Expr::Var(_)) => {
            let Expr::Num(v) = **k else { return };
            for _ in 0..v as usize {
                factors(a, out, below);
            }
        }
        _ => out.push((e.clone(), below)),
    }
}

fn exponent(e: &Expr) -> Option<Expr> {
    match e {
        Expr::Call(f, u) if f == "exp" => Some((**u).clone()),
        Expr::Pow(b, u) if **b == var("e") => Some((**u).clone()),
        _ => None,
    }
}

/// Products distributed over sums, so that every summand is a plain product.
fn distribute(e: &Expr) -> Vec<Expr> {
    let mut terms = vec![];
    split_sum(e, false, &mut terms);
    let mut out = vec![];
    for (term, negative) in terms {
        let mut list = vec![];
        factors(&term, &mut list, false);
        let mut expanded = vec![num(if negative { -1. } else { 1. })];
        for (f, below) in list {
            if below {
                expanded = expanded.into_iter().map(|a| div(a, f.clone())).collect();
                continue;
            }
            let mut parts = vec![];
            split_sum(&f, false, &mut parts);
            if expanded.len() * parts.len() > 256 {
                return vec![e.clone()];
            }
            expanded = expanded
                .iter()
                .flat_map(|a| parts.iter().map(move |(p, m)| times(a.clone(), if *m { minus(p.clone()) } else { p.clone() })))
                .collect();
        }
        out.extend(expanded);
    }
    out
}

/// Write a source as `Σ time(t)·space(x)`; `sin(x − t)`, `e^{x−t}` … are opened first.
fn separate(e: &Expr, x: &str, t: &str) -> Result<Vec<(Expr, Expr)>, String> {
    fn open(e: &Expr, x: &str, t: &str) -> Expr {
        let mixed = |u: &Expr| free(u).contains(x) && free(u).contains(t);
        // u = p(x) + q(t)
        let halves = |u: &Expr| -> Option<(Expr, Expr)> {
            let q = simplify(&sub(substitute(u, x, &num(0.)), substitute(&substitute(u, x, &num(0.)), t, &num(0.))));
            let p = simplify(&substitute(u, t, &num(0.)));
            is_zero(&simplify(&differentiate(&differentiate(u, x).ok()?, t).ok()?)).then_some((p, q))
        };
        if let Some(u) = exponent(e).filter(|u| mixed(u))
            && let Some((p, q)) = halves(&u)
        {
            return mul(exp(p), exp(q));
        }
        if let Expr::Call(f, u) = e
            && mixed(u)
            && let Some((p, q)) = halves(u)
        {
            let c = |f: &str, a: &Expr| call(f, a.clone());
            match f.as_str() {
                "sin" => return add(mul(c("sin", &p), c("cos", &q)), mul(c("cos", &p), c("sin", &q))),
                "cos" => return sub(mul(c("cos", &p), c("cos", &q)), mul(c("sin", &p), c("sin", &q))),
                _ => {}
            }
        }
        e.map_children(&mut |c| open(c, x, t))
    }
    let mut out: Vec<(Expr, Expr)> = vec![];
    for term in distribute(&open(e, x, t)) {
        let (mut time, mut space) = (num(1.), num(1.));
        let mut list = vec![];
        factors(&term, &mut list, false);
        for (f, below) in list {
            let names = free(&f);
            let slot = match (names.contains(x), names.contains(t)) {
                (true, true) => return Err("Kaynak terimi g(t)·h(x) çarpımlarının toplamı biçiminde yazılamadı.".into()),
                (true, false) => &mut space,
                _ => &mut time,
            };
            *slot = if below { div(slot.clone(), f) } else { times(slot.clone(), f) };
        }
        let (time, space) = (simplify(&time), simplify(&space));
        if zero(&time) || zero(&space) {
            continue;
        }
        match out.iter_mut().find(|p| p.1 == space) {
            Some(p) => p.0 = simplify(&add(p.0.clone(), time)),
            None => out.push((time, space)),
        }
    }
    Ok(out)
}

/// `g` as a sum of [Signal]s, `None` when it is not polynomial × exponential × sine/cosine.
fn signals(g: &Expr, t: &str) -> Option<Vec<Signal>> {
    let mut out = vec![];
    for term in distribute(g) {
        let mut list = vec![];
        factors(&term, &mut list, false);
        let mut waves = vec![Signal { amplitude: Cx::real(num(1.)), power: 0, rate: num(0.), frequency: num(0.) }];
        for (f, below) in list {
            if !free(&f).contains(t) {
                for s in &mut waves {
                    s.amplitude = if below { s.amplitude.over(&Cx::real(f.clone())) } else { s.amplitude.times(&Cx::real(f.clone())) };
                }
                continue;
            }
            if let Some(u) = exponent(&f) {
                let (a, b) = linear(&u, t)?;
                let sign = |e: Expr| if below { minus(e) } else { e };
                for s in &mut waves {
                    s.amplitude = s.amplitude.times(&Cx::real(if zero(&a) { num(1.) } else { exp(sign(a.clone())) }));
                    s.rate = simplify(&plus(s.rate.clone(), sign(b.clone())));
                }
                continue;
            }
            if below {
                return None;
            }
            if let Expr::Call(name, u) = &f {
                let (a, b) = linear(u, t)?;
                let half = |m: f64| (num(0.5), num(m));
                match name.as_str() {
                    "sinh" | "cosh" => {
                        // (e^u ± e^{−u})/2
                        let (h, m) = half(if name == "cosh" { 0.5 } else { -0.5 });
                        waves = waves
                            .iter()
                            .flat_map(|s| {
                                [(h.clone(), 1.), (m.clone(), -1.)].map(|(c, k)| {
                                    let mut s = s.clone();
                                    let shift = if zero(&a) { num(1.) } else { exp(mul(num(k), a.clone())) };
                                    s.amplitude = s.amplitude.times(&Cx::real(times(c, shift)));
                                    s.rate = simplify(&add(s.rate, mul(num(k), b.clone())));
                                    s
                                })
                            })
                            .collect();
                    }
                    "sin" | "cos" => {
                        // cos(u) z = ½(e^{iu} + e^{−iu}) z; for a real factor one half-plane suffices
                        let phase = if zero(&a) { Cx::real(num(1.)) } else { Cx(simplify(&call("cos", a.clone())), simplify(&call("sin", a.clone()))) };
                        let unit = if name == "sin" { Cx(phase.1.clone(), minus(phase.0.clone())) } else { phase };
                        waves = waves
                            .iter()
                            .flat_map(|s| {
                                let up = Signal {
                                    amplitude: s.amplitude.times(&unit),
                                    frequency: simplify(&plus(s.frequency.clone(), b.clone())),
                                    ..s.clone()
                                };
                                if zero(&s.frequency) && zero(&s.amplitude.1) {
                                    return vec![up];
                                }
                                let down = Signal {
                                    amplitude: s.amplitude.times(&Cx(unit.0.clone(), minus(unit.1.clone()))).scale(0.5),
                                    frequency: simplify(&less(s.frequency.clone(), b.clone())),
                                    ..s.clone()
                                };
                                vec![Signal { amplitude: up.amplitude.scale(0.5), ..up }, down]
                            })
                            .collect();
                    }
                    _ => return None,
                }
                continue;
            }
            let p = UniPoly::from_expr(&f, t)?;
            waves = waves
                .iter()
                .flat_map(|s| {
                    p.coeffs.iter().enumerate().filter(|(_, c)| c.to_f64() != 0.).map(move |(k, c)| Signal {
                        amplitude: s.amplitude.scale(c.to_f64()),
                        power: s.power + k,
                        ..s.clone()
                    })
                })
                .collect();
        }
        for mut s in waves {
            s.amplitude = s.amplitude.tidy();
            if !(zero(&s.amplitude.0) && zero(&s.amplitude.1)) && s.power <= 12 {
                out.push(s);
            } else if s.power > 12 {
                return None;
            }
        }
    }
    Some(out)
}

/// `Re[Σ p_j t^j e^{βt}]`, together with its value and slope at `t = 0`.
struct Particular {
    coefficients: Vec<Cx>,
    rate: Expr,
    frequency: Expr,
}

impl Particular {
    /// `n q'' + m q' + D q = signal` with `q = P(t) e^{βt}`; `None` when `D(β) = 0`.
    /// `second` selects `q'' + stiffness·q`, otherwise `q' + stiffness·q`.
    fn new(s: &Signal, stiffness: &Expr, second: bool) -> Particular {
        let beta = Cx(s.rate.clone(), s.frequency.clone());
        let head = if second { beta.times(&beta) } else { beta.clone() };
        let d = head.plus(&Cx::real(stiffness.clone())).tidy();
        // coefficient of P', P'' after inserting P e^{βt}
        let (first, twice) = if second { (beta.scale(2.).tidy(), true) } else { (Cx::real(num(1.)), false) };
        let m = s.power;
        let null = Cx::real(num(0.));
        let mut p;
        let next = |p: &Vec<Cx>, j: usize| p.get(j).cloned().unwrap_or(null.clone());
        if !d.vanishes() {
            p = vec![null.clone(); m + 1];
            for j in (0..=m).rev() {
                let mut rhs = if j == m { s.amplitude.clone() } else { null.clone() };
                rhs = rhs.plus(&next(&p, j + 1).times(&first).scale(-((j + 1) as f64)));
                if twice {
                    rhs = rhs.plus(&next(&p, j + 2).scale(-(((j + 1) * (j + 2)) as f64)));
                }
                p[j] = rhs.over(&d).tidy();
            }
        } else if !first.vanishes() {
            p = vec![null.clone(); m + 2];
            for j in (0..=m).rev() {
                let mut rhs = if j == m { s.amplitude.clone() } else { null.clone() };
                if twice {
                    rhs = rhs.plus(&next(&p, j + 2).scale(-(((j + 1) * (j + 2)) as f64)));
                }
                p[j + 1] = rhs.over(&first.scale((j + 1) as f64)).tidy();
            }
        } else {
            p = vec![null.clone(); m + 3];
            p[m + 2] = s.amplitude.scale(1. / ((m + 1) * (m + 2)) as f64).tidy();
        }
        Particular { coefficients: p, rate: s.rate.clone(), frequency: s.frequency.clone() }
    }

    fn resonant(s: &Signal, stiffness: &Expr, second: bool) -> bool {
        let beta = Cx(s.rate.clone(), s.frequency.clone());
        let head = if second { beta.times(&beta) } else { beta };
        head.plus(&Cx::real(stiffness.clone())).tidy().vanishes()
    }

    fn at(&self, t: &Expr) -> Expr {
        let (mut re, mut im) = (num(0.), num(0.));
        for (j, c) in self.coefficients.iter().enumerate() {
            let power = match j {
                0 => num(1.),
                1 => t.clone(),
                _ => pow(t.clone(), num(j as f64)),
            };
            re = plus(re, times(c.0.clone(), power.clone()));
            im = plus(im, times(c.1.clone(), power));
        }
        let body = if zero(&self.frequency) {
            re
        } else {
            let u = simplify(&mul(self.frequency.clone(), t.clone()));
            less(times(re, call("cos", u.clone())), times(im, call("sin", u)))
        };
        if zero(&self.rate) { body } else { times(exp(mul(self.rate.clone(), t.clone())), body) }
    }

    fn start(&self) -> Expr {
        self.coefficients[0].0.clone()
    }

    fn slope(&self) -> Expr {
        let c = &self.coefficients;
        let next = c.get(1).map_or(num(0.), |c| c.0.clone());
        plus(next, less(times(self.rate.clone(), c[0].0.clone()), times(self.frequency.clone(), c[0].1.clone())))
    }
}

// ---- interval ----------------------------------------------------------------------------

/// `u = v` for `slope: None`, otherwise `u_x ∓ h u = v` with `h ≥ 0` towards the outside.
#[derive(Clone)]
struct Side {
    at: Expr,
    slope: Option<Expr>,
    data: Expr,
}

impl Side {
    fn robin(&self) -> bool {
        self.slope.as_ref().is_some_and(|h| !is_zero(h))
    }
    fn end(&self) -> End {
        if self.slope.is_some() { End::Neumann } else { End::Dirichlet }
    }
    /// The boundary operator applied to `e(x)`; `sign` is −1 on the left and +1 on the right.
    fn apply(&self, e: &Expr, x: &str, sign: f64) -> Result<Expr, String> {
        let here = |e: &Expr| simplify(&substitute(e, x, &self.at));
        Ok(match &self.slope {
            None => here(e),
            Some(h) => simplify(&plus(here(&simplify(&differentiate(e, x)?)), times(times(num(sign), h.clone()), here(e)))),
        })
    }
}

struct Basis {
    x: String,
    interval: Interval,
    left: Side,
    right: Side,
    robin: bool,
}

/// Fourier data of one space factor.
struct Spectrum {
    finite: Vec<(Expr, Expr)>,
    general: Option<Coefficient>,
    mean: Expr,
}

enum Coefficient {
    /// already a function of `n`
    Fixed(Expr),
    /// factor and polynomial × exponential × sine/cosine data in the local coordinate
    Signals(Expr, Vec<Signal>),
}

impl Basis {
    fn new(x: &str, left: Side, right: Side) -> Result<Basis, String> {
        for s in [&left, &right] {
            if s.slope.as_ref().is_some_and(|h| value(h).is_none_or(|h| h < 0.)) {
                return Err(NEGATIVE.into());
            }
        }
        Ok(Basis::unchecked(x, left, right))
    }

    fn unchecked(x: &str, left: Side, right: Side) -> Basis {
        let length = simplify(&sub(right.at.clone(), left.at.clone()));
        Basis {
            x: x.into(),
            interval: Interval { a: left.at.clone(), length, ends: (left.end(), right.end()), values: (num(0.), num(0.)) },
            robin: left.robin() || right.robin(),
            left,
            right,
        }
    }

    fn insulated(&self) -> bool {
        !self.robin && self.interval.ends == (End::Neumann, End::Neumann)
    }

    fn frequency(&self) -> Expr {
        if !self.robin {
            return frequency(&self.interval);
        }
        // a Dirichlet end adds no phase and is left out
        let mut args: Vec<Expr> =
            [&self.left, &self.right].iter().filter_map(|s| s.slope.as_ref()).map(|h| simplify(&mul(h.clone(), self.interval.length.clone()))).collect();
        args.push(var("n"));
        let root = Expr::CallMulti("robinzero".into(), args);
        over(root, self.interval.length.clone())
    }

    fn offset(&self) -> Expr {
        if is_zero(&self.interval.a) { var(&self.x) } else { sub(var(&self.x), self.interval.a.clone()) }
    }

    fn shape(&self, w: &Expr) -> Expr {
        if !self.robin {
            return shape(&self.interval, w, &self.x);
        }
        let u = simplify(&mul(w.clone(), self.offset()));
        match &self.left.slope {
            None => call("sin", u),
            Some(h) => plus(times(w.clone(), call("cos", u.clone())), times(h.clone(), call("sin", u))),
        }
    }

    fn spectrum(&self, h: &Expr) -> Spectrum {
        if !self.robin {
            let (c, core) = crate::calculus::constant_factor(h, &self.x);
            let m = modes_of(&core, &self.x, &self.interval);
            let scale = |e: Expr| simplify(&times(c.clone(), e));
            return match m.finite {
                Some(f) => Spectrum { finite: f.into_iter().map(|(w, a)| (w, scale(a))).collect(), general: None, mean: scale(m.mean) },
                None => {
                    let general = match &m.general {
                        e if UniPoly::from_expr(&core, &self.x).is_some() => Coefficient::Fixed(scale(e.clone())),
                        e => match signals(&self.local(&core), &self.x) {
                            Some(list) => Coefficient::Signals(c.clone(), list),
                            None => Coefficient::Fixed(scale(e.clone())),
                        },
                    };
                    Spectrum { finite: vec![], general: Some(general), mean: scale(m.mean) }
                }
            };
        }
        let x = self.x.as_str();
        let (c, core) = crate::calculus::constant_factor(h, x);
        let core = self.local(&core);
        if let Some(list) = signals(&core, x) {
            return Spectrum { finite: vec![], general: Some(Coefficient::Signals(c, list)), mean: num(0.) };
        }
        let w = self.frequency();
        let area = self.quadrature(&core, &w);
        Spectrum { finite: vec![], general: Some(Coefficient::Fixed(times(c, over(area, self.norm(&w))))), mean: num(0.) }
    }

    /// `e` with the origin moved to the left end.
    fn local(&self, e: &Expr) -> Expr {
        if is_zero(&self.interval.a) { e.clone() } else { simplify(&substitute(e, &self.x, &add(var(&self.x), self.interval.a.clone()))) }
    }

    fn quadrature(&self, core: &Expr, w: &Expr) -> Expr {
        let swap = |e: &Expr| substitute(e, &self.x, &var("ξ"));
        let shape = substitute(&self.shape(w), &self.x, &add(var("ξ"), self.interval.a.clone()));
        Expr::Integral {
            var: "ξ".into(),
            lower: Box::new(num(0.)),
            upper: Box::new(self.interval.length.clone()),
            body: Box::new(mul(swap(core), simplify(&shape))),
        }
    }

    /// `∫ψ²`, for Robin ends from the phase form of the eigenfunction.
    fn norm(&self, w: &Expr) -> Expr {
        let half = simplify(&div(self.interval.length.clone(), num(2.)));
        if !self.robin {
            return half;
        }
        let w2 = pow(w.clone(), num(2.));
        let share = |s: &Side| s.slope.as_ref().map_or(num(0.), |h| over(h.clone(), mul(num(2.), add(pow(h.clone(), num(2.)), w2.clone()))));
        let norm = plus(half, plus(share(&self.left), share(&self.right)));
        match &self.left.slope {
            Some(h) => mul(norm, plus(w2, pow(h.clone(), num(2.)))),
            None => norm,
        }
    }

    /// Projection of a [Signal] in the local coordinate on the mode `n`:
    /// with `P'' + ω²P = h`, `∫hψ = [P'ψ − Pψ']`.
    fn project(&self, s: &Signal, w: &Expr, n: &Expr) -> Result<Expr, String> {
        let x = self.x.as_str();
        let p = Particular::new(s, &simplify(&pow(w.clone(), num(2.))), true).at(&var(x));
        let slope = simplify(&differentiate(&p, x)?);
        let length = &self.interval.length;
        let at = |e: &Expr, v: &Expr| simplify(&substitute(e, x, v));
        // (ψ, ψ') at both ends
        let (start, end) = if self.robin {
            let shape = self.local(&self.shape(w));
            let bend = differentiate(&shape, x)?;
            let start = match &self.left.slope {
                None => (num(0.), w.clone()),
                Some(h) => (w.clone(), times(h.clone(), w.clone())),
            };
            (start, (at(&shape, length), at(&bend, length)))
        } else {
            let sign = |k: Expr| simplify(&pow(num(-1.), k));
            let mixed = self.interval.ends.0 != self.interval.ends.1;
            // sin ωL and cos ωL without rounding
            let (sine, cosine) = if mixed { (sign(add(n.clone(), num(1.))), num(0.)) } else { (num(0.), sign(n.clone())) };
            if self.interval.ends.0 == End::Dirichlet {
                ((num(0.), w.clone()), (sine, times(w.clone(), cosine)))
            } else {
                ((num(1.), num(0.)), (cosine, minus(times(w.clone(), sine))))
            }
        };
        let bracket = |v: &Expr, (value, bend): (Expr, Expr)| less(times(at(&slope, v), value), times(at(&p, v), bend));
        Ok(less(bracket(length, end), bracket(&num(0.), start)))
    }

    fn coefficient(&self, c: &Coefficient, w: &Expr, n: &Expr) -> Result<Expr, String> {
        Ok(match c {
            Coefficient::Fixed(e) if *n == var("n") => e.clone(),
            Coefficient::Fixed(e) => simplify(&substitute(e, "n", n)),
            Coefficient::Signals(c, list) => {
                let area = list.iter().try_fold(num(0.), |sum, s| Ok::<_, String>(plus(sum, self.project(s, w, n)?)))?;
                simplify(&times(c.clone(), over(area, self.norm(w))))
            }
        })
    }

    /// Function that satisfies both end conditions for the data `left`, `right`:
    /// two space profiles, one per datum.
    fn lift(&self) -> Result<[Expr; 2], String> {
        let s = self.offset();
        let l = self.interval.length.clone();
        if self.insulated() {
            let bend = div(pow(s.clone(), num(2.)), mul(num(2.), l));
            return Ok([simplify(&sub(s, bend.clone())), simplify(&bend)]);
        }
        // rows act on α + βs
        let (a, b) = self.left.slope.as_ref().map_or((num(1.), num(0.)), |h| (minus(h.clone()), num(1.)));
        let (c, d) = self.right.slope.as_ref().map_or((num(1.), l.clone()), |h| (h.clone(), plus(num(1.), times(h.clone(), l))));
        let det = simplify(&less(times(a.clone(), d.clone()), times(b.clone(), c.clone())));
        if value(&det).is_none_or(|v| v.abs() < 1e-12) {
            return Err("Sınır koşulları tek bir denge çözümü belirlemiyor.".into());
        }
        Ok([
            simplify(&div(less(d, times(c, s.clone())), det.clone())),
            simplify(&div(plus(minus(b), times(a, s)), det)),
        ])
    }
}

/// What drives an amplitude.
#[derive(Clone)]
enum Drive {
    Value,
    Speed,
    Signal(Signal),
    /// any other source, kept as a Duhamel integral
    Free(Expr),
    /// data on the lower / upper side of a rectangle
    Lower,
    Upper,
}

#[allow(clippy::large_enum_variant)] // built once per problem
enum Kind {
    Heat { k: Expr, r: Expr },
    Wave { c2: Expr, r: Expr },
    /// `q'' − ω²q = g(y)`, sides in the coordinate `t`
    Steady { low: Side, high: Side },
}

struct Expansion {
    basis: Basis,
    kind: Kind,
    t: String,
}

impl Expansion {
    /// λ, W² or −ω² of a mode.
    fn stiffness(&self, w: &Expr) -> Expr {
        let w2 = || pow(w.clone(), num(2.));
        simplify(&match &self.kind {
            Kind::Heat { k, r } => less(times(k.clone(), w2()), r.clone()),
            Kind::Wave { c2, r } => less(times(c2.clone(), w2()), r.clone()),
            Kind::Steady { .. } => minus(w2()),
        })
    }

    fn second(&self) -> bool {
        !matches!(self.kind, Kind::Heat { .. })
    }

    fn pitch(&self, w: &Expr) -> Expr {
        match &self.kind {
            Kind::Wave { c2, r } if is_zero(r) => simplify(&mul(sqrt(c2.clone()), w.clone())),
            _ => simplify(&call("sqrt", self.stiffness(w))),
        }
    }

    fn respond(&self, drive: &Drive, w: &Expr) -> Result<Expr, String> {
        let t = var(&self.t);
        if let Kind::Steady { low, high } = &self.kind {
            return self.rectangle(drive, w, low, high);
        }
        if !self.second() {
            let rate = self.stiffness(w);
            let decay = |t: Expr| if zero(&rate) { num(1.) } else { exp(minus(mul(rate.clone(), t))) };
            return Ok(match drive {
                Drive::Value => decay(t),
                Drive::Signal(s) => {
                    let p = Particular::new(s, &rate, false);
                    less(p.at(&t), times(p.start(), decay(t)))
                }
                Drive::Free(g) => self.duhamel(times(decay(sub(t, var("τ"))), substitute(g, &self.t, &var("τ")))),
                _ => return Err("Geçersiz veri".into()),
            });
        }
        let pitch = self.pitch(w);
        let still = value(&pitch).is_some_and(|v| v.abs() < 1e-12);
        let cosine = |t: Expr| if still { num(1.) } else { call("cos", simplify(&mul(pitch.clone(), t))) };
        let sine = |t: Expr| if still { t } else { over(call("sin", simplify(&mul(pitch.clone(), t))), pitch.clone()) };
        Ok(match drive {
            Drive::Value => cosine(t),
            Drive::Speed => sine(t),
            Drive::Signal(s) => {
                let p = Particular::new(s, &self.stiffness(w), true);
                less(less(p.at(&t), times(p.start(), cosine(t.clone()))), times(simplify(&p.slope()), sine(t)))
            }
            Drive::Free(g) => self.duhamel(times(sine(sub(t, var("τ"))), substitute(g, &self.t, &var("τ")))),
            _ => return Err("Geçersiz veri".into()),
        })
    }

    fn duhamel(&self, body: Expr) -> Expr {
        Expr::Integral { var: "τ".into(), lower: Box::new(num(0.)), upper: Box::new(var(&self.t)), body: Box::new(body) }
    }

    fn rectangle(&self, drive: &Drive, w: &Expr, low: &Side, high: &Side) -> Result<Expr, String> {
        let y = var(&self.t);
        let height = simplify(&sub(high.at.clone(), low.at.clone()));
        let still = is_zero(w);
        // e1 decays upwards, e2 downwards; 1 and y for ω = 0
        let from_low = simplify(&sub(y.clone(), low.at.clone()));
        let from_high = simplify(&sub(high.at.clone(), y.clone()));
        let e = |d: Expr| exp(minus(mul(w.clone(), d)));
        let (e1, e2) = if still { (num(1.), from_low.clone()) } else { (e(from_low), e(from_high)) };
        let far = if still { num(1.) } else { e(height.clone()) };
        let (h1, h2) = (low.slope.clone(), high.slope.clone());
        let (b1, b2, t1, t2);
        if still {
            b1 = h1.clone().map_or(num(1.), minus);
            b2 = h1.map_or(num(0.), |_| num(1.));
            t1 = h2.clone().unwrap_or(num(1.));
            t2 = h2.map_or(height.clone(), |h| plus(num(1.), times(h, height.clone())));
        } else {
            b1 = h1.clone().map_or(num(1.), |h| minus(plus(w.clone(), h)));
            b2 = times(far.clone(), h1.map_or(num(1.), |h| less(w.clone(), h)));
            t1 = times(far, h2.clone().map_or(num(1.), |h| less(h, w.clone())));
            t2 = h2.map_or(num(1.), |h| plus(w.clone(), h));
        }
        let det = less(times(b1.clone(), t2.clone()), times(b2.clone(), t1.clone()));
        if still && value(&det).is_none_or(|v| v.abs() < 1e-12) {
            return Err("Dört kenarı da yalıtılmış dikdörtgende çözüm tek değil; en az bir kenarda u verilmeli.".into());
        }
        let lower = || over(less(times(t2.clone(), e1.clone()), times(t1.clone(), e2.clone())), det.clone());
        let upper = || over(less(times(b1.clone(), e2.clone()), times(b2.clone(), e1.clone())), det.clone());
        Ok(match drive {
            Drive::Lower => lower(),
            Drive::Upper => upper(),
            Drive::Signal(s) => {
                let p = Particular::new(s, &self.stiffness(w), true).at(&y);
                let (a, b) = (low.apply(&p, &self.t, -1.)?, high.apply(&p, &self.t, 1.)?);
                less(less(p, times(a, lower())), times(b, upper()))
            }
            _ => return Err("Dikdörtgende kaynak ve yan kenar verisi polinom, üstel veya sinüs/kosinüs çarpımı olmalı.".into()),
        })
    }

    /// `Σ` over all modes of the given `(space factor, drive)` pairs.
    fn sum(&self, parts: &[(Expr, Drive)]) -> Result<Expr, String> {
        let mut total = num(0.);
        let mut general: Vec<(Coefficient, &Drive)> = vec![];
        for (space, drive) in parts {
            if is_zero(space) {
                continue;
            }
            let s = self.basis.spectrum(space);
            if self.basis.insulated() && !is_zero(&s.mean) {
                total = plus(total, times(s.mean.clone(), self.respond(drive, &num(0.))?));
            }
            for (w, c) in &s.finite {
                total = plus(total, times(times(c.clone(), self.respond(drive, w)?), self.basis.shape(w)));
            }
            if let Some(c) = s.general {
                general.push((c, drive));
            }
        }
        let total = simplify(&total);
        if general.is_empty() {
            return Ok(total);
        }
        let w = self.basis.frequency();
        let mut special = BTreeSet::new();
        for n in 1..=200 {
            let here = simplify(&substitute(&w, "n", &num(n as f64)));
            let (stiffness, square) = (self.stiffness(&here), simplify(&pow(here.clone(), num(2.))));
            for (c, drive) in &general {
                let driven = matches!(drive, Drive::Signal(s) if Particular::resonant(s, &stiffness, self.second()));
                let shaped = matches!(c, Coefficient::Signals(_, list) if list.iter().any(|s| Particular::resonant(s, &square, true)));
                if driven || shaped {
                    special.insert(n);
                }
            }
        }
        let mut u = total;
        for &n in &special {
            let here = simplify(&substitute(&w, "n", &num(n as f64)));
            let mut amplitude = num(0.);
            for (c, drive) in &general {
                let c = self.basis.coefficient(c, &here, &num(n as f64))?;
                amplitude = plus(amplitude, times(c, self.respond(drive, &here)?));
            }
            u = plus(u, simplify(&times(amplitude, self.basis.shape(&here))));
        }
        let mut amplitude = num(0.);
        for (c, drive) in &general {
            amplitude = plus(amplitude, times(self.basis.coefficient(c, &w, &var("n"))?, self.respond(drive, &w)?));
        }
        let body = times(amplitude, self.basis.shape(&w));
        let mut from = 1;
        for stop in special.iter().copied().map(Some).chain([None]) {
            let end = stop.map_or(num_inf(), |s: i32| num((s - 1) as f64));
            if stop.is_none_or(|s| s > from) {
                u = plus(u, Expr::Sum { var: "n".into(), start: Box::new(num(from as f64)), end: Box::new(end), body: Box::new(body.clone()) });
            }
            from = stop.map_or(from, |s| s + 1);
        }
        Ok(u)
    }
}

/// Boundary sides of an interval in `x`, sorted.
fn sides(conditions: &[Condition], axis: usize, x: &str, other: &str) -> Result<Vec<Side>, String> {
    let mut out: Vec<(f64, Side)> = vec![];
    for c in conditions {
        if c.args[1 - axis] != var(other) || c.args[axis] == var(x) {
            continue;
        }
        let at = value(&c.args[axis]).ok_or("Sınır noktası sayı olmalı")?;
        let slope = match c.derivative.as_str() {
            "" => None,
            d if d == x => Some(num(0.)),
            "robin" => Some(c.robin.clone().ok_or("Sınır koşulu okunamadı")?),
            _ => return Err("Sınır koşulu u(a,t), u_x(a,t) veya u_x(a,t)+h·u(a,t) biçiminde olmalı".into()),
        };
        if free(&c.value).contains(x) {
            return Err("Sınır verisi yalnız öteki değişkene bağlı olabilir.".into());
        }
        out.push((at, Side { at: c.args[axis].clone(), slope, data: c.value.clone() }));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    if out.windows(2).any(|w| w[0].0 == w[1].0) {
        return Err("Aynı uçta iki sınır koşulu var".into());
    }
    let mut sides: Vec<Side> = out.into_iter().map(|p| p.1).collect();
    // u_x + H u: on the left the outward form is u_x − h u
    if let Some(Side { slope: Some(h), .. }) = sides.first_mut() {
        *h = simplify(&minus(h.clone()));
    }
    Ok(sides)
}

fn finish(p: &Problem, u: Expr, method: &str) -> Result<PdeSolution, String> {
    Ok(PdeSolution { solution: Expr::Equation(Box::new(var(&p.func)), Box::new(u)), method: method.into() })
}

fn expr_text(e: &Expr) -> String {
    crate::expr_to_latex(&simplify(e))
}

/// `a ≤ x ≤ b`, the form read back by the point evaluation.
fn span(i: &Interval, x: &str) -> String {
    format!("{} ≤ {x} ≤ {}", expr_text(&i.a), expr_text(&add(i.a.clone(), i.length.clone())))
}

/// Does the classical solver decline this boundary data?
pub(super) fn needed(p: &Problem, source: &Expr) -> bool {
    let boundary: Vec<&Condition> = p.conditions.iter().filter(|c| c.args[0] != var(&p.x)).collect();
    !is_zero(source)
        || boundary.len() == 1
        || boundary.iter().any(|c| c.derivative == "robin" || free(&c.value).contains(&p.t))
        || boundary.iter().any(|c| !is_zero(&c.value)) && (p.coeffs.get("").is_some_and(|r| !is_zero(r)) || boundary.iter().all(|c| c.derivative == p.x))
}

/// `u_t = k u_xx + r u + s(x,t)` or `u_tt = c² u_xx + r u + s(x,t)`.
pub(super) fn evolve(p: &Problem, wave: bool, k: &Expr, r: &Expr, source: &Expr) -> Result<PdeSolution, String> {
    if p.conditions.iter().any(|c| c.args[0] == var(&p.x) && !is_zero(&c.args[1])) {
        return Err("Başlangıç koşulu t = 0 için verilmeli.".into());
    }
    let (x, t) = (p.x.as_str(), p.t.as_str());
    let f = p.initial("").ok_or("u(x,0)=f(x) başlangıç koşulu gerekli")?;
    let g = if wave { p.initial(t).unwrap_or(num(0.)) } else { num(0.) };
    let source = separate(source, x, t)?;
    let ends = sides(&p.conditions, 0, x, t)?;
    let [left, right] = match &ends[..] {
        [] => return line(p, wave, k, r, &f, &g, &source),
        [only] => return half_line(p, wave, k, r, &f, &source, only),
        [l, r] => [l.clone(), r.clone()],
        _ => return Err("Aralığın iki ucunda birer sınır koşulu gerekli".into()),
    };
    let data = [left.data.clone(), right.data.clone()];
    let basis = Basis::new(x, left, right)?;
    let lift = basis.lift()?;
    let slope = |e: &Expr, v: &str| differentiate(e, v).map(|d| simplify(&d));
    let zero_time = |e: &Expr| simplify(&substitute(e, t, &num(0.)));

    // w = Σ data_i(t) lift_i(x) + equilibrium(x)
    let mut shift = num(0.);
    let mut forcing: Vec<(Expr, Expr)> = vec![];
    let (mut start, mut speed) = (f, g);
    for (v, profile) in data.iter().zip(&lift) {
        if is_zero(v) {
            continue;
        }
        shift = plus(shift, times(v.clone(), profile.clone()));
        let rate = slope(v, t)?;
        start = less(start, times(zero_time(v), profile.clone()));
        speed = less(speed, times(zero_time(&rate), profile.clone()));
        forcing.push((minus(if wave { slope(&rate, t)? } else { rate }), profile.clone()));
        forcing.push((simplify(&times(r.clone(), v.clone())), profile.clone()));
        let bend = slope(&slope(profile, x)?, x)?;
        forcing.push((simplify(&times(times(k.clone(), bend), v.clone())), num(1.)));
    }
    let mut equilibrium = num(0.);
    for (time, space) in source {
        // a steady source without a u term goes into the equilibrium profile
        if is_zero(r) && !basis.insulated() && !free(&time).contains(t) {
            let twice = symbolic_integrate(&space, x).and_then(|a| symbolic_integrate(&a, x));
            if let Ok(area) = twice {
                equilibrium = less(equilibrium, over(times(time, area), k.clone()));
                continue;
            }
        }
        forcing.push((time, space));
    }
    if !zero(&equilibrium) {
        let (a, b) = (basis.left.apply(&equilibrium, x, -1.)?, basis.right.apply(&equilibrium, x, 1.)?);
        let w = simplify(&less(less(equilibrium, times(a, lift[0].clone())), times(b, lift[1].clone())));
        start = less(start, w.clone());
        shift = plus(shift, w);
    }
    let kind = if wave { Kind::Wave { c2: k.clone(), r: r.clone() } } else { Kind::Heat { k: k.clone(), r: r.clone() } };
    let e = Expansion { basis, kind, t: t.into() };
    if wave && !is_zero(r) {
        let lowest = if e.basis.insulated() { num(0.) } else { substitute(&e.basis.frequency(), "n", &num(1.)) };
        if value(&e.stiffness(&lowest)).is_none_or(|v| v < 0.) {
            return Err("u teriminin katsayısı bazı modları kararsız yapıyor; bu durum desteklenmiyor.".into());
        }
    }
    let mut parts = vec![(simplify(&start), Drive::Value)];
    if wave {
        parts.push((simplify(&speed), Drive::Speed));
    }
    for (time, space) in forcing {
        if is_zero(&time) {
            continue;
        }
        match signals(&time, t) {
            Some(list) => parts.extend(list.into_iter().map(|s| (space.clone(), Drive::Signal(s)))),
            None => parts.push((space, Drive::Free(time))),
        }
    }
    let robin = e.basis.robin;
    let u = plus(simplify(&shift), e.sum(&parts)?);
    let mut method = format!("Sınır verisini taşıyan fonksiyon + özfonksiyon serisi ({} denklemi)", if wave { "dalga" } else { "ısı" });
    if robin {
        method.push_str("; robinzero(A,B,n): z + arctan(z/A) + arctan(z/B) = nπ kökü, robinzero(A,n) içinde B terimi yok");
    }
    method.push_str(&format!("; {}, {t} > 0", span(&e.basis.interval, &p.x)));
    finish(p, u, &method)
}

/// `u_xx + u_yy = s(x,y)` on a rectangle; every side carries u, u_n or a Robin condition.
pub(super) fn rectangle(p: &Problem, source: &Expr) -> Result<PdeSolution, String> {
    let (x, y) = (p.x.as_str(), p.t.as_str());
    let pair = |axis: usize| -> Result<[Side; 2], String> {
        let (a, b) = if axis == 0 { (x, y) } else { (y, x) };
        <[Side; 2]>::try_from(sides(&p.conditions, axis, a, b)?).map_err(|_| "Dikdörtgenin dört kenarında da koşul gerekli".to_string())
    };
    let ([left, right], [low, high]) = (pair(0)?, pair(1)?);
    for s in [&low, &high] {
        if s.slope.as_ref().is_some_and(|h| value(h).is_none_or(|h| h < 0.)) {
            return Err(NEGATIVE.into());
        }
    }
    let data = [left.data.clone(), right.data.clone()];
    let basis = Basis::new(x, left, right)?;
    let robin = basis.robin;
    let lift = basis.lift()?;
    let slope = |e: &Expr, v: &str| differentiate(e, v).map(|d| simplify(&d));
    let mut shift = num(0.);
    let mut forcing = separate(source, x, y)?;
    let (mut lower, mut upper) = (low.data.clone(), high.data.clone());
    for (v, profile) in data.iter().zip(&lift) {
        if is_zero(v) {
            continue;
        }
        shift = plus(shift, times(v.clone(), profile.clone()));
        lower = less(lower, times(low.apply(v, y, -1.)?, profile.clone()));
        upper = less(upper, times(high.apply(v, y, 1.)?, profile.clone()));
        forcing.push((minus(slope(&slope(v, y)?, y)?), profile.clone()));
        let bend = slope(&slope(profile, x)?, x)?;
        forcing.push((minus(simplify(&times(bend, v.clone()))), num(1.)));
    }
    let ends = (low.at.clone(), high.at.clone());
    let e = Expansion { basis, kind: Kind::Steady { low, high }, t: y.into() };
    let mut parts = vec![(simplify(&lower), Drive::Lower), (simplify(&upper), Drive::Upper)];
    for (time, space) in forcing {
        if is_zero(&time) {
            continue;
        }
        let list = signals(&time, y).ok_or("Dikdörtgende kaynak ve yan kenar verisi polinom, üstel veya sinüs/kosinüs çarpımı olmalı.")?;
        parts.extend(list.into_iter().map(|s| (space.clone(), Drive::Signal(s))));
    }
    let u = plus(simplify(&shift), e.sum(&parts)?);
    let mut method = String::from("Kenar verisini taşıyan fonksiyon + özfonksiyon serisi (dikdörtgende Laplace/Poisson)");
    if robin {
        method.push_str("; robinzero(A,B,n): z + arctan(z/A) + arctan(z/B) = nπ kökü, robinzero(A,n) içinde B terimi yok");
    }
    method.push_str(&format!("; {}, {} ≤ {y} ≤ {}", span(&e.basis.interval, x), expr_text(&ends.0), expr_text(&ends.1)));
    finish(p, u, &method)
}

/// `w(x,t)` with `w = data` or `w_x + H w = data` at each end; ends are `(position, H, data)`.
pub(super) fn carrier(x: &str, left: (Expr, Option<f64>, Expr), right: (Expr, Option<f64>, Expr)) -> Result<Expr, String> {
    let side = |(at, slope, data): (Expr, Option<f64>, Expr), sign: f64| Side { at, slope: slope.map(|h| num(sign * h + 0.)), data };
    let (left, right) = (side(left, -1.), side(right, 1.));
    let data = [left.data.clone(), right.data.clone()];
    let [a, b] = Basis::unchecked(x, left, right).lift()?;
    let [p, q] = data;
    Ok(simplify(&plus(times(p, a), times(q, b))))
}

// ---- unbounded domains --------------------------------------------------------------------

/// Duhamel's principle on the whole line.
fn line(p: &Problem, wave: bool, k: &Expr, r: &Expr, f: &Expr, g: &Expr, source: &[(Expr, Expr)]) -> Result<PdeSolution, String> {
    let (x, t) = (p.x.as_str(), p.t.as_str());
    if wave && !is_zero(r) {
        return Err("Tüm doğruda u terimli dalga denklemi desteklenmiyor.".into());
    }
    let lag = sub(var(t), var("τ"));
    let c = sqrt(k.clone());
    let mut u = num(0.);
    if !is_zero(f) {
        u = if wave {
            let ct = mul(c.clone(), var(t));
            div(add(substitute(f, x, &sub(var(x), ct.clone())), substitute(f, x, &add(var(x), ct))), num(2.))
        } else {
            p.heat_line(f, k)?.0
        };
        if !is_zero(r) {
            u = mul(exp(mul(r.clone(), var(t))), u);
        }
    }
    // response at time t to the speed h(x) given at time 0
    let strike = |h: &Expr| -> Result<Expr, String> {
        let area = symbolic_integrate(h, x)?;
        let ct = mul(c.clone(), var(t));
        Ok(div(sub(substitute(&area, x, &add(var(x), ct.clone())), substitute(&area, x, &sub(var(x), ct))), mul(num(2.), c.clone())))
    };
    if wave && !is_zero(g) {
        u = plus(u, strike(g)?);
    }
    for (time, space) in source {
        let mut kernel = if wave { strike(space)? } else { p.heat_line(space, k)?.0 };
        if !is_zero(r) {
            kernel = mul(exp(mul(r.clone(), var(t))), kernel);
        }
        let body = simplify(&mul(substitute(time, t, &var("τ")), substitute(&kernel, t, &lag)));
        let closed = symbolic_integrate(&body, "τ").ok().and_then(|a| {
            let e = simplify(&sub(substitute(&a, "τ", &var(t)), substitute(&a, "τ", &num(0.))));
            let env = HashMap::from([(x.to_string(), 0.37), (t.to_string(), 0.83)]);
            // symbolic parameters cannot be sampled and are accepted as integrated
            (free(&e).iter().any(|v| v != x && v != t) || eval(&e, &env).is_ok_and(f64::is_finite)).then_some(e)
        });
        u = plus(
            u,
            closed.unwrap_or_else(|| Expr::Integral { var: "τ".into(), lower: Box::new(num(0.)), upper: Box::new(var(t)), body: Box::new(body) }),
        );
    }
    finish(p, simplify(&u), "Duhamel ilkesi (tüm doğru)")
}

/// `u_t = k u_xx` on `x > a` with one condition at `a`; bounded for large `x`.
fn half_line(p: &Problem, wave: bool, k: &Expr, r: &Expr, f: &Expr, source: &[(Expr, Expr)], end: &Side) -> Result<PdeSolution, String> {
    let (x, t) = (p.x.as_str(), p.t.as_str());
    if wave || !is_zero(r) || !source.is_empty() || free(f).contains(x) {
        return Err(
            "Tek uçta sınır koşulu yalnız yarı sonsuz ortamda u_t = k u_xx ve sabit başlangıç değeri için destekleniyor; aralık için iki uçta da koşul verin."
                .into(),
        );
    }
    let s = if is_zero(&end.at) { var(x) } else { sub(var(x), end.at.clone()) };
    // unit step response at elapsed time d
    let spread = |d: &Expr| sqrt(mul(num(4.), mul(k.clone(), d.clone())));
    let step = |d: &Expr| -> Result<Expr, String> {
        let eta = div(s.clone(), spread(d));
        let tail = call("erfc", eta.clone());
        let bell = exp(neg(div(pow(s.clone(), num(2.)), mul(num(4.), mul(k.clone(), d.clone())))));
        Ok(match &end.slope {
            None => tail,
            // u_x = 1
            Some(h) if is_zero(h) => sub(mul(s.clone(), tail), mul(div(spread(d), sqrt(var("π"))), bell)),
            // u_x − h u = −h: surface exchange with a medium at 1
            Some(h) => {
                if value(h).is_none_or(|h| h < 0.) {
                    return Err(NEGATIVE.into());
                }
                let grow = exp(add(mul(h.clone(), s.clone()), mul(mul(pow(h.clone(), num(2.)), k.clone()), d.clone())));
                sub(tail, mul(grow, call("erfc", add(eta, mul(h.clone(), sqrt(mul(k.clone(), d.clone())))))))
            }
        })
    };
    // datum of the unit problem for v = u − f
    let level = match &end.slope {
        None => less(end.data.clone(), f.clone()),
        Some(h) if is_zero(h) => end.data.clone(),
        Some(h) => less(minus(over(end.data.clone(), h.clone())), f.clone()),
    };
    let level = simplify(&level);
    let first = simplify(&substitute(&level, t, &num(0.)));
    let mut u = plus(f.clone(), times(first, step(&var(t))?));
    let rate = simplify(&differentiate(&level, t)?);
    if !is_zero(&rate) {
        let body = mul(substitute(&rate, t, &var("τ")), step(&sub(var(t), var("τ")))?);
        u = plus(u, Expr::Integral { var: "τ".into(), lower: Box::new(num(0.)), upper: Box::new(var(t)), body: Box::new(body) });
    }
    finish(p, u, "Yarı sonsuz ortam, uzakta sınırlı çözüm (erfc)")
}

/// `n`-th positive root of `z + arctan(z/A) + arctan(z/B) = nπ`; `B` is infinite (term absent)
/// in the two-argument form `robinzero(A,n)`.
pub(crate) fn robin_zero(a: f64, b: f64, n: f64) -> Result<f64, String> {
    if !(a >= 0. && b >= 0.) || a + b == 0. || n.fract() != 0. || !(1.0..=1e6).contains(&n) {
        return Err("robinzero(A,B,n): A, B ≥ 0 (ikisi birden 0 değil), n pozitif tam sayı olmalı.".into());
    }
    let phase = |z: f64, h: f64| if h.is_infinite() { 0. } else { z.atan2(h) };
    let excess = |z: f64| z + phase(z, a) + phase(z, b) - n * std::f64::consts::PI;
    let (mut lo, mut hi) = ((n - 1.) * std::f64::consts::PI, n * std::f64::consts::PI);
    let mut z = 0.5 * (lo + hi);
    for _ in 0..80 {
        let f = excess(z);
        if f > 0. { hi = z } else { lo = z }
        let part = |h: f64| if h.is_infinite() { 0. } else { h / (h * h + z * z) };
        let step = z - f / (1. + part(a) + part(b));
        let next = if step > lo && step < hi { step } else { 0.5 * (lo + hi) };
        if (next - z).abs() <= 1e-15 * (1. + z) {
            return Ok(next);
        }
        z = next;
    }
    Ok(z)
}
