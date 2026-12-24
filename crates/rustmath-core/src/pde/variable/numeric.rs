//! Method of lines with a second, independently refined spatial stencil.
use super::*;
use crate::interval::{Interval as Range, eval_interval};

/// A numerical estimate, never an exact symbolic solution.
#[derive(Debug, Clone, PartialEq)]
pub struct PdeEstimate {
    /// Approximation on the finest accepted mesh.
    pub value: f64,
    /// Empirical absolute error from refinement, not a rigorous enclosure.
    pub error_estimate: f64,
    /// Method, mesh size and domain.
    pub method: String,
}

/// Method-of-lines value for a regular interval problem. Boundary data are
/// carried by a separate function. A disagreement between grids is an error.
pub(super) fn estimate(equation: &str, conditions: &[&str], point: &[(&str, f64)]) -> Result<PdeEstimate, String> {
    crate::calculus::big_stack(move || {
        let (func, vars, r) = read_equation(equation)?;
        let p = read_problem(func, vars, r, conditions)?;
        let names = free(&p.residual)
            .into_iter()
            .filter(|v| *v == p.func || v.starts_with(&format!("{}_", p.func)))
            .collect::<Vec<_>>();
        let rest = crate::linear::decompose(&p.residual, &names)?.1;
        let d = Evolution::parse(&p, Some(&rest))?;
        let [l, r] = &d.ends[..] else { return Err(DATA.into()) };
        if point.len() != 2 || p.t != "t" || !is_zero(&d.start) || d.ends.iter().any(|e| e.kind == BoundaryKind::Bounded) {
            return Err(DATA.into());
        }
        let coordinate = |key: &str| {
            point
                .iter()
                .find(|(v, y)| *v == key && y.is_finite())
                .map(|(_, y)| *y)
                .ok_or("Nokta iki sonlu koordinat içermeli.")
        };
        let (x, t) = (coordinate(&p.x)?, coordinate(&p.t)?);
        if !(l.at..=r.at).contains(&x) || t < 0. {
            return Err("Nokta çözüm bölgesinin dışında.".into());
        }
        check_data(&p, &d, (l.at, r.at), false)?;
        let lead = get(&p, if d.wave { "tt" } else { "t" });
        let timed = [&d.a, &d.b, &d.c].iter().any(|e| free(e).contains("t"));
        // A polynomial time factor t^m may vanish at the initial instant.
        // Remove it only for the positivity proof; no time step samples t=0.
        let positive_part = if !d.wave && timed {
            crate::poly::MultiPoly::from_expr(&d.a).and_then(|poly| {
                let power = poly.terms.keys().map(|m| m.get("t").copied().unwrap_or(0)).min()?;
                if power == 0 {
                    return None;
                }
                let terms = poly
                    .terms
                    .into_iter()
                    .map(|(mut m, c)| {
                        let n = m.remove("t").unwrap() - power;
                        if n > 0 {
                            m.insert("t".into(), n);
                        }
                        (m, c)
                    })
                    .collect();
                Some(crate::poly::MultiPoly { terms }.to_expr())
            })
        } else {
            None
        };
        let mut max_a: f64 = 0.;
        for i in 0..64 {
            let bound = |j| l.at + (r.at - l.at) * j as f64 / 64.;
            let env = HashMap::from([
                (
                    p.x.clone(),
                    Range {
                        lo: bound(i),
                        hi: bound(i + 1),
                    },
                ),
                ("t".into(), Range { lo: 0., hi: t }),
            ]);
            let bounds = |e| {
                eval_interval(e, &env)
                    .filter(|r| r.lo.is_finite() && r.hi.is_finite())
                    .ok_or(DOMAIN)
            };
            let (w, a) = (bounds(&lead)?, bounds(&d.a)?);
            if w.lo <= 0. && w.hi >= 0. || bounds(positive_part.as_ref().unwrap_or(&d.a))?.lo <= 0. {
                return Err("Düzenli aralıkta ağırlık sıfırdan farklı, yayılım pozitif olmalı.".into());
            }
            bounds(&d.b)?;
            bounds(&d.c)?;
            max_a = max_a.max(a.hi);
        }
        if t == 0. {
            let env = super::point(&p, x, 0.);
            let initial = eval(&d.f, &env)? + eval(&d.shift, &env)?;
            return Ok(PdeEstimate {
                value: initial,
                error_estimate: 0.,
                method: "SAYISAL — verilen başlangıç koşulu, t = 0".into(),
            });
        }
        let problem = Mesh {
            p: &p,
            d: &d,
            x,
            t,
            timed,
            max_a,
        };
        let lifted = eval(&d.shift, &super::point(&p, x, t))?;
        let mut previous = problem.run(96, false)?;
        let mut delta = f64::INFINITY;
        for n in [192, 384, 768, 1536] {
            let fine = problem.run(n, true)?;
            let error = (fine - previous).abs();
            if error < 2e-5 * (1. + fine.abs()) && error <= delta * 0.65 + 1e-10 {
                // A coprime grid avoids sharing all the nodes of a mode
                // whose zeros happen to coincide with both nested grids.
                let other = problem.run(n - 1, false)?;
                let estimate = error.max((fine - other).abs());
                if estimate < 2e-5 * (1. + fine.abs()) {
                    return Ok(PdeEstimate {
                        value: fine + lifted,
                        error_estimate: estimate.max(1e-12 * (1. + fine.abs())),
                        method: format!(
                            "SAYISAL — çizgiler yöntemi, iki şema, {n} aralık; {} ≤ {} ≤ {}, t ≥ 0",
                            l.at, p.x, r.at
                        ),
                    });
                }
            }
            delta = error;
            previous = fine;
        }
        Err("Sayısal ağ inceltmeleri uyuşmadı; güvenilir değer verilemez.".into())
    })
}

struct Mesh<'a> {
    p: &'a Problem,
    d: &'a Evolution,
    x: f64,
    t: f64,
    timed: bool,
    max_a: f64,
}
type Row = [f64; 3];

impl Mesh<'_> {
    // L = a/p (p u')' + c u with (log p)'=b/a. Use the local exponential
    // integrating factor at half nodes and compare with centered differences.
    fn operator(&self, n: usize, h: f64, t: f64, fitted: bool) -> Result<Vec<Row>, String> {
        let mut rows = vec![];
        for i in 0..=n {
            let env = point(self.p, self.d.ends[0].at + h * i as f64, t);
            let (a, b, c) = (eval(&self.d.a, &env)?, eval(&self.d.b, &env)?, eval(&self.d.c, &env)?);
            let z = b * h / (2. * a);
            let rate = |z: f64| a / (h * h) * if fitted { z.exp() } else { 1. + z };
            let (left, right) = (rate(-z), rate(z));
            if left <= 0. || right <= 0. {
                return Err("Sürüklenme bu ağ için çok büyük.".into());
            }
            let center = c - left - right;
            let row = if i == 0 || i == n {
                match self.d.ends[usize::from(i == n)].kind {
                    BoundaryKind::Value => [0.; 3],
                    BoundaryKind::Slope(s) if i == 0 => [0., center + 2. * h * s * left, left + right],
                    BoundaryKind::Slope(s) => [left + right, center - 2. * h * s * right, 0.],
                    _ => return Err(DATA.into()),
                }
            } else {
                [left, center, right]
            };
            rows.push(row)
        }
        Ok(rows)
    }

    fn run(&self, n: usize, fitted: bool) -> Result<f64, String> {
        let (lo, hi) = (self.d.ends[0].at, self.d.ends[1].at);
        let h = (hi - lo) / n as f64;
        let init = |f: &Expr| {
            (0..=n)
                .map(|i| eval(f, &point(self.p, lo + h * i as f64, 0.)))
                .collect::<Result<Vec<_>, _>>()
        };
        let mut u = init(&self.d.f)?;
        let mut v = init(&self.d.g)?;
        let steps = if self.d.wave {
            (self.t * self.max_a.sqrt() * 2. / h).ceil().max(n as f64) as usize
        } else {
            n
        };
        if steps > 12000 || self.timed && n > 768 {
            return Err("Ağ boyutu güvenilir hesap sınırını aşıyor.".into());
        }
        let dt = self.t / steps as f64;
        let mut rows = if self.timed {
            Vec::new()
        } else {
            self.operator(n, h, 0., fitted)?
        };
        let mut rhs = vec![0.; n + 1];
        let mut upper = vec![0.; n + 1];
        // Implicit midpoint on displacement/velocity, or Crank–Nicolson
        // with two backward Euler half-steps for nonsmooth heat data.
        let heat = !self.d.wave;
        let driven = !is_zero(&self.d.source);
        let steady = !free(&self.d.source).contains("t");
        let mut force = vec![0.; n + 1];
        for j in 0..steps + usize::from(heat) {
            let startup = heat && j < 2;
            let step = if startup { dt / 2. } else { dt };
            if self.timed {
                let t = if startup {
                    step * (j + 1) as f64
                } else {
                    dt * ((j - usize::from(heat)) as f64 + 0.5)
                };
                rows = self.operator(n, h, t, fitted)?;
            }
            let alpha = if heat { dt / 2. } else { dt * dt / 4. };
            if driven && (j == 0 || !steady) {
                let now = if startup { step * (j + 1) as f64 } else { dt * ((j - usize::from(heat)) as f64 + 0.5) };
                for (i, value) in force.iter_mut().enumerate() {
                    let held = (i == 0 && self.d.ends[0].kind == BoundaryKind::Value) || (i == n && self.d.ends[1].kind == BoundaryKind::Value);
                    *value = if held { 0. } else { eval(&self.d.source, &point(self.p, lo + h * i as f64, now))? };
                }
            }
            for i in 0..=n {
                let [a, b, c] = rows[i];
                let prev = i.saturating_sub(1);
                let next = (i + 1).min(n);
                let lu = a * u[prev] + b * u[i] + c * u[next];
                let y = u[i] + if heat { 0. } else { step * v[i] } + if startup { alpha * force[i] } else { alpha * (lu + 2. * force[i]) };
                let pivot = 1. - alpha * b + if i == 0 { 0. } else { alpha * a * upper[prev] };
                if !pivot.is_finite() || pivot <= 1e-14 {
                    return Err("Sayısal çözüm kararsız.".into());
                }
                upper[i] = -alpha * c / pivot;
                rhs[i] = (y + if i == 0 { 0. } else { alpha * a * rhs[prev] }) / pivot;
            }
            for i in (0..n).rev() {
                rhs[i] -= upper[i] * rhs[i + 1];
            }
            if !heat && dt > 0. {
                for i in 0..=n {
                    v[i] = 2. * (rhs[i] - u[i]) / dt - v[i]
                }
            }
            std::mem::swap(&mut rhs, &mut u);
        }
        let index = (self.x - lo) / h;
        let first = (index as usize).saturating_sub(1).min(n - 3);
        let mut y = 0.;
        for (i, &value) in u.iter().enumerate().skip(first).take(4) {
            let weight = (first..first + 4)
                .filter(|j| *j != i)
                .map(|j| (index - j as f64) / (i as f64 - j as f64))
                .product::<f64>();
            y += weight * value
        }
        if y.is_finite() {
            Ok(y)
        } else {
            Err("Sayısal çözüm sonlu değil.".into())
        }
    }
}
