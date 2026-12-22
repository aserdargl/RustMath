//! Whole-space kernels and characteristics.
use super::*;
use crate::calculus::substitute_many;
use crate::linear::{cofactor, determinant as det};

fn factors(e: &Expr, out: &mut Vec<Expr>) {
    if let Expr::Mul(a, b) = e {
        factors(a, out);
        factors(b, out)
    } else {
        out.push(e.clone())
    }
}

impl ProblemNd {
    pub(super) fn whole(&self) -> Result<(Expr, String), String> {
        let f = self.initial.as_ref().ok_or("Başlangıç değeri eksik.")?;
        match &self.op {
            Operator::Transport(a) => {
                let shift = |time: Expr| {
                    self.coordinates
                        .iter()
                        .zip(a)
                        .map(|(v, s)| simplify(&sub(var(v), mul(s.clone(), time.clone()))))
                        .collect::<Vec<_>>()
                };
                let move_by = |e: &Expr, time: Expr| {
                    let y = shift(time);
                    let args = self
                        .coordinates
                        .iter()
                        .zip(&y)
                        .map(|(v, y)| (v.as_str(), y))
                        .collect::<Vec<_>>();
                    substitute_many(e, &args)
                };
                let mut u = move_by(f, var("t"));
                if !is_zero(&self.source) {
                    let s = var("ξ");
                    let g = move_by(&substitute(&self.source, "t", &s), sub(var("t"), s));
                    let area = if let Ok(p) = symbolic_integrate(&g, "ξ") {
                        sub(substitute(&p, "ξ", &var("t")), substitute(&p, "ξ", &num(0.)))
                    } else {
                        Expr::Integral {
                            var: "ξ".into(),
                            lower: Box::new(num(0.)),
                            upper: Box::new(var("t")),
                            body: Box::new(g),
                        }
                    };
                    u = add(u, area);
                }
                let u = simplify(&u);
                self.verify(&u, &self.source, &[], Some((f, false)), None)?;
                Ok((u, "Taşınım (karakteristikler boyunca kaynak integrali)".into()))
            }
            Operator::Heat { diffusion, reaction } => {
                let mut terms = vec![];
                split_sum(f, false, &mut terms);
                let mut u = num(0.);
                for (e, minus) in terms {
                    if is_zero(&e) {
                        continue;
                    }
                    let g = self
                        .gaussian(&e, diffusion)
                        .ok_or("Tüm uzayda negatif tanımlı Gauss üssü gerekli.")?;
                    let g = simplify(&mul(g, exp(mul(reaction.clone(), var("t")))));
                    self.verify(&g, &num(0.), &[], Some((&e, false)), None)?;
                    u = add(u, if minus { neg(g) } else { g });
                }
                Ok((simplify(&u), "Tüm uzayda Gauss ısı çekirdeği (t ≥ 0)".into()))
            }
            Operator::Wave { speed2 } => {
                let mut u = num(0.);
                for (profile, speed) in [(f, false), (self.velocity.as_ref().unwrap(), true)] {
                    let mut terms = vec![];
                    split_sum(profile, false, &mut terms);
                    for (e, minus) in terms {
                        if is_zero(&e) {
                            continue;
                        }
                        let mut parts = vec![];
                        factors(&e, &mut parts);
                        let mut freq = num(0.);
                        for part in parts {
                            if value(&part).is_some() {
                                continue;
                            }
                            let Expr::Call(name, arg) = part else {
                                return Err("Düzlem dalga için sinüs veya kosinüs gerekli.".into());
                            };
                            if !matches!(name.as_str(), "sin" | "cos") {
                                return Err("Düzlem dalga bekleniyor.".into());
                            }
                            for v in &self.coordinates {
                                let k = simplify(&differentiate(&arg, v)?);
                                if value(&k).is_none() {
                                    return Err("Dalga fazı doğrusal olmalı.".into());
                                }
                                freq = add(freq, square(k));
                            }
                        }
                        let mode = simplify(&mul(e.clone(), wave_factor(speed2, freq, speed)));
                        self.verify(&mode, &num(0.), &[], Some((&e, speed)), None)?;
                        u = add(u, if minus { neg(mode) } else { mode });
                    }
                }
                Ok((simplify(&u), "Tüm uzayda düzlem dalgaların toplamı".into()))
            }
            _ => Err("Laplace/Poisson için kutu gerekli.".into()),
        }
    }

    // f = c exp(d − (x−m)^T A (x−m)), B = I + 4kt A.
    // Convolution replaces A with B^{-1} A and divides the height by sqrt(det B).
    fn gaussian(&self, e: &Expr, k: &Expr) -> Option<Expr> {
        let mut parts = vec![];
        factors(e, &mut parts);
        let (mut coefficient, mut exponent) = (num(1.), num(0.));
        for p in parts {
            match p {
                Expr::Call(f, a) if f == "exp" => exponent = add(exponent, *a),
                Expr::Pow(b, a) if *b == var("e") => exponent = add(exponent, *a),
                _ if value(&p).is_some() => coefficient = mul(coefficient, p),
                _ => return None,
            }
        }
        let n = self.coordinates.len();
        let origin = |e: &Expr| {
            simplify(
                &self
                    .coordinates
                    .iter()
                    .fold(e.clone(), |e, v| substitute(&e, v, &num(0.))),
            )
        };
        let mut matrix = vec![];
        let mut linear = vec![];
        let mut diagonal = true;
        for (i, v) in self.coordinates.iter().enumerate() {
            let first = simplify(&differentiate(&exponent, v).ok()?);
            linear.push(origin(&first));
            let mut row = vec![];
            for (j, w) in self.coordinates.iter().enumerate() {
                let a = simplify(&div(neg(differentiate(&first, w).ok()?), num(2.)));
                if i != j && value(&a)? != 0. {
                    diagonal = false;
                }
                row.push(a);
            }
            matrix.push(row);
        }
        let time = mul(num(4.), mul(k.clone(), var("t")));
        let mut height = origin(&exponent);
        if diagonal {
            let mut spread = num(1.);
            let mut quadratic = num(0.);
            for (i, v) in self.coordinates.iter().enumerate() {
                let a = &matrix[i][i];
                if value(a)? <= 0. {
                    return None;
                }
                let m = simplify(&div(linear[i].clone(), mul(num(2.), a.clone())));
                height = add(height, mul(a.clone(), square(m.clone())));
                let width = add(num(1.), mul(time.clone(), a.clone()));
                quadratic = add(quadratic, div(mul(a.clone(), square(sub(var(v), m))), width.clone()));
                spread = mul(spread, width);
            }
            return Some(mul(coefficient, div(exp(sub(height, quadratic)), sqrt(spread))));
        }
        if n > 4 {
            return None;
        }
        for i in 1..=n {
            let leading = matrix[..i].iter().map(|r| r[..i].to_vec()).collect::<Vec<_>>();
            if value(&det(&leading))? <= 0. {
                return None;
            }
        }
        let mut shifted = vec![];
        let d = det(&matrix);
        for (i, v) in self.coordinates.iter().enumerate() {
            let m = simplify(&div(
                sum((0..n).map(|j| mul(cofactor(&matrix, j, i), linear[j].clone()))),
                mul(num(2.), d.clone()),
            ));
            height = add(height, div(mul(m.clone(), linear[i].clone()), num(2.)));
            shifted.push(simplify(&sub(var(v), m)));
        }
        let b = matrix
            .iter()
            .enumerate()
            .map(|(i, r)| {
                r.iter()
                    .enumerate()
                    .map(|(j, a)| simplify(&add(num(if i == j { 1. } else { 0. }), mul(a.clone(), time.clone()))))
                    .collect()
            })
            .collect::<Vec<Vec<_>>>();
        let det_b = det(&b);
        let ax = matrix
            .iter()
            .map(|r| simplify(&sum(r.iter().zip(&shifted).map(|(a, x)| mul(a.clone(), x.clone())))))
            .collect::<Vec<_>>();
        let q = sum((0..n).map(|i| {
            mul(
                shifted[i].clone(),
                sum((0..n).map(|j| mul(cofactor(&b, j, i), ax[j].clone()))),
            )
        }));
        Some(mul(
            coefficient,
            div(exp(sub(height, div(q, det_b.clone()))), sqrt(det_b)),
        ))
    }
}

pub(super) fn wave_factor(c2: &Expr, lambda: Expr, speed: bool) -> Expr {
    if is_zero(&lambda) {
        return if speed { var("t") } else { num(1.) };
    }
    let w = sqrt(mul(c2.clone(), lambda));
    let phase = mul(w.clone(), var("t"));
    if speed {
        div(call("sin", phase), w)
    } else {
        call("cos", phase)
    }
}
