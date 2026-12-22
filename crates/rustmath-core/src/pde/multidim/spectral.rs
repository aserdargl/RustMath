//! Tensor-product spectral projections. Each axis contributes its finite modes
//! or a single indexed family, plus a separate Neumann mean when applicable.
use super::*;
use whole::wave_factor;

#[derive(Clone)]
struct Mode {
    shape: Expr,
    amplitude: Expr,
    lambda: Expr,
    indices: Vec<String>,
}

#[derive(Clone, Copy)]
enum Data {
    Initial(bool),
    Source,
    Face(usize, usize),
}

fn multiply(a: &Mode, b: &Mode) -> Mode {
    Mode {
        shape: simplify(&mul(a.shape.clone(), b.shape.clone())),
        amplitude: simplify(&mul(a.amplitude.clone(), b.amplitude.clone())),
        lambda: simplify(&add(a.lambda.clone(), b.lambda.clone())),
        indices: a.indices.iter().chain(&b.indices).cloned().collect(),
    }
}

fn projection(f: &Expr, x: &str, axis: &Interval, index: &str) -> Vec<Mode> {
    let modes = modes_of(f, x, axis);
    let mut out = vec![];
    if !is_zero(&modes.mean) {
        out.push(Mode {
            amplitude: modes.mean,
            shape: num(1.),
            lambda: num(0.),
            indices: vec![],
        });
    }
    if let Some(finite) = modes.finite {
        for (w, c) in finite {
            out.push(Mode {
                shape: shape(axis, &w, x),
                amplitude: c,
                lambda: square(w),
                indices: vec![],
            });
        }
    } else {
        let w = substitute(&frequency(axis), "n", &var(index));
        out.push(Mode {
            shape: shape(axis, &w, x),
            amplitude: substitute(&modes.general, "n", &var(index)),
            lambda: square(w),
            indices: vec![index.into()],
        });
    }
    out
}

// A rectangular partial sum of a product factors into one-dimensional sums.
// Evaluate those instead of sampling a few diagonals of a multiple series.
fn traces(modes: &[Mode], samples: &[Env]) -> Result<Vec<f64>, String> {
    let mut total = vec![0.; samples.len()];
    for m in modes {
        let mut points = samples.to_vec();
        let index = m.indices.first();
        let count = if index.is_none() {
            1
        } else if has_integral(&m.amplitude) {
            48
        } else {
            160
        };
        for j in 1..=count {
            let mut amplitude = None;
            for (v, point) in total.iter_mut().zip(&mut points) {
                if let Some(v) = index {
                    point.insert(v.clone(), j as f64);
                }
                if amplitude.is_none() {
                    amplitude = Some(coefficient(&m.amplitude, point)?);
                }
                *v += amplitude.unwrap() * eval(&m.shape, point)?;
            }
        }
    }
    Ok(total)
}

// The answer retains an exact definite integral for general product data.
// For validation use independent composite Simpson quadrature on [0,L].
fn coefficient(e: &Expr, env: &Env) -> Result<f64, String> {
    match e {
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            let (a, b) = (eval(lower, env)?, eval(upper, env)?);
            let mut point = env.clone();
            let mut sum = 0.;
            let h = (b - a) / 768.;
            for j in 0..=768 {
                point.insert(var.clone(), a + j as f64 * h);
                let weight = if j == 0 || j == 768 {
                    1.
                } else if j % 2 == 0 {
                    2.
                } else {
                    4.
                };
                sum += weight * eval(body, &point)?;
            }
            Ok(h * sum / 3.)
        }
        Expr::Mul(a, b) => Ok(coefficient(a, env)? * coefficient(b, env)?),
        Expr::Div(a, b) => Ok(coefficient(a, env)? / coefficient(b, env)?),
        _ => eval(e, env),
    }
}
fn has_integral(e: &Expr) -> bool {
    let mut found = matches!(e, Expr::Integral { .. });
    e.map_children(&mut |a| {
        found |= has_integral(a);
        num(0.)
    });
    found
}

fn factor(e: &Expr, variables: &[String], parts: &mut [Expr], scale: &mut Expr) -> bool {
    let names = free(e);
    let indices = variables
        .iter()
        .enumerate()
        .filter(|(_, v)| names.contains(*v))
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    match &indices[..] {
        [] => *scale = mul(scale.clone(), e.clone()),
        &[i] => parts[i] = mul(parts[i].clone(), e.clone()),
        _ => match e {
            Expr::Mul(a, b) => return factor(a, variables, parts, scale) && factor(b, variables, parts, scale),
            Expr::Div(a, b) if value(b).is_some() => {
                *scale = div(scale.clone(), *b.clone());
                return factor(a, variables, parts, scale);
            }
            Expr::Neg(a) => {
                *scale = neg(scale.clone());
                return factor(a, variables, parts, scale);
            }
            _ => return false,
        },
    }
    true
}

impl ProblemNd {
    fn compatible(&self) -> Result<(), String> {
        for (i, a) in self.axes.iter().enumerate() {
            let x = &self.coordinates[i];
            for (side, (kind, data)) in [(a.ends.0, &a.values.0), (a.ends.1, &a.values.1)]
                .into_iter()
                .enumerate()
            {
                let pos = if side == 0 { 0. } else { value(&a.length).unwrap() };
                for f in self.initial.iter().chain(&self.velocity) {
                    let trace = if kind == End::Dirichlet {
                        f.clone()
                    } else {
                        simplify(&differentiate(f, x)?)
                    };
                    for k in 0..5 {
                        let mut env = self.sample(k);
                        env.insert(x.clone(), pos);
                        close(eval(&trace, &env)?, 0., 1e-8)
                            .map_err(|_| format!("Başlangıç verisi {x} = {pos} yüzüyle uyumsuz."))?;
                    }
                }
                if self.initial.is_some() {
                    continue;
                }
                for (j, b) in self.axes[..i].iter().enumerate() {
                    for (q, other) in [(0., &b.values.0), (value(&b.length).unwrap(), &b.values.1)] {
                        for k in 0..5 {
                            let mut env = self.sample(k);
                            env.insert(x.clone(), pos);
                            env.insert(self.coordinates[j].clone(), q);
                            close(eval(data, &env)?, eval(other, &env)?, 1e-8)
                                .map_err(|_| "Komşu yüz değerleri ortak kenarda uyuşmuyor.")?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn project(&self, f: &Expr, kind: Data) -> Result<Vec<Mode>, String> {
        let mut terms = vec![];
        split_sum(f, false, &mut terms);
        let mut all = vec![];
        let samples = (0..4).map(|k| self.sample(k)).collect::<Vec<_>>();
        let mut reconstructed = [0.; 4];
        let mut infinite = false;
        for (term, minus) in terms {
            if is_zero(&term) {
                continue;
            }
            let mut parts = vec![num(1.); self.axes.len()];
            let mut scale = if minus { num(-1.) } else { num(1.) };
            if !factor(&term, &self.coordinates, &mut parts, &mut scale) {
                let Some(poly) = crate::poly::MultiPoly::from_expr(&term) else {
                    return Err("Veri tek değişkenli çarpımların toplamı olmalı.".into());
                };
                let expanded = poly.to_expr();
                if expanded == term {
                    return Err("Polinom çarpanlarına ayrılamadı.".into());
                }
                let expanded = if minus { neg(expanded) } else { expanded };
                let modes = self.project(&expanded, kind)?;
                infinite |= modes.iter().any(|m| !m.indices.is_empty());
                for (env, r) in samples.iter().zip(&mut reconstructed) {
                    *r += eval(&expanded, env)?;
                }
                all.extend(modes);
                continue;
            }
            let mut modes = vec![Mode {
                shape: num(1.),
                amplitude: simplify(&scale),
                lambda: num(0.),
                indices: vec![],
            }];
            let mut values = [value(&scale).ok_or("Sabit çarpan sayısal olmalı.")?; 4];
            for (i, (x, axis)) in self.coordinates.iter().zip(&self.axes).enumerate() {
                if matches!(kind,Data::Face(j,_) if i==j) {
                    continue;
                }
                let mut index = format!("n_{}", i + 1);
                while self.params.contains_key(&index) {
                    index.push('i');
                }
                let profile = simplify(&parts[i]);
                let axis_modes = projection(&profile, x, axis, &index);
                let series = axis_modes.iter().any(|m| !m.indices.is_empty());
                infinite |= series;
                for ((env, v), partial) in samples.iter().zip(&mut values).zip(traces(&axis_modes, &samples)?) {
                    close(partial, eval(&profile, env)?, if series { 0.012 } else { 1e-8 })?;
                    *v *= partial;
                }
                if modes.len() * axis_modes.len() > 512 {
                    return Err("Çok fazla özfonksiyon çarpımı.".into());
                }
                modes = modes
                    .iter()
                    .flat_map(|m| axis_modes.iter().map(move |a| multiply(m, a)))
                    .collect();
            }
            for (total, v) in reconstructed.iter_mut().zip(values) {
                *total += v;
            }
            all.extend(modes);
        }
        for (env, v) in samples.iter().zip(reconstructed) {
            close(v, eval(f, env)?, if infinite { 0.025 } else { 1e-8 })?;
        }
        Ok(all)
    }

    fn component(&self, m: Mode, data: Data) -> Result<Expr, String> {
        let Mode {
            shape,
            amplitude,
            lambda,
            indices,
        } = m;
        // Each sine/cosine has eigenvalue -w² and satisfies its two ends for
        // every positive integer index. The product thus contributes -Σw².
        let (factor, source, initial, face) = match data {
            Data::Initial(speed) => {
                let time = match &self.op {
                    Operator::Heat { diffusion, reaction } => {
                        exp(mul(sub(reaction.clone(), mul(diffusion.clone(), lambda)), var("t")))
                    }
                    Operator::Wave { speed2 } => wave_factor(speed2, lambda, speed),
                    _ => return Err("Zamana bağlı denklem gerekli.".into()),
                };
                (time, num(0.), Some((&shape, speed)), None)
            }
            Data::Source => (div(num(-1.), lambda), shape.clone(), None, None),
            Data::Face(i, side) => {
                let w = sqrt(lambda);
                let l = self.axes[i].length.clone();
                let v = var(&self.coordinates[i]);
                let d = if side == 1 { v } else { sub(l.clone(), v) };
                // sinh(w d)/sinh(w L), written without growing exponentials.
                let h = mul(w.clone(), l);
                let r = mul(w, d);
                let profile = div(
                    sub(exp(sub(r.clone(), h.clone())), exp(neg(add(r, h.clone())))),
                    sub(num(1.), exp(mul(num(-2.), h))),
                );
                (profile, num(0.), None, Some((i, side, &shape)))
            }
        };
        let u = simplify(&mul(shape.clone(), factor));
        self.verify(&u, &source, &indices, initial, face)?;
        let mut expr = simplify(&mul(amplitude, u));
        for index in indices.into_iter().rev() {
            expr = Expr::Sum {
                var: index,
                start: Box::new(num(1.)),
                end: Box::new(num_inf()),
                body: Box::new(expr),
            };
        }
        Ok(expr)
    }

    pub(super) fn separate(&self) -> Result<(Expr, String), String> {
        self.compatible()?;
        let mut inputs = vec![];
        if let Some(f) = &self.initial {
            inputs.push((f, Data::Initial(false)));
            if let Some(g) = &self.velocity {
                inputs.push((g, Data::Initial(true)));
            }
        } else {
            inputs.push((&self.source, Data::Source));
            for (i, axis) in self.axes.iter().enumerate() {
                inputs.push((&axis.values.0, Data::Face(i, 0)));
                inputs.push((&axis.values.1, Data::Face(i, 1)));
            }
        }
        let mut result = vec![];
        let mut infinite = false;
        for (f, data) in inputs {
            if is_zero(f) {
                continue;
            }
            for m in self.project(f, data)? {
                infinite |= !m.indices.is_empty();
                result.push(self.component(m, data)?);
            }
        }
        let kind = match &self.op {
            Operator::Heat { .. } => "ısı",
            Operator::Wave { .. } => "dalga",
            _ if is_zero(&self.source) => "Laplace",
            _ => "Poisson",
        };
        let form = if infinite {
            "çoklu Fourier serisi"
        } else {
            "sonlu özfonksiyon toplamı"
        };
        Ok((
            result.into_iter().reduce(add).unwrap_or(num(0.)),
            format!("Kutuda {kind} denklemi, {form}"),
        ))
    }
}
