//! Ordinary-point recurrence using truncated Taylor arithmetic.
use super::*;

fn product(a: &[f64], b: &[f64], k: usize) -> f64 {
    (0..=k).map(|i| a[i] * b[k - i]).sum()
}

fn jet(e: &Expr, t: &str, x: f64, n: usize) -> Option<Vec<f64>> {
    use Expr::*;
    let scalar = |v| {
        let mut a = vec![0.; n];
        a[0] = v;
        a
    };
    let rec = |e: &Expr| jet(e, t, x, n);
    if !has_var(e, t) {
        return Some(scalar(constant(e)?));
    }
    let out = match e {
        Var(v) if v == t => {
            let mut a = scalar(x);
            a[1] = 1.;
            a
        }
        Neg(a) => rec(a)?.iter().map(|v| -v).collect(),
        Add(a, b) | Sub(a, b) => {
            let sign = if matches!(e, Add(..)) { 1. } else { -1. };
            rec(a)?.iter().zip(rec(b)?).map(|(v, w)| v + sign * w).collect()
        }
        Mul(a, b) | Div(a, b) => {
            let (u, v) = (rec(a)?, rec(b)?);
            let mut w = scalar(0.);
            for k in 0..n {
                w[k] = if matches!(e, Mul(..)) {
                    product(&u, &v, k)
                } else {
                    (u[k] - product(&w, &v, k)) / v[0]
                };
            }
            w
        }
        Pow(a, b) if **a == var("e") => return rec(&Call("exp".into(), b.clone())),
        Pow(a, b) => {
            let p = constant(b)?;
            if p < 0. {
                return rec(&Div(Box::new(Num(1.)), Box::new(Pow(a.clone(), Box::new(Num(-p))))));
            }
            if p.fract() != 0.0 {
                return rec(&Call(
                    "exp".into(),
                    Box::new(mul_clean(Num(p), Call("ln".into(), a.clone()))),
                ));
            }
            if p > 10000. {
                return None;
            }
            let mut w = scalar(1.);
            let mut u = rec(a)?;
            let mut power = p as usize;
            while power > 0 {
                if power % 2 == 1 {
                    w = (0..n).map(|k| product(&w, &u, k)).collect();
                }
                power /= 2;
                if power > 0 {
                    u = (0..n).map(|k| product(&u, &u, k)).collect();
                }
            }
            w
        }
        Call(f, a) if f == "sqrt" => return rec(&Pow(a.clone(), Box::new(Num(0.5)))),
        Call(f, a) if f == "tan" => {
            return rec(&Div(
                Box::new(Call("sin".into(), a.clone())),
                Box::new(Call("cos".into(), a.clone())),
            ));
        }
        Call(f, a) => {
            let u = rec(a)?;
            let mut w = scalar(at(e, t, x)?);
            let mut other = scalar(if f == "sin" { u[0].cos() } else { -u[0].sin() });
            for k in 1..n {
                let chain = |v: &[f64]| (1..=k).map(|j| j as f64 * u[j] * v[k - j]).sum::<f64>() / k as f64;
                w[k] = match f.as_str() {
                    "sin" | "cos" => {
                        other[k] = -chain(&w);
                        chain(&other)
                    }
                    "exp" => chain(&w),
                    "ln" => (u[k] - (1..k).map(|j| j as f64 * w[j] * u[k - j]).sum::<f64>() / k as f64) / u[0],
                    _ => return None,
                };
            }
            w
        }
        _ => return None,
    };
    out.iter().all(|a| a.is_finite()).then_some(out)
}

impl LinearSystem {
    /// Compute the polynomial through degree order − 1 (2–32), retaining the
    /// independent initial coordinates as constants if the IVP is unspecified.
    pub fn series(&self, center: Option<f64>, order: usize) -> Result<SystemSolution, String> {
        big_stack(|| {
            if !(2..=32).contains(&order) {
                return Err("Seri mertebesi 2–32 arasında olmalı.".into());
            }
            let x = self.center(center)?;
            let n = self.names.len();
            let expand = |e: &Expr| jet(e, &self.t, x, order).ok_or("Katsayı için düzenli Taylor açılımı bulunamadı.");
            let a = self
                .a
                .iter()
                .map(|row| row.iter().map(expand).collect())
                .collect::<Result<Vec<Vec<_>>, _>>()?;
            let b = self.b.iter().map(expand).collect::<Result<Vec<_>, _>>()?;
            let mut solutions = vec![Num(0.); n];
            let mut constants = vec![];
            let shift = simplify(&sub(var(&self.t), Num(x)));
            // Compute each homogeneous column and the particular column separately.
            for col in 0..=if self.initial.is_some() { 0 } else { n } {
                let mut coeff = vec![vec![0.; order]; n];
                if let Some((_, v)) = &self.initial {
                    for (r, y) in coeff.iter_mut().zip(v) {
                        r[0] = *y;
                    }
                } else if col > 0 {
                    coeff[col - 1][0] = 1.;
                    constants.push(const_name(col - 1));
                }
                for k in 0..order - 1 {
                    for i in 0..n {
                        let forcing = if col == 0 { b[i][k] } else { 0. };
                        coeff[i][k + 1] = (forcing
                            + a[i].iter().zip(&coeff).map(|(a, y)| product(a, y, k)).sum::<f64>())
                            / (k + 1) as f64;
                    }
                }
                for (s, row) in solutions.iter_mut().zip(coeff) {
                    let mut poly = Num(0.);
                    for (k, v) in row.into_iter().enumerate() {
                        if !v.is_finite() {
                            return Err("Seri katsayısı sonlu değil.".into());
                        }
                        if v == 0. {
                            continue;
                        }
                        let p = match k {
                            0 => Num(1.),
                            1 => shift.clone(),
                            _ => Expr::Pow(Box::new(shift.clone()), Box::new(Num(k as f64))),
                        };
                        let c = if v.abs() < 1e-6 { Num(v) } else { num(v) };
                        poly = add_clean(
                            poly,
                            if k == 0 {
                                c
                            } else if v == 1. {
                                p
                            } else if v == -1. {
                                neg_clean(p)
                            } else {
                                Expr::Mul(Box::new(c), Box::new(p))
                            },
                        );
                    }
                    *s = add_clean(
                        s.clone(),
                        if col == 0 {
                            poly
                        } else {
                            mul_clean(var(&constants[col - 1]), poly)
                        },
                    );
                }
            }
            Ok(self.answer(
                x,
                OdeSystemSolution {
                    solutions,
                    constants,
                    method: "Kesilmiş Taylor serisi (sayısal katsayılar)".into(),
                },
                Some(order),
            ))
        })
    }
}
