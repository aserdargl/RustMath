//! Linear finite elements for `−(p u')' + q u = f` on an interval and
//! `−∇·(p∇u) + q u = f` on a rectangle.
use std::collections::HashMap;

use crate::cas::{Expr, eval};

/// Condition at an end of the interval.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum End {
    /// `u = value`
    Value(f64),
    /// `u' = value`
    Slope(f64),
}

fn at(e: &Expr, point: &[(&str, f64)]) -> Result<f64, String> {
    let value = eval(e, &point.iter().map(|(k, v)| ((*k).to_string(), *v)).collect::<HashMap<_, _>>())?;
    if value.is_finite() { Ok(value) } else { Err("Katsayı tanım aralığında sonlu değil".into()) }
}

/// Nodal values with `elements` equal elements.
pub fn interval(p: &Expr, q: &Expr, f: &Expr, a: f64, b: f64, ends: (End, End), elements: usize) -> Result<Vec<f64>, String> {
    if !(2..=200_000).contains(&elements) || a.partial_cmp(&b) != Some(std::cmp::Ordering::Less) {
        return Err("Aralık ve eleman sayısı geçersiz".into());
    }
    let h = (b - a) / elements as f64;
    let size = elements + 1;
    let (mut diagonal, mut off, mut rhs) = (vec![0.0; size], vec![0.0; size], vec![0.0; size]);
    let g = 0.5 / 3f64.sqrt();
    for k in 0..elements {
        for s in [0.5 - g, 0.5 + g] {
            let x = [("x", a + (k as f64 + s) * h)];
            let (p, q, f) = (at(p, &x)?, at(q, &x)?, at(f, &x)?);
            if p <= 0.0 {
                return Err("p(x) aralıkta pozitif olmalı".into());
            }
            let w = 0.5 * h;
            let shape = [1.0 - s, s];
            diagonal[k] += w * (p / (h * h) + q * shape[0] * shape[0]);
            diagonal[k + 1] += w * (p / (h * h) + q * shape[1] * shape[1]);
            off[k] += w * (-p / (h * h) + q * shape[0] * shape[1]);
            rhs[k] += w * f * shape[0];
            rhs[k + 1] += w * f * shape[1];
        }
    }
    if matches!(ends, (End::Slope(_), End::Slope(_))) && [0.1, 0.5, 0.9].iter().all(|s| at(q, &[("x", a + s * (b - a))]) == Ok(0.0)) {
        return Err("İki uçta da türev koşulu ve q = 0: çözüm tek değil".into());
    }
    match ends.0 {
        End::Slope(s) => rhs[0] -= at(p, &[("x", a)])? * s,
        End::Value(value) => {
            rhs[1] -= off[0] * value;
            (diagonal[0], off[0], rhs[0]) = (1.0, 0.0, value);
        }
    }
    match ends.1 {
        End::Slope(s) => rhs[elements] += at(p, &[("x", b)])? * s,
        End::Value(value) => {
            rhs[elements - 1] -= off[elements - 1] * value;
            (diagonal[elements], off[elements - 1], rhs[elements]) = (1.0, 0.0, value);
        }
    }
    for k in 1..size {
        let m = off[k - 1] / diagonal[k - 1];
        diagonal[k] -= m * off[k - 1];
        rhs[k] -= m * rhs[k - 1];
    }
    rhs[elements] /= diagonal[elements];
    for k in (0..elements).rev() {
        rhs[k] = (rhs[k] - off[k] * rhs[k + 1]) / diagonal[k];
    }
    if rhs.iter().any(|u| !u.is_finite()) {
        return Err("Doğrusal sistem tekil; problem tek çözümlü değil".into());
    }
    Ok(rhs)
}

/// Rectangle with `u = boundary` on its edge.
pub struct Rectangle<'a> {
    pub p: &'a Expr,
    pub q: &'a Expr,
    pub f: &'a Expr,
    pub boundary: &'a Expr,
    pub x: (f64, f64),
    pub y: (f64, f64),
}

impl Rectangle<'_> {
    /// Nodal values, row by row in `y`, on `cells × cells` squares cut into two triangles.
    pub fn solve(&self, cells: usize) -> Result<Vec<f64>, String> {
        if !(2..=400).contains(&cells) || !(self.x.1 > self.x.0 && self.y.1 > self.y.0) {
            return Err("Dikdörtgen veya ağ sayısı geçersiz".into());
        }
        let side = cells + 1;
        let (hx, hy) = ((self.x.1 - self.x.0) / cells as f64, (self.y.1 - self.y.0) / cells as f64);
        let point = |i: usize, j: usize| (self.x.0 + i as f64 * hx, self.y.0 + j as f64 * hy);
        let area = 0.5 * hx * hy;
        // Neighbours: every entry of the stiffness matrix as (row, column, value).
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::with_capacity(9); side * side];
        let mut rhs = vec![0.0; side * side];
        for j in 0..cells {
            for i in 0..cells {
                for triangle in [[(i, j), (i + 1, j), (i + 1, j + 1)], [(i, j), (i + 1, j + 1), (i, j + 1)]] {
                    let c = triangle.map(|(i, j)| point(i, j));
                    let gradient = [0, 1, 2].map(|k: usize| {
                        let (a, b) = (c[(k + 1) % 3], c[(k + 2) % 3]);
                        [(a.1 - b.1) / (2.0 * area), (b.0 - a.0) / (2.0 * area)]
                    });
                    // Edge midpoints integrate quadratics exactly.
                    let mut p = 0.0;
                    let mut mass = [[0.0; 3]; 3];
                    for m in 0..3 {
                        let mut shape = [0.5; 3];
                        shape[m] = 0.0;
                        let (a, b) = (c[(m + 1) % 3], c[(m + 2) % 3]);
                        let here = [("x", a.0.midpoint(b.0)), ("y", a.1.midpoint(b.1))];
                        p += at(self.p, &here)? * area / 3.0;
                        let (q, f) = (at(self.q, &here)?, at(self.f, &here)?);
                        for r in 0..3 {
                            rhs[triangle[r].1 * side + triangle[r].0] += f * shape[r] * area / 3.0;
                            for s in 0..3 {
                                mass[r][s] += q * shape[r] * shape[s] * area / 3.0;
                            }
                        }
                    }
                    if p <= 0.0 {
                        return Err("p(x,y) bölgede pozitif olmalı".into());
                    }
                    for r in 0..3 {
                        for s in 0..3 {
                            let value = p * (gradient[r][0] * gradient[s][0] + gradient[r][1] * gradient[s][1]) + mass[r][s];
                            let (row, column) = (triangle[r].1 * side + triangle[r].0, triangle[s].1 * side + triangle[s].0);
                            match rows[row].iter_mut().find(|(k, _)| *k == column) {
                                Some((_, sum)) => *sum += value,
                                None => rows[row].push((column, value)),
                            }
                        }
                    }
                }
            }
        }
        let edge = |k: usize| {
            let (i, j) = (k % side, k / side);
            i == 0 || j == 0 || i == cells || j == cells
        };
        let mut u = vec![0.0; side * side];
        for k in (0..side * side).filter(|&k| edge(k)) {
            let (x, y) = point(k % side, k / side);
            u[k] = at(self.boundary, &[("x", x), ("y", y)])?;
        }
        // Conjugate gradients on the inner nodes, scaled by the diagonal.
        let apply = |v: &[f64]| -> Vec<f64> {
            rows.iter().enumerate().map(|(k, row)| if edge(k) { 0.0 } else { row.iter().map(|(c, a)| a * v[*c]).sum() }).collect()
        };
        // Boundary rows do not participate in the interior solve. A nonpositive
        // Jacobi pivot would make rᵀM⁻¹r invalid as a convergence measure.
        let diagonal: Vec<f64> = rows.iter().enumerate().map(|(k, row)| {
            if edge(k) { 1.0 } else { row.iter().find(|(c, _)| *c == k).map_or(0.0, |e| e.1) }
        }).collect();
        if diagonal.iter().any(|d| !d.is_finite() || *d <= 0.0) {
            return Err("İç düğüm köşegeni sonlu ve pozitif olmalı".into());
        }
        let residual = |u: &[f64]| -> Vec<f64> {
            apply(u).into_iter().enumerate().map(|(k, a)| if edge(k) { 0.0 } else { rhs[k] - a }).collect()
        };
        let mut r = residual(&u);
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let scaled = |r: &[f64]| -> Vec<f64> { r.iter().zip(&diagonal).map(|(r, d)| r / d).collect() };
        let mut z = scaled(&r);
        let mut d = z.clone();
        let mut rz = dot(&r, &z);
        // The infinity norm does not square away a tiny but nonzero load.
        let norm = |v: &[f64]| v.iter().map(|x| if x.is_finite() { x.abs() } else { f64::INFINITY }).fold(0.0, f64::max);
        let initial = norm(&r);
        if !initial.is_finite() {
            return Err("Başlangıç artığı sonlu değil".into());
        }
        let goal = initial * 1e-12;
        for _ in 0..=20 * side {
            if norm(&r) <= goal {
                r = residual(&u);
                if norm(&r) <= goal && u.iter().all(|x| x.is_finite()) {
                    return Ok(u);
                }
                // Restart after loss of accuracy in the recursively updated residual.
                z = scaled(&r);
                d.clone_from(&z);
                rz = dot(&r, &z);
            }
            let ad = apply(&d);
            let curvature = dot(&d, &ad);
            if !rz.is_finite() || rz <= 0.0 || !curvature.is_finite() || curvature <= 0.0 {
                return Err("Sistem pozitif tanımlı değil veya işlem aralığı aşıldı".into());
            }
            let step = rz / curvature;
            for k in 0..u.len() {
                u[k] += step * d[k];
                r[k] -= step * ad[k];
            }
            z = scaled(&r);
            let next = dot(&r, &z);
            for k in 0..d.len() {
                d[k] = z[k] + next / rz * d[k];
            }
            rz = next;
        }
        Err("Eşlenik gradyan yakınsamadı".into())
    }

    /// Value at a point by linear interpolation on the element.
    pub fn value(&self, u: &[f64], cells: usize, x: f64, y: f64) -> f64 {
        let place = |v: f64, (a, b): (f64, f64)| {
            let s = ((v - a) / (b - a) * cells as f64).clamp(0.0, cells as f64);
            let k = (s as usize).min(cells - 1);
            (k, s - k as f64)
        };
        let ((i, s), (j, t)) = (place(x, self.x), place(y, self.y));
        let node = |i: usize, j: usize| u[j * (cells + 1) + i];
        if s >= t {
            node(i, j) + s * (node(i + 1, j) - node(i, j)) + t * (node(i + 1, j + 1) - node(i + 1, j))
        } else {
            node(i, j) + t * (node(i, j + 1) - node(i, j)) + s * (node(i + 1, j + 1) - node(i, j + 1))
        }
    }
}
