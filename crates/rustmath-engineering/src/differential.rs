//! Local differential geometry for a smooth symmetric metric in one coordinate chart.
//! RustMath differentiates the metric analytically before evaluation at the supplied point.
use crate::tensor::{IxDyn, Tensor, contract, from_matrix, trace, transform_axis};
use rustmath_core::{
    cas::{Expr, differentiate, eval},
    linalg::Matrix,
};
use std::collections::HashMap;

pub struct Geometry {
    pub metric: Matrix,
    pub inverse: Matrix,
    /// Γⁱⱼₖ
    pub christoffel: Tensor,
    /// Rⁱⱼₖₗ = ∂ₖΓⁱₗⱼ − ∂ₗΓⁱₖⱼ + ΓⁱₖₘΓᵐₗⱼ − ΓⁱₗₘΓᵐₖⱼ.
    pub riemann: Tensor,
    pub ricci: Tensor,
    pub scalar: f64,
    coordinates: Vec<String>,
    point: HashMap<String, f64>,
}
fn value(e: &Expr, at: &HashMap<String, f64>) -> Result<f64, String> {
    let x = eval(e, at)?;
    if x.is_finite() {
        Ok(x)
    } else {
        Err("Undefined field at this point".into())
    }
}

impl Geometry {
    /// Requires identical expressions on opposite sides of the metric diagonal.
    pub fn at(coords: &[&str], metric: &[Vec<Expr>], point: &[f64]) -> Result<Self, String> {
        let n = coords.len();
        if n == 0
            || point.len() != n
            || metric.len() != n
            || metric.iter().any(|r| r.len() != n)
            || point.iter().any(|v| !v.is_finite())
            || coords.iter().any(|s| s.is_empty())
        {
            return Err("Invalid metric or coordinates".into());
        }
        let at: HashMap<_, _> = coords
            .iter()
            .zip(point)
            .map(|(&c, &x)| (c.to_string(), x))
            .collect();
        if at.len() != n {
            return Err("Repeated coordinate".into());
        }
        let mut g = Matrix::zeros(n, n);
        let mut dg = Tensor::zeros(IxDyn(&[n, n, n]));
        let mut dd = Tensor::zeros(IxDyn(&[n, n, n, n]));
        for i in 0..n {
            for j in 0..n {
                let e = &metric[i][j];
                if e != &metric[j][i] {
                    return Err("Metric must be symmetric".into());
                }
                g.data[i][j] = value(e, &at)?;
                for (k, c) in coords.iter().enumerate() {
                    let first = differentiate(e, c)?;
                    dg[[i, j, k]] = value(&first, &at)?;
                    for (l, d) in coords.iter().enumerate() {
                        dd[[i, j, k, l]] = value(&differentiate(&first, d)?, &at)?;
                    }
                }
            }
        }
        let inverse = g.inverse()?;
        let lower = Tensor::from_shape_fn(IxDyn(&[n, n, n]), |idx| {
            let (i, j, k) = (idx[0], idx[1], idx[2]);
            0.5 * (dg[[i, k, j]] + dg[[i, j, k]] - dg[[j, k, i]])
        });
        let christoffel = transform_axis(&lower, 0, &inverse)?;
        // Compute R with the first index lowered to avoid differentiating an inverse.
        let curvature = Tensor::from_shape_fn(IxDyn(&[n, n, n, n]), |idx| {
            let (i, j, k, l) = (idx[0], idx[1], idx[2], idx[3]);
            0.5 * (dd[[i, l, j, k]] + dd[[j, k, i, l]] - dd[[i, k, j, l]] - dd[[j, l, i, k]])
                + (0..n)
                    .map(|m| {
                        lower[[m, i, l]] * christoffel[[m, j, k]]
                            - lower[[m, i, k]] * christoffel[[m, j, l]]
                    })
                    .sum::<f64>()
        });
        let riemann = transform_axis(&curvature, 0, &inverse)?;
        let ricci = trace(&riemann, 0, 2)?;
        let scalar = contract(&from_matrix(&inverse)?, &ricci, &[(0, 0), (1, 1)])?[IxDyn(&[])];
        if !scalar.is_finite()
            || christoffel
                .iter()
                .chain(riemann.iter())
                .any(|v| !v.is_finite())
        {
            return Err("Nonfinite connection or curvature".into());
        }
        Ok(Self {
            metric: g,
            inverse,
            christoffel,
            riemann,
            ricci,
            scalar,
            coordinates: coords.iter().map(|s| s.to_string()).collect(),
            point: at,
        })
    }

    /// Contravariant gradient gⁱʲ ∂ⱼf.
    pub fn gradient(&self, field: &Expr) -> Result<Vec<f64>, String> {
        let df = self
            .coordinates
            .iter()
            .map(|c| value(&differentiate(field, c)?, &self.point))
            .collect::<Result<Vec<_>, _>>()?;
        self.inverse
            .data
            .iter()
            .map(|row| {
                let v = row.iter().zip(&df).map(|(x, y)| x * y).sum::<f64>();
                if v.is_finite() {
                    Ok(v)
                } else {
                    Err("Nonfinite gradient".into())
                }
            })
            .collect()
    }

    /// Laplace–Beltrami operator gⁱʲ(∂ᵢ∂ⱼf − Γᵏᵢⱼ ∂ₖf).
    pub fn laplacian(&self, field: &Expr) -> Result<f64, String> {
        let df = self
            .coordinates
            .iter()
            .map(|c| differentiate(field, c))
            .collect::<Result<Vec<_>, _>>()?;
        let values = df
            .iter()
            .map(|d| value(d, &self.point))
            .collect::<Result<Vec<_>, _>>()?;
        let mut sum = 0.;
        for (i, first) in df.iter().enumerate() {
            for (j, c) in self.coordinates.iter().enumerate() {
                let second = value(&differentiate(first, c)?, &self.point)?;
                let correction = values
                    .iter()
                    .enumerate()
                    .map(|(k, v)| self.christoffel[[k, i, j]] * v)
                    .sum::<f64>();
                sum += self.inverse.data[i][j] * (second - correction);
            }
        }
        if sum.is_finite() {
            Ok(sum)
        } else {
            Err("Nonfinite Laplacian".into())
        }
    }

    /// Divergence of a contravariant vector field.
    pub fn divergence(&self, field: &[Expr]) -> Result<f64, String> {
        self.covariant_derivative(field)?
            .trace()
            .filter(|x| x.is_finite())
            .ok_or_else(|| "Invalid divergence".into())
    }

    /// Covariant derivative of a contravariant vector field, output [component, derivative].
    pub fn covariant_derivative(&self, field: &[Expr]) -> Result<Matrix, String> {
        let n = self.coordinates.len();
        if field.len() != n {
            return Err("Vector field dimension mismatch".into());
        }
        let v = field
            .iter()
            .map(|e| value(e, &self.point))
            .collect::<Result<Vec<_>, _>>()?;
        let mut out = Matrix::zeros(n, n);
        for (i, e) in field.iter().enumerate() {
            for (j, c) in self.coordinates.iter().enumerate() {
                out.data[i][j] = value(&differentiate(e, c)?, &self.point)?
                    + v.iter()
                        .enumerate()
                        .map(|(k, x)| self.christoffel[[i, j, k]] * x)
                        .sum::<f64>();
                if !out.data[i][j].is_finite() {
                    return Err("Nonfinite derivative".into());
                }
            }
        }
        Ok(out)
    }
}
