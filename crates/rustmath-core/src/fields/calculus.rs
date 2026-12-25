use super::*;
type Res<T> = Result<T, String>;
fn size(shape: &[usize]) -> Res<usize> {
    shape
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .filter(|n| (1..=200000).contains(n))
        .ok_or_else(|| "Tensor size limit".into())
}
fn unravel(mut i: usize, shape: &[usize]) -> Vec<usize> {
    let mut index = vec![0; shape.len()];
    for (j, d) in shape.iter().enumerate().rev() {
        index[j] = i % d;
        i /= d
    }
    index
}
impl Tensor {
    pub fn validate(&self) -> Res<()> {
        if size(&self.shape)? != self.data.len() {
            return Err("Invalid tensor storage".into());
        }
        Ok(())
    }
    pub fn permute(&self, axes: &[usize]) -> Res<Self> {
        self.validate()?;
        let mut order = axes.to_vec();
        order.sort_unstable();
        if !order.iter().copied().eq(0..self.shape.len()) {
            return Err("Expected a permutation".into());
        }
        let shape = axes.iter().map(|&i| self.shape[i]).collect::<Vec<_>>();
        let mut index = vec![0; axes.len()];
        let data = (0..self.data.len())
            .map(|i| {
                for (&j, k) in axes.iter().zip(unravel(i, &shape)) {
                    index[j] = k
                }
                self.at(&index).clone()
            })
            .collect();
        Ok(Self { shape, data })
    }
    pub fn outer(&self, rhs: &Self) -> Res<Self> {
        self.validate()?;
        rhs.validate()?;
        let shape = [self.shape.clone(), rhs.shape.clone()].concat();
        let mut data = Vec::with_capacity(size(&shape)?);
        for a in &self.data {
            for b in &rhs.data {
                data.push(simplify(&mul(a.clone(), b.clone())))
            }
        }
        Ok(Self { shape, data })
    }
    pub fn simplify_components(&self) -> Res<Self> {
        self.validate()?;
        Ok(Self {
            shape: self.shape.clone(),
            data: self.data.iter().map(crate::canonical::shortest).collect(),
        })
    }
    pub fn partials(&self, vars: &[String]) -> Res<Self> {
        self.validate()?;
        let mut shape = self.shape.clone();
        shape.push(vars.len());
        let mut data = Vec::with_capacity(size(&shape)?);
        for e in &self.data {
            for x in vars {
                crate::limits::tick();
                data.push(simplify(&differentiate(e, x)?))
            }
        }
        Ok(Self { shape, data })
    }
    pub fn transform(&self, axis: usize, map: &[Vec<Expr>]) -> Res<Self> {
        self.validate()?;
        if axis >= self.shape.len() || map.iter().any(|r| r.len() != self.shape[axis]) {
            return Err("Invalid axis or transformation".into());
        }
        let mut shape = self.shape.clone();
        shape[axis] = map.len();
        let mut data = vec![];
        for i in 0..size(&shape)? {
            crate::limits::tick();
            let mut idx = unravel(i, &shape);
            let mut s = n(0.);
            for (k, c) in map[idx[axis]].iter().enumerate() {
                idx[axis] = k;
                s = simplify(&add(s, mul(c.clone(), self.at(&idx).clone())))
            }
            data.push(s)
        }
        Ok(Self { shape, data })
    }
}
impl Curvature {
    /// Index order matches the input tensor. The final index is the derivative.
    pub fn covariant(&self, t: &Tensor, upper: &[bool]) -> Res<Tensor> {
        let dim = self.names.len();
        if upper.len() != t.shape.len() || t.shape.iter().any(|&s| s != dim) {
            return Err("Index variance mismatch".into());
        }
        let mut out = t.partials(&self.names)?;
        for (i, slot) in out.data.iter_mut().enumerate() {
            crate::limits::tick();
            let k = i % dim;
            let mut idx = unravel(i / dim, &t.shape);
            for (j, &up) in upper.iter().enumerate() {
                let a = idx[j];
                for b in 0..dim {
                    idx[j] = b;
                    let gamma = if up {
                        &self.christoffel[a][k][b]
                    } else {
                        &self.christoffel[b][k][a]
                    };
                    if is_zero(gamma) {
                        continue;
                    }
                    let term = mul(gamma.clone(), t.at(&idx).clone());
                    *slot = simplify(&if up {
                        add(slot.clone(), term)
                    } else {
                        sub(slot.clone(), term)
                    });
                }
                idx[j] = a;
            }
        }
        Ok(out)
    }
    pub fn contravariant(&self, t: &Tensor, upper: &[bool]) -> Res<Tensor> {
        self.covariant(t, upper)?
            .transform(t.shape.len(), &self.inverse)
    }
    pub fn einstein(&self, metric: &[Vec<Expr>]) -> Res<Tensor> {
        let d = self.names.len();
        if metric.len() != d || metric.iter().any(|r| r.len() != d) {
            return Err("Incompatible metric".into());
        }
        let data = self
            .ricci
            .iter()
            .flatten()
            .zip(metric.iter().flatten())
            .map(|(r, g)| {
                simplify(&sub(
                    r.clone(),
                    div(mul(g.clone(), self.scalar.clone()), n(2.)),
                ))
            })
            .collect();
        Ok(Tensor {
            shape: vec![d, d],
            data,
        })
    }
}
/// Coefficients in the increasing coordinate basis, without factorials.
pub struct Form {
    dim: usize,
    degree: usize,
    terms: BTreeMap<usize, Expr>,
}
fn masks(dim: usize, k: usize) -> Vec<usize> {
    let mut v = (0..1usize << dim)
        .filter(|m| m.count_ones() as usize == k)
        .collect::<Vec<_>>();
    v.sort_by_key(|&m| (0..dim).filter(|i| m & (1 << i) != 0).collect::<Vec<_>>());
    v
}
fn sign(a: usize, b: usize, e: Expr) -> Expr {
    let mut odd = false;
    let mut left = a;
    while left != 0 {
        let bit = left.isolate_lowest_one();
        odd ^= (b & (bit - 1)).count_ones() % 2 == 1;
        left -= bit;
    }
    if odd { neg(e) } else { e }
}
impl Form {
    pub fn new(dim: usize, degree: usize, values: Vec<Expr>) -> Res<Self> {
        if !(1..=10).contains(&dim) || degree > dim {
            return Err("Invalid differential form".into());
        }
        let order = masks(dim, degree);
        if values.len() != order.len() {
            return Err("Incorrect number of form coefficients".into());
        }
        Ok(Self {
            dim,
            degree,
            terms: order.into_iter().zip(values).collect(),
        })
    }
    fn accumulate(&mut self, index: usize, term: Expr) {
        let value = self.terms.entry(index).or_insert_with(|| n(0.));
        *value = simplify(&add(value.clone(), term))
    }
    pub fn coefficients(&self) -> Vec<Expr> {
        masks(self.dim, self.degree)
            .iter()
            .map(|m| self.terms.get(m).cloned().unwrap_or_else(|| n(0.)))
            .collect()
    }
    pub fn wedge(&self, right: &Self) -> Res<Self> {
        if self.dim != right.dim {
            return Err("Different form dimensions".into());
        }
        let mut result = Self {
            dim: self.dim,
            degree: self.degree + right.degree,
            terms: BTreeMap::new(),
        };
        for (&l, a) in &self.terms {
            for (&r, b) in &right.terms {
                if l & r == 0 {
                    crate::limits::tick();
                    result.accumulate(l | r, sign(l, r, mul(a.clone(), b.clone())))
                }
            }
        }
        Ok(result)
    }
    pub fn exterior_derivative(&self, vars: &[String]) -> Res<Self> {
        if vars.len() != self.dim {
            return Err("Coordinate count mismatch".into());
        }
        let mut result = Self {
            dim: self.dim,
            degree: self.degree + 1,
            terms: BTreeMap::new(),
        };
        for (j, x) in vars.iter().enumerate() {
            let bit = 1 << j;
            for (&m, e) in &self.terms {
                if bit & m == 0 {
                    result.accumulate(bit | m, sign(bit, m, differentiate(e, x)?))
                }
            }
        }
        Ok(result)
    }
}
