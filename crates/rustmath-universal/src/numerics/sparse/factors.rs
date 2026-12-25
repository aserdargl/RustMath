use super::*;
type Row = BTreeMap<usize, f64>;
/// Sparse triangular factors in pivot order, reusable with different loads.
pub struct SparseFactor {
    lower: Vec<Row>,
    upper: Vec<Row>,
    permutation: Vec<usize>,
    cholesky: bool,
}
impl SparseFactor {
    pub fn nnz(&self) -> usize {
        self.lower.iter().chain(&self.upper).map(Row::len).sum()
    }
    pub fn solve(&self, b: &[f64]) -> Option<Vec<f64>> {
        let n = self.lower.len();
        if b.len() != n {
            return None;
        }
        let mut x = vec![0.; n];
        for (i, row) in self.lower.iter().enumerate() {
            let value = b[self.permutation[i]] - row.iter().map(|(&j, c)| c * x[j]).sum::<f64>();
            x[i] = if self.cholesky {
                value / self.upper[i][&i]
            } else {
                value
            }
        }
        for (i, row) in self.upper.iter().enumerate().rev() {
            x[i] = (x[i] - row.range(i + 1..).map(|(&j, c)| c * x[j]).sum::<f64>()) / row[&i];
        }
        x.iter().all(|v| v.is_finite()).then_some(x)
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preconditioner {
    None,
    Ilu0,
    Icc0,
    Amg,
}
pub(super) enum Apply {
    Identity,
    Triangular(SparseFactor),
    TwoGrid {
        group: Vec<usize>,
        coarse: SparseFactor,
        weight: Vec<f64>,
    },
}
impl Sparse {
    pub fn lu(&self) -> Option<SparseFactor> {
        self.factor(false, false)
    }
    pub fn cholesky(&self) -> Option<SparseFactor> {
        self.factor(true, false)
    }
    pub fn ilu0(&self) -> Option<SparseFactor> {
        self.factor(false, true)
    }
    pub fn icc0(&self) -> Option<SparseFactor> {
        self.factor(true, true)
    }
    // Active row IDs stay fixed even on pivoting. Column sets track fill
    // without searching all remaining rows or materializing a dense matrix.
    fn factor(&self, chol: bool, incomplete: bool) -> Option<SparseFactor> {
        let n = self.n();
        if n > 500000 || chol && !self.symmetric() {
            return None;
        }
        let mut rows = vec![Row::new(); n];
        let mut cols = vec![BTreeSet::new(); n];
        let mut entries = self.data.len();
        for (i, row) in rows.iter_mut().enumerate() {
            for k in self.offset[i]..self.offset[i + 1] {
                let j = self.col[k];
                row.insert(j, self.data[k]);
                cols[j].insert(i);
            }
        }
        let mut lower = Vec::with_capacity(n);
        let mut upper = Vec::with_capacity(n);
        let mut permutation = vec![];
        for k in 0..n {
            rm::limits::tick();
            let mut active = std::mem::take(&mut cols[k]);
            let i = if chol || incomplete {
                k
            } else {
                *active
                    .iter()
                    .max_by(|&&i, &&j| rows[i][&k].abs().total_cmp(&rows[j][&k].abs()))?
            };
            let mut pivot = std::mem::take(&mut rows[i]);
            let mut top = pivot.split_off(&k);
            let diag = *top.get(&k)?;
            if !diag.is_finite() || diag == 0. || chol && diag <= 0. {
                return None;
            }
            active.remove(&i);
            for &j in top.keys() {
                cols[j].remove(&i);
            }
            for idx in active {
                let row = &mut rows[idx];
                let m = row[&k] / diag;
                if !m.is_finite() {
                    return None;
                }
                row.insert(k, if chol { m * diag.sqrt() } else { m });
                for (&j, c) in top.range(k + 1..) {
                    if !row.contains_key(&j) {
                        if incomplete {
                            continue;
                        }
                        entries += 1;
                        if entries > 4_000_000 {
                            return None;
                        }
                        cols[j].insert(idx);
                    }
                    let v = row.entry(j).or_default();
                    *v -= m * c;
                    if !v.is_finite() {
                        return None;
                    }
                }
            }
            if chol {
                for x in top.values_mut() {
                    *x /= diag.sqrt()
                }
            }
            lower.push(pivot);
            upper.push(top);
            permutation.push(i);
        }
        Some(SparseFactor {
            lower,
            upper,
            permutation,
            cholesky: chol,
        })
    }
    pub(super) fn precondition(&self, p: Preconditioner) -> Option<Apply> {
        match p {
            Preconditioner::None => Some(Apply::Identity),
            Preconditioner::Ilu0 => Some(Apply::Triangular(self.ilu0()?)),
            Preconditioner::Icc0 => Some(Apply::Triangular(self.icc0()?)),
            Preconditioner::Amg => {
                if !self.symmetric() {
                    return None;
                }
                // Unsmoothed aggregation, Galerkin coarse matrix PᵀAP.
                let mut group = vec![usize::MAX; self.n()];
                let mut count = 0;
                let mut weight = vec![];
                for i in 0..self.n() {
                    if self.at(i, i) <= 0. {
                        return None;
                    }
                    let range = self.offset[i]..self.offset[i + 1];
                    let scale = self.data[range.clone()]
                        .iter()
                        .map(|x| x.abs())
                        .sum::<f64>();
                    if !scale.is_finite() {
                        return None;
                    }
                    weight.push(0.8 / scale);
                    if group[i] != usize::MAX {
                        continue;
                    }
                    group[i] = count;
                    if let Some(k) = range
                        .filter(|&k| group[self.col[k]] == usize::MAX)
                        .max_by(|&i, &j| self.data[i].abs().total_cmp(&self.data[j].abs()))
                    {
                        group[self.col[k]] = count
                    }
                    count += 1;
                }
                let mut triples = vec![];
                for i in 0..self.n() {
                    for k in self.offset[i]..self.offset[i + 1] {
                        let (u, v) = (group[i], group[self.col[k]]);
                        if u <= v {
                            triples.push((u, v, self.data[k]));
                            if u < v {
                                triples.push((v, u, self.data[k]))
                            }
                        }
                    }
                }
                let coarse = Sparse::new(count, triples)?.cholesky()?;
                Some(Apply::TwoGrid {
                    group,
                    coarse,
                    weight,
                })
            }
        }
    }
}
impl Apply {
    pub(super) fn solve(&self, a: &Sparse, b: &[f64]) -> Option<Vec<f64>> {
        match self {
            Self::Identity => Some(b.to_vec()),
            Self::Triangular(f) => f.solve(b),
            Self::TwoGrid {
                group,
                coarse,
                weight,
            } => {
                let mut x = b.iter().zip(weight).map(|(v, w)| v * w).collect::<Vec<_>>();
                let mut r = vec![0.; coarse.lower.len()];
                for (i, y) in a.mv(&x).iter().enumerate() {
                    r[group[i]] += b[i] - y
                }
                let c = coarse.solve(&r)?;
                for (i, v) in x.iter_mut().enumerate() {
                    *v += c[group[i]]
                }
                for (i, y) in a.mv(&x).iter().enumerate() {
                    x[i] += weight[i] * (b[i] - y)
                }
                Some(x)
            }
        }
    }
}
