use super::*;
enum Tree {
    Leaf(f64),
    Node(usize, f64, Box<Tree>, Box<Tree>),
}
impl Tree {
    fn at(&self, x: &M, i: usize) -> f64 {
        match self {
            Self::Leaf(v) => *v,
            Self::Node(j, t, l, r) => if x[(i, *j)] <= *t { l } else { r }.at(x, i),
        }
    }
    fn fit(x: &M, y: &V, mut ids: Vec<usize>, depth: usize, forest: bool, rng: &mut Noise) -> Self {
        rm::limits::tick();
        let n = ids.len();
        let mean = ids.iter().map(|&i| y[i]).sum::<f64>() / n as f64;
        if depth == 0 || n < 2 {
            return Self::Leaf(mean);
        }
        let mut columns = (0..x.ncols()).collect::<Vec<_>>();
        if forest {
            for k in (1..columns.len()).rev() {
                columns.swap(k, (rng.uniform() * (k + 1) as f64) as usize)
            }
            columns.truncate(columns.len().isqrt());
        }
        let mut best = (0., 0, 0.);
        for j in columns {
            ids.sort_unstable_by(|&i, &k| x[(i, j)].total_cmp(&x[(k, j)]));
            let mut sum = 0.;
            for k in 1..n {
                let i = ids[k - 1];
                sum += y[i] - mean;
                if x[(i, j)] == x[(ids[k], j)] {
                    continue;
                }
                let gain = sum * sum * (1. / k as f64 + 1. / (n - k) as f64);
                if gain > best.0 {
                    best = (gain, j, x[(i, j)])
                }
            }
        }
        if best.0 == 0. {
            return Self::Leaf(mean);
        }
        let (_, j, t) = best;
        let (left, right) = ids.into_iter().partition(|&i| x[(i, j)] <= t);
        Self::Node(
            j,
            t,
            Box::new(Self::fit(x, y, left, depth - 1, forest, rng)),
            Box::new(Self::fit(x, y, right, depth - 1, forest, rng)),
        )
    }
}
pub(super) fn predict(op: &str, args: &[&str]) -> Run<Table> {
    let &[x, y, test, count, depth, param] = args else {
        return Err(syntax());
    };
    let (x, t, count, depth) = (mat(x)?, mat(test)?, nat(count, 1, 500)?, nat(depth, 1, 16)?);
    let n = x.nrows();
    require(n >= 2 && x.ncols() == t.ncols() && n * count * depth * x.ncols() <= 10000000)?;
    let mut y = vecn(y, n)?;
    let forest = op == "forest";
    let (rate, mut rng, base) = if forest {
        (1. / count as f64, noise(param)?, 0.)
    } else {
        let r = num(param)?;
        require(r > 0. && r <= 1.)?;
        (r, Noise(0), y.mean())
    };
    y.add_scalar_mut(-base);
    let mut result = vec![base; t.nrows()];
    for _ in 0..count {
        let ids = if forest {
            (0..n)
                .map(|_| (rng.uniform() * n as f64) as usize)
                .collect()
        } else {
            (0..n).collect()
        };
        let tree = Tree::fit(&x, &y, ids, depth, forest, &mut rng);
        if !forest {
            for i in 0..n {
                y[i] -= rate * tree.at(&x, i)
            }
        }
        for (i, v) in result.iter_mut().enumerate() {
            *v += rate * tree.at(&t, i)
        }
    }
    Ok(result.into_iter().map(|y| vec![y]).collect())
}
