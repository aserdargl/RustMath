use super::*;
// Rotatable central composite design in coded coordinates.
fn ccd(k: usize, centers: usize) -> Table {
    let count = 1usize << k;
    let mut out: Table = (0..count)
        .map(|i| {
            (0..k)
                .map(|j| if i & (1 << j) == 0 { -1. } else { 1. })
                .collect()
        })
        .collect();
    let alpha = (count as f64).sqrt().sqrt();
    for j in 0..k {
        for sign in [-1., 1.] {
            let mut row = vec![0.; k];
            row[j] = sign * alpha;
            out.push(row)
        }
    }
    out.extend(vec![vec![0.; k]; centers]);
    out
}
fn basis(x: &M) -> M {
    let (n, d) = x.shape();
    let mut a = M::from_element(n, 1 + d + d * (d + 1) / 2, 1.);
    a.columns_mut(1, d).copy_from(x);
    let mut col = d + 1;
    for j in 0..d {
        for k in j..d {
            for i in 0..n {
                a[(i, col)] = x[(i, j)] * x[(i, k)]
            }
            col += 1;
        }
    }
    a
}
fn surface(x: &M, y: &V, t: &M) -> Run<Table> {
    require(x.ncols() <= 10 && x.ncols() == t.ncols())?;
    let beta = least(&basis(x), y)?;
    let fit = basis(t) * &beta;
    Ok(vec![beta.as_slice().to_vec(), fit.as_slice().to_vec()])
}
// Shuffled K-fold ridge selection. Fit intercept on each training fold.
fn cv(args: &[&str]) -> Run<Table> {
    let &[x, y, lambdas, k, seed] = args else {
        return Err(syntax());
    };
    let x = mat(x)?;
    let (n, d) = x.shape();
    let y = vecn(y, n)?;
    let k = nat(k, 2, n.min(32))?;
    let grid = vector(lambdas)?;
    require(grid.len() <= 64 && grid.iter().all(|&v| v >= 0.))?;
    let mut rng = noise(seed)?;
    let mut ids = (0..n).collect::<Vec<_>>();
    for j in (1..n).rev() {
        ids.swap(j, (rng.uniform() * (j + 1) as f64) as usize)
    }
    let mut scores = vec![0.; grid.len()];
    let mut design = M::from_element(n, d + 1, 1.);
    design.columns_mut(1, d).copy_from(&x);
    for fold in 0..k {
        rm::limits::tick();
        let (test, train): (Vec<_>, Vec<_>) = (0..n).partition(|&i| ids[i] % k == fold);
        let a = design.select_rows(&train);
        let b = y.select_rows(&train);
        let gram = a.transpose() * &a;
        let rhs = a.transpose() * b;
        for (idx, &lambda) in grid.iter().enumerate() {
            let mut g = gram.clone();
            for j in 1..=d {
                g[(j, j)] += lambda
            }
            let beta = g.cholesky().ok_or_else(failed)?.solve(&rhs);
            for &i in &test {
                let pred = (design.row(i) * &beta)[0];
                scores[idx] += (pred - y[i]).powi(2)
            }
        }
    }
    let mut out: Table = grid
        .iter()
        .zip(scores)
        .map(|(&l, s)| vec![l, (s / n as f64).sqrt()])
        .collect();
    out.sort_by(|a, b| a[1].total_cmp(&b[1]));
    Ok(out)
}
pub(super) fn compute(op: &str, args: &[&str]) -> Run<(&'static str, Table)> {
    Ok(match (op, args) {
        ("ccd", [d, c]) => (
            "central composite design",
            ccd(nat(d, 1, 10)?, nat(c, 1, 128)?),
        ),
        ("surface", [x, y, test]) => {
            let x = mat(x)?;
            (
                "quadratic coefficients / predictions",
                surface(&x, &vecn(y, x.nrows())?, &mat(test)?)?,
            )
        }
        ("cv", _) => ("ridge lambda, validation RMSE (best first)", cv(args)?),
        _ => return Err(syntax()),
    })
}
