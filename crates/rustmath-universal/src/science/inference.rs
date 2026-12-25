use super::*;
use nalgebra::{DMatrix, DVector};
type M = DMatrix<f64>;
type V = DVector<f64>;
type Table = Vec<Vec<f64>>;
mod control;
mod learning;
fn require(ok: bool) -> Run {
    if ok { Ok(()) } else { Err(domain()) }
}
fn mat(s: &str) -> Run<M> {
    let m = matrix(s)?;
    require(m.len() <= 4096)?;
    Ok(M::from_fn(m.len(), m[0].len(), |i, j| m[i][j]))
}
fn vecn(s: &str, n: usize) -> Run<V> {
    let v = vector(s)?;
    require(v.len() == n)?;
    Ok(V::from_vec(v))
}
fn table(m: &M) -> Table {
    m.row_iter().map(|r| r.iter().copied().collect()).collect()
}
fn least(x: &M, y: &V) -> Run<V> {
    require(x.nrows() >= x.ncols() && x.nrows() == y.len() && x.iter().all(|v| v.is_finite()))?;
    let svd =
        nalgebra::linalg::SVD::try_new(x.clone(), true, true, 1e-14, 1000).ok_or_else(failed)?;
    let tol = svd.singular_values.max() * 1e-12;
    require(svd.rank(tol) == x.ncols())?;
    svd.solve(y, tol).map_err(|_| failed())
}
pub(crate) fn models(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let (&op, args) = args.split_first().ok_or_else(syntax)?;
    let (label, data) = if q.task == Task::Control {
        control::compute(op, args)?
    } else {
        learning::compute(op, args)?
    };
    rows(a, op, label, data)?;
    if matches!(op, "hmc" | "nuts" | "forest" | "boost" | "kmeans" | "cv") {
        a.evidence = Evidence::Sampled
    }
    Ok(())
}
