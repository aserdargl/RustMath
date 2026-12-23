//! Dense real tensors. Contraction outputs the unpaired left axes followed by the unpaired right axes.
use ndarray::{Array2, Dimension};
pub use ndarray::{ArrayD as Array, IxDyn};
use rustmath_core::linalg::Matrix;

pub type Tensor = Array<f64>;

pub fn from_matrix(m: &Matrix) -> Result<Tensor, String> {
    if m.data.len() != m.rows || m.data.iter().any(|r| r.len() != m.cols) {
        return Err("Invalid matrix shape".into());
    }
    Tensor::from_shape_vec(
        IxDyn(&[m.rows, m.cols]),
        m.data.iter().flatten().copied().collect(),
    )
    .map_err(|e| e.to_string())
}

fn free(t: &Tensor, axes: &[usize]) -> Result<Vec<usize>, String> {
    let mut taken = vec![false; t.ndim()];
    for &i in axes {
        if i >= t.ndim() || taken[i] {
            return Err("Invalid or repeated tensor axis".into());
        }
        taken[i] = true;
    }
    Ok((0..t.ndim()).filter(|&i| !taken[i]).collect())
}

fn flatten(t: &Tensor, left: &[usize], right: &[usize]) -> Result<Array2<f64>, String> {
    let size = |axes: &[usize]| {
        axes.iter()
            .try_fold(1usize, |n, &i| n.checked_mul(t.shape()[i]))
            .ok_or("Shape overflow")
    };
    let axes: Vec<_> = left.iter().chain(right).copied().collect();
    let view = t.view().permuted_axes(IxDyn(&axes));
    Array2::from_shape_vec((size(left)?, size(right)?), view.iter().copied().collect())
        .map_err(|e| e.to_string())
}

/// Sum over the indicated pairs of axes. Empty pairs give the outer product.
pub fn contract(a: &Tensor, b: &Tensor, pairs: &[(usize, usize)]) -> Result<Tensor, String> {
    let (ia, ib): (Vec<_>, Vec<_>) = pairs.iter().copied().unzip();
    let fa = free(a, &ia)?;
    let fb = free(b, &ib)?;
    if pairs.iter().any(|&(i, j)| a.shape()[i] != b.shape()[j]) {
        return Err("Axis lengths differ".into());
    }
    let shape: Vec<_> = fa
        .iter()
        .map(|&i| a.shape()[i])
        .chain(fb.iter().map(|&j| b.shape()[j]))
        .collect();
    let left = flatten(a, &fa, &ia)?;
    let right = flatten(b, &ib, &fb)?;
    shape
        .iter()
        .try_fold(1usize, |n, &d| n.checked_mul(d))
        .filter(|&n| n <= isize::MAX as usize / 8)
        .ok_or("Result shape overflow")?;
    left.dot(&right)
        .into_shape_with_order(IxDyn(&shape))
        .map_err(|e| e.to_string())
}

/// Sum a diagonal over two distinct axes, preserving the remaining order.
pub fn trace(t: &Tensor, i: usize, j: usize) -> Result<Tensor, String> {
    let axes = free(t, &[i, j])?;
    if t.shape()[i] != t.shape()[j] {
        return Err("Trace requires equal dimensions".into());
    }
    let shape: Vec<_> = axes.iter().map(|&k| t.shape()[k]).collect();
    let mut result = Tensor::zeros(IxDyn(&shape));
    for (index, entry) in result.indexed_iter_mut() {
        let mut at = vec![0; t.ndim()];
        for (&axis, &v) in axes.iter().zip(index.slice()) {
            at[axis] = v
        }
        for k in 0..t.shape()[i] {
            at[i] = k;
            at[j] = k;
            *entry += t[IxDyn(&at)]
        }
    }
    Ok(result)
}

/// Apply a linear map to one axis. Use a metric or its inverse to lower or raise an index.
pub fn transform_axis(t: &Tensor, axis: usize, map: &Matrix) -> Result<Tensor, String> {
    let out = contract(&from_matrix(map)?, t, &[(1, axis)])?;
    let mut order: Vec<_> = (1..t.ndim()).collect();
    order.insert(axis, 0);
    Ok(out.permuted_axes(IxDyn(&order)))
}
