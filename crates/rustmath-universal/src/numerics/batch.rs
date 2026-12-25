use super::*;
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn avx(x: &[f64], y: &[f64]) -> f64 {
    use std::arch::x86_64::*;
    let mut v = _mm256_setzero_pd();
    let mut i = 0;
    // Caller ensures equally long slices. Unaligned loads stay inside each.
    while i + 4 <= x.len() {
        let (a, b) = unsafe {
            (
                _mm256_loadu_pd(x.as_ptr().add(i)),
                _mm256_loadu_pd(y.as_ptr().add(i)),
            )
        };
        v = _mm256_add_pd(v, _mm256_mul_pd(a, b));
        i += 4;
    }
    let mut t = [0.; 4];
    unsafe { _mm256_storeu_pd(t.as_mut_ptr(), v) }
    t.iter().sum::<f64>() + scalar(&x[i..], &y[i..])
}
fn scalar(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
pub(super) fn dot(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    #[cfg(target_arch = "x86_64")]
    if x.len() >= 4 && std::is_x86_feature_detected!("avx") {
        return unsafe { avx(x, y) };
    }
    scalar(x, y)
}
/// Row-major dense matrix-vector product. Zero-copy row blocks per worker.
pub fn matvec(a: &[f64], x: &[f64], jobs: usize) -> Option<Vec<f64>> {
    if jobs == 0
        || a.is_empty()
        || x.is_empty()
        || !a.len().is_multiple_of(x.len())
        || !a.iter().chain(x).all(|v| v.is_finite())
    {
        return None;
    }
    let n = a.len() / x.len();
    let mut out = vec![0.; n];
    let work = |rows: &[f64], dst: &mut [f64]| {
        for (v, r) in dst.iter_mut().zip(rows.chunks_exact(x.len())) {
            *v = dot(r, x)
        }
    };
    #[cfg(not(target_family = "wasm"))]
    if jobs > 1 && n > 1 {
        let chunk = n.div_ceil(jobs.min(32));
        std::thread::scope(|scope| {
            for (r, d) in a.chunks(chunk * x.len()).zip(out.chunks_mut(chunk)) {
                scope.spawn(move || work(r, d));
            }
        });
    } else {
        work(a, &mut out)
    }
    #[cfg(target_family = "wasm")]
    work(a, &mut out);
    out.iter().all(|v| v.is_finite()).then_some(out)
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    let &[m, x, jobs] = args else {
        return Err(syntax());
    };
    let (m, x) = (vector(m)?, vector(x)?);
    if jobs == "gpu" {
        let y = gpu_matvec(&m, &x).map_err(|s| fail(Reason::NoMethod, s))?;
        return rows(a, vec![y], "CUDA FP64");
    }
    let y = matvec(&m, &x, size(jobs, 32)?).ok_or_else(syntax)?;
    rows(a, vec![y], "Satır bloklarıyla matris-vektör çarpımı")
}

/// Explicit GPU path. Never silently replace a requested GPU run by CPU execution.
pub fn gpu_matvec(a: &[f64], x: &[f64]) -> Result<Vec<f64>, String> {
    if x.is_empty()
        || a.is_empty()
        || a.len() > i32::MAX as usize
        || !a.len().is_multiple_of(x.len())
        || !a.iter().chain(x).all(|v| v.is_finite())
    {
        return Err("Geçersiz GPU matrisi".into());
    }
    #[cfg(all(windows, target_arch = "x86_64"))]
    {
        super::cuda::run(a, x)
    }
    #[cfg(not(all(windows, target_arch = "x86_64")))]
    {
        Err("CUDA yolu Windows x64 gerektirir".into())
    }
}

pub(super) fn dense(values: &[f64], n: usize) -> Run<rm::Matrix> {
    if n == 0 || n > 64 || values.len() != n * n {
        return Err(syntax());
    }
    rm::Matrix::new(values.chunks_exact(n).map(|x| x.to_vec()).collect()).map_err(|_| syntax())
}
/// FMA product error and compensated accumulation of b-Ax.
fn residual(m: &rm::Matrix, x: &[f64], b: &[f64]) -> Run<Vec<f64>> {
    m.data
        .iter()
        .zip(b)
        .map(|(row, &rhs)| {
            let mut sum = rhs;
            let mut err = 0.;
            for (&v, &w) in row.iter().zip(x) {
                let p = -v * w;
                let t = sum + p;
                err += (-v).mul_add(w, -p)
                    + if sum.abs() >= p.abs() {
                        (sum - t) + p
                    } else {
                        (p - t) + sum
                    };
                sum = t;
            }
            finite(sum + err)
        })
        .collect()
}
pub(super) fn stability(args: &[&str], a: &mut Answer) -> Run {
    let &[m, b] = args else { return Err(syntax()) };
    let b = vector(b)?;
    let m = dense(&vector(m)?, b.len())?;
    let norm = |m: &rm::Matrix| {
        m.data
            .iter()
            .map(|r| r.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0., f64::max)
    };
    let max = |x: &[f64]| x.iter().map(|v| v.abs()).fold(0., f64::max);
    let solve = |b: &[f64]| m.solve_linear_system(b).map_err(|_| failed());
    let cond = finite(norm(&m) * norm(&m.inverse().map_err(|_| failed())?))?;
    let mut x = solve(&b)?;
    let mut r = residual(&m, &x, &b)?;
    for _ in 0..4 {
        if max(&r) == 0. {
            break;
        }
        let trial = x
            .iter()
            .zip(solve(&r)?)
            .map(|(v, d)| v + d)
            .collect::<Vec<_>>();
        let next = residual(&m, &trial, &b)?;
        if max(&next) >= max(&r) {
            break;
        }
        x = trial;
        r = next;
    }
    let d = finite(norm(&m) * max(&x) + max(&b))?;
    let eta = if d == 0. { 0. } else { max(&r) / d };
    if cond * f64::EPSILON > 1e-8 {
        a.step("Kötü koşullu matris, küçük artık ileri hatayı garanti etmez")
    }
    rows(
        a,
        vec![x, vec![cond, max(&r), eta]],
        "İyileştirilmiş çözüm, sonsuz normda koşul sayısı, artık ve bağıl geri hata",
    )
}
