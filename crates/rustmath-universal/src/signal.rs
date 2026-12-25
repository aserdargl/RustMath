//! Row-major complex transforms and uniformly sampled real signals.
use super::*;
use numerics::{domain, num, rows, size, syntax, vector};
use rustfft::FftPlanner;
pub use rustfft::num_complex::Complex64 as C;
use std::f64::consts::PI;
mod filters;
pub use filters::{apply, lowpass};
const MAX: usize = 1 << 20;
fn valid(x: &[f64]) -> bool {
    !x.is_empty() && x.len() <= MAX && x.iter().all(|v| v.is_finite())
}
/// The inverse is scaled by the product of the dimensions.
pub fn fft(shape: &[usize], data: &[C], inverse: bool) -> Option<Vec<C>> {
    if shape.is_empty()
        || shape.len() > 32
        || data.is_empty()
        || data.len() > MAX
        || shape.iter().try_fold(1usize, |a, &b| a.checked_mul(b))? != data.len()
    {
        return None;
    }
    let mut y = data.to_vec();
    let mut stride = 1;
    let mut planner = FftPlanner::new();
    for &n in shape.iter().rev() {
        let plan = if inverse {
            planner.plan_fft_inverse(n)
        } else {
            planner.plan_fft_forward(n)
        };
        let mut scratch = vec![C::default(); plan.get_inplace_scratch_len()];
        let mut lane = vec![C::default(); n];
        for block in y.chunks_exact_mut(stride * n) {
            for j in 0..stride {
                for (k, z) in lane.iter_mut().enumerate() {
                    *z = block[k * stride + j]
                }
                plan.process_with_scratch(&mut lane, &mut scratch);
                for (k, z) in lane.iter().enumerate() {
                    block[k * stride + j] = *z
                }
            }
        }
        stride *= n;
    }
    if inverse {
        for z in &mut y {
            *z /= data.len() as f64
        }
    }
    y.iter().all(|z| z.is_finite()).then_some(y)
}
/// Orthogonal Haar coefficients, coarse approximation first.
pub fn haar(x: &[f64], levels: usize, inverse: bool) -> Option<Vec<f64>> {
    if !valid(x) || levels == 0 || levels > 20 || !x.len().is_multiple_of(1 << levels) {
        return None;
    }
    let mut y = x.to_vec();
    let mut tmp = y.clone();
    let k = std::f64::consts::FRAC_1_SQRT_2;
    for i in 0..levels {
        let n = x.len() >> if inverse { levels - i } else { i + 1 };
        for j in 0..n {
            let (a, b, c, d) = if inverse {
                (j, n + j, 2 * j, 2 * j + 1)
            } else {
                (2 * j, 2 * j + 1, j, n + j)
            };
            tmp[c] = (y[a] + y[b]) * k;
            tmp[d] = (y[a] - y[b]) * k;
        }
        y[..2 * n].copy_from_slice(&tmp[..2 * n]);
    }
    valid(&y).then_some(y)
}
pub fn denoise(x: &[f64], levels: usize, threshold: f64) -> Option<Vec<f64>> {
    if threshold < 0. || !threshold.is_finite() {
        return None;
    }
    let mut y = haar(x, levels, false)?;
    for v in &mut y[x.len() >> levels..] {
        *v = v.signum() * (v.abs() - threshold).max(0.)
    }
    haar(&y, levels, true)
}
fn window(n: usize) -> Vec<f64> {
    (0..n)
        .map(|j| 0.5 - 0.5 * (2. * PI * j as f64 / n as f64).cos())
        .collect()
}
fn frames(len: usize, n: usize, hop: usize) -> Option<usize> {
    if len == 0 || len > MAX || !(2..=MAX).contains(&n) || hop == 0 || hop > n / 2 {
        return None;
    }
    let count = (len + n / 2).div_ceil(hop);
    (count <= MAX / n).then_some(count)
}
/// Centered, zero extended, periodic Hann windows, all complex bins.
pub fn stft(x: &[f64], n: usize, hop: usize) -> Option<Vec<Vec<C>>> {
    if !valid(x) {
        return None;
    }
    let count = frames(x.len(), n, hop)?;
    let w = window(n);
    let plan = FftPlanner::new().plan_fft_forward(n);
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let mut row: Vec<_> = w
            .iter()
            .enumerate()
            .map(|(j, &v)| {
                C::new(
                    v * x
                        .get((i * hop + j).wrapping_sub(n / 2))
                        .copied()
                        .unwrap_or(0.),
                    0.,
                )
            })
            .collect();
        plan.process(&mut row);
        if row.iter().any(|z| !z.is_finite()) {
            return None;
        }
        out.push(row);
    }
    Some(out)
}
/// Real synthesis from Hermitian frames, with sample-wise overlap normalization.
pub fn istft(data: &[Vec<C>], len: usize, hop: usize) -> Option<Vec<f64>> {
    let n = data.first()?.len();
    if frames(len, n, hop)? != data.len() {
        return None;
    }
    let w = window(n);
    let mut out = vec![0.; len];
    let mut weight = out.clone();
    let plan = FftPlanner::new().plan_fft_inverse(n);
    for (i, row) in data.iter().enumerate() {
        if row.len() != n
            || row.iter().enumerate().any(|(j, z)| {
                !z.is_finite() || (*z - row[(n - j) % n].conj()).norm() > 1e-8 * (1. + z.norm())
            })
        {
            return None;
        }
        let mut y = row.clone();
        plan.process(&mut y);
        for j in 0..n {
            let k = (i * hop + j).wrapping_sub(n / 2);
            if k < len {
                out[k] += w[j] * y[j].re / n as f64;
                weight[k] += w[j] * w[j]
            }
        }
    }
    for (x, v) in out.iter_mut().zip(weight) {
        *x /= v
    }
    valid(&out).then_some(out)
}
/// Welch one-sided density per Hz, without detrending. Drop incomplete windows.
pub fn psd(x: &[f64], fs: f64, n: usize, hop: usize) -> Option<Vec<f64>> {
    if !valid(x)
        || fs <= 0.
        || !fs.is_finite()
        || !(2..=x.len()).contains(&n)
        || !(1..=n).contains(&hop)
    {
        return None;
    }
    let count = 1 + (x.len() - n) / hop;
    if count > 8 * MAX / n {
        return None;
    }
    let w = window(n);
    let scale = fs * count as f64 * w.iter().map(|v| v * v).sum::<f64>();
    if !scale.is_finite() {
        return None;
    }
    let mut p = vec![0.; 1 + n / 2];
    let plan = FftPlanner::new().plan_fft_forward(n);
    for r in x.windows(n).step_by(hop) {
        let mut y = r
            .iter()
            .zip(&w)
            .map(|(x, w)| C::new(x * w, 0.))
            .collect::<Vec<_>>();
        plan.process(&mut y);
        for (j, v) in p.iter_mut().enumerate() {
            *v += y[j].norm_sqr() / scale * if j == 0 || 2 * j == n { 1. } else { 2. }
        }
    }
    valid(&p).then_some(p)
}
/// Two-dimensional convolution, reflection without repeating the boundary pixel.
pub fn convolve(image: &[Vec<f64>], kernel: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let (h, w, m, n) = (
        image.len(),
        image.first()?.len(),
        kernel.len(),
        kernel.first()?.len(),
    );
    if m % 2 != 1
        || n % 2 != 1
        || w == 0
        || h.checked_mul(w)? > MAX
        || m.checked_mul(n)? > 64 * MAX / (h * w)
        || image.iter().any(|r| r.len() != w || !valid(r))
        || kernel.iter().any(|r| r.len() != n || !valid(r))
    {
        return None;
    }
    fn reflect(i: usize, j: usize, k: usize, l: usize) -> usize {
        if l == 1 {
            return 0;
        }
        let d = 2 * (l - 1);
        let a = (i + k / 2).abs_diff(j) % d;
        a.min(d - a)
    }
    let mut out = vec![vec![0.; w]; h];
    for (i, r) in out.iter_mut().enumerate() {
        for (j, v) in r.iter_mut().enumerate() {
            for (a, row) in kernel.iter().enumerate() {
                for (b, c) in row.iter().enumerate() {
                    *v += c * image[reflect(i, a, m, h)][reflect(j, b, n, w)];
                }
            }
        }
        if !valid(r) {
            return None;
        }
    }
    Some(out)
}
fn image(kind: &str, x: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let kernel = |r: [[f64; 3]; 3]| convolve(x, &r.map(|v| v.to_vec()));
    match kind {
        "blur" => kernel([[1. / 9.; 3]; 3]),
        "sharpen" => kernel([[0., -1., 0.], [-1., 5., -1.], [0., -1., 0.]]),
        "sobel" => {
            let mut a = kernel([[-1., 0., 1.], [-2., 0., 2.], [-1., 0., 1.]])?;
            let b = kernel([[-1., -2., -1.], [0.; 3], [1., 2., 1.]])?;
            for (p, q) in a.iter_mut().flatten().zip(b.iter().flatten()) {
                *p = p.hypot(*q)
            }
            Some(a)
        }
        _ => None,
    }
}
fn peak(p: &[f64], step: f64) -> f64 {
    let i = (1..p.len())
        .max_by(|&i, &j| p[i].total_cmp(&p[j]))
        .unwrap_or(0);
    if p[i] > 0. { i as f64 * step } else { 0. }
}
/// Mean, RMS, population deviation, crossing rate, non-DC peak Hz, centroid Hz.
pub fn features(x: &[f64], fs: f64) -> Option<[f64; 6]> {
    if !valid(x) || x.len() < 4 {
        return None;
    }
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    let centered = x.iter().map(|v| v - mean).collect::<Vec<_>>();
    let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / n).sqrt();
    let rate = x.windows(2).filter(|r| (r[0] < 0.) != (r[1] < 0.)).count() as f64 / (n - 1.);
    let p = psd(&centered, fs, x.len(), x.len())?;
    let total = p.iter().sum::<f64>();
    let centroid = if total > 0. {
        p.iter().enumerate().map(|(i, v)| i as f64 * v).sum::<f64>() / total * fs / n
    } else {
        0.
    };
    let out = [
        mean,
        rms(x),
        rms(&centered),
        rate,
        peak(&p, fs / n),
        centroid,
    ];
    valid(&out).then_some(out)
}
/// Standardized nearest class centroid. Constant training dimensions are ignored.
pub fn classify<'a>(
    x: &[f64],
    fs: f64,
    training: &[(&'a str, Vec<f64>)],
) -> Option<(&'a str, f64)> {
    let query = features(x, fs)?;
    let mut groups = BTreeMap::new();
    let mut mean = [0.; 6];
    let mut variance = [0.; 6];
    for (i, (label, samples)) in training.iter().enumerate() {
        if label.is_empty() {
            return None;
        }
        let f = features(samples, fs)?;
        let (center, count) = groups.entry(*label).or_insert(([0.; 6], 0.));
        *count += 1.;
        for j in 0..6 {
            let d = f[j] - mean[j];
            mean[j] += d / (i + 1) as f64;
            variance[j] += d * (f[j] - mean[j]);
            center[j] += (f[j] - center[j]) / *count;
        }
    }
    if groups.len() < 2 || !valid(&variance) {
        return None;
    }
    let mut scores = vec![];
    for (name, (center, _)) in groups {
        let d = (0..6)
            .filter(|&i| variance[i] > 0.)
            .map(|i| (query[i] - center[i]).powi(2) * training.len() as f64 / variance[i])
            .sum::<f64>()
            .sqrt();
        if !d.is_finite() {
            return None;
        }
        scores.push((name, d))
    }
    scores.sort_by(|a, b| a.1.total_cmp(&b.1));
    (scores[0].1 < scores[1].1).then_some(scores[0])
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let (&op, args) = args.split_first().ok_or_else(syntax)?;
    let integer = |s: &str| size(s, MAX);
    let parts = |y: &[C]| {
        [
            y.iter().map(|z| z.re).collect::<Vec<_>>(),
            y.iter().map(|z| z.im).collect(),
        ]
    };
    let data = match (op, args) {
        ("fft" | "ifft", [shape, re, ..]) if args.len() <= 3 => {
            let shape = shape.split(';').map(integer).collect::<Run<Vec<_>>>()?;
            let x = vector(re)?;
            let im = if let Some(s) = args.get(2) {
                vector(s)?
            } else {
                vec![0.; x.len()]
            };
            if im.len() != x.len() {
                return Err(syntax());
            }
            let v = x
                .into_iter()
                .zip(im)
                .map(|(r, i)| C::new(r, i))
                .collect::<Vec<_>>();
            parts(&fft(&shape, &v, op == "ifft").ok_or_else(domain)?).to_vec()
        }
        ("filter", [kind, n, fs, fc, rp, rs, ..]) if args.len() <= 7 => {
            let sos = lowpass(kind, integer(n)?, num(fs)?, num(fc)?, num(rp)?, num(rs)?)
                .ok_or_else(domain)?;
            if let Some(x) = args.get(6) {
                vec![apply(&sos, &vector(x)?).ok_or_else(domain)?]
            } else {
                sos.iter().map(|s| s.to_vec()).collect()
            }
        }
        ("haar" | "ihaar", [x, l]) => {
            vec![haar(&vector(x)?, integer(l)?, op == "ihaar").ok_or_else(domain)?]
        }
        ("denoise", [x, l, t]) => {
            vec![denoise(&vector(x)?, integer(l)?, num(t)?).ok_or_else(domain)?]
        }
        ("stft" | "spectrogram" | "reconstruct", [x, n, h]) => {
            let (x, n, h) = (vector(x)?, integer(n)?, integer(h)?);
            let y = stft(&x, n, h).ok_or_else(domain)?;
            match op {
                "stft" => y.iter().flat_map(|r| parts(r)).collect(),
                "spectrogram" => y
                    .iter()
                    .map(|r| r[..=n / 2].iter().map(|z| z.norm_sqr()).collect())
                    .collect(),
                _ => vec![istft(&y, x.len(), h).ok_or_else(domain)?],
            }
        }
        ("psd", [x, fs, n, h]) => {
            let (fs, n) = (num(fs)?, integer(n)?);
            let p = psd(&vector(x)?, fs, n, integer(h)?).ok_or_else(domain)?;
            let df = fs / n as f64;
            a.value = Some(peak(&p, df));
            vec![p, (0..=n / 2).map(|j| j as f64 * df).collect()]
        }
        ("image", [kind, x]) => {
            image(kind, &x.split('|').map(vector).collect::<Run<Vec<_>>>()?).ok_or_else(domain)?
        }
        ("features", [x, fs]) => vec![features(&vector(x)?, num(fs)?).ok_or_else(domain)?.to_vec()],
        ("classify", [x, fs, train]) => {
            let examples = train
                .split('|')
                .map(|s| {
                    let (label, v) = s.split_once(':').ok_or_else(syntax)?;
                    Ok((label, vector(v)?))
                })
                .collect::<Run<Vec<_>>>()?;
            let (label, d) = classify(&vector(x)?, num(fs)?, &examples).ok_or_else(domain)?;
            a.value = Some(d);
            a.step("Nearest standardized class centroid");
            a.success(label.to_owned(), Evidence::Sampled);
            return Ok(());
        }
        _ => return Err(syntax()),
    };
    rows(a, data, op)
}
