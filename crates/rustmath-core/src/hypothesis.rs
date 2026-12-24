//! Classical hypothesis tests: statistic, degrees of freedom and p-value.
use crate::hypergeometric::{beta_ratio, gamma_ratios};
use crate::stats::{mean, normal_cdf, normal_quantile, variance};

#[derive(Debug, Clone, PartialEq)]
pub struct TestResult {
    pub name: String,
    pub symbol: &'static str,
    pub statistic: f64,
    pub df: Vec<f64>,
    pub p_value: f64,
    /// 95 % confidence interval of the estimated quantity.
    pub interval: Option<(f64, f64)>,
}

fn check(xs: &[f64], least: usize) -> Result<(), String> {
    if xs.len() < least {
        return Err(format!("Örneklemde en az {least} değer olmalı"));
    }
    if xs.iter().any(|x| !x.is_finite()) { Err("Örneklem sonlu sayılardan oluşmalı".into()) } else { Ok(()) }
}

/// `P(|T| ≥ |t|)`.
pub fn t_two_sided(t: f64, df: f64) -> Result<f64, String> {
    beta_ratio(0.5 * df, 0.5, df / (df + t * t))
}
/// `P(F ≥ f)`.
pub fn f_upper(f: f64, a: f64, b: f64) -> Result<f64, String> {
    beta_ratio(0.5 * b, 0.5 * a, b / (b + a * f.max(0.0)))
}
/// `P(χ² ≥ x)`.
pub fn chi2_upper(x: f64, df: f64) -> Result<f64, String> {
    Ok(gamma_ratios(0.5 * df, 0.5 * x.max(0.0))?.1)
}
/// Two-sided critical value of Student's distribution.
pub fn t_critical(alpha: f64, df: f64) -> Result<f64, String> {
    let (mut lo, mut hi) = (0.0, 1.0);
    while t_two_sided(hi, df)? > alpha {
        hi *= 2.0;
        if hi > 1e12 {
            return Err("Kritik değer bulunamadı".into());
        }
    }
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        if t_two_sided(mid, df)? > alpha { lo = mid } else { hi = mid }
    }
    Ok(f64::midpoint(lo, hi))
}

fn moments(xs: &[f64]) -> Result<(f64, f64, f64), String> {
    check(xs, 2)?;
    let (m, s) = (mean(xs).ok_or("Boş örneklem")?, variance(xs, true).ok_or("Varyans hesaplanamadı")?);
    Ok((m, s, xs.len() as f64))
}
const CONSTANT: &str = "Örneklem varyansı sıfır; test tanımsız";

fn student(name: &str, difference: f64, error: f64, df: f64, shift: f64) -> Result<TestResult, String> {
    if error <= 0.0 {
        return Err(CONSTANT.into());
    }
    let t = difference / error;
    let c = t_critical(0.05, df)? * error;
    let center = difference + shift;
    Ok(TestResult { name: name.into(), symbol: "t", statistic: t, df: vec![df], p_value: t_two_sided(t, df)?, interval: Some((center - c, center + c)) })
}

pub fn t_one_sample(xs: &[f64], mu: f64) -> Result<TestResult, String> {
    let (m, s, n) = moments(xs)?;
    student("Tek örneklem t testi (H₀: μ = μ₀)", m - mu, (s / n).sqrt(), n - 1.0, mu)
}

/// Welch's test; no equal-variance assumption.
pub fn t_two_sample(xs: &[f64], ys: &[f64]) -> Result<TestResult, String> {
    let ((m, s, n), (k, r, l)) = (moments(xs)?, moments(ys)?);
    let (a, b) = (s / n, r / l);
    if a + b <= 0.0 {
        return Err(CONSTANT.into());
    }
    let df = (a + b).powi(2) / (a * a / (n - 1.0) + b * b / (l - 1.0));
    student("İki örneklem Welch t testi (H₀: μ₁ = μ₂)", m - k, (a + b).sqrt(), df, 0.0)
}

pub fn t_paired(xs: &[f64], ys: &[f64]) -> Result<TestResult, String> {
    if xs.len() != ys.len() {
        return Err("Eşli testte örneklemler eşit uzunlukta olmalı".into());
    }
    let d: Vec<f64> = xs.iter().zip(ys).map(|(x, y)| x - y).collect();
    let mut r = t_one_sample(&d, 0.0)?;
    r.name = "Eşli t testi (H₀: ortalama fark = 0)".into();
    Ok(r)
}

pub fn z_test(xs: &[f64], mu: f64, sigma: f64) -> Result<TestResult, String> {
    check(xs, 1)?;
    if sigma.is_nan() || sigma <= 0.0 {
        return Err("σ pozitif olmalı".into());
    }
    let error = sigma / (xs.len() as f64).sqrt();
    let m = mean(xs).ok_or("Boş örneklem")?;
    let z = (m - mu) / error;
    let c = normal_quantile(0.975, 0.0, 1.0) * error;
    Ok(TestResult { name: "z testi (H₀: μ = μ₀, σ biliniyor)".into(), symbol: "z", statistic: z, df: vec![], p_value: 2.0 * normal_cdf(-z.abs(), 0.0, 1.0), interval: Some((m - c, m + c)) })
}

/// Two-sided test of equal variances.
pub fn f_test(xs: &[f64], ys: &[f64]) -> Result<TestResult, String> {
    let ((_, s, n), (_, r, l)) = (moments(xs)?, moments(ys)?);
    if s <= 0.0 || r <= 0.0 {
        return Err(CONSTANT.into());
    }
    let f = s / r;
    // The reciprocal swaps degrees of freedom. Evaluate both tails directly:
    // subtracting a rounded upper probability from 1 loses small p-values.
    let upper = f_upper(f, n - 1.0, l - 1.0)?;
    let lower = f_upper(r / s, l - 1.0, n - 1.0)?;
    Ok(TestResult { name: "F testi (H₀: σ₁² = σ₂²)".into(), symbol: "F", statistic: f, df: vec![n - 1.0, l - 1.0], p_value: (2.0 * upper.min(lower)).min(1.0), interval: None })
}

pub fn anova(groups: &[Vec<f64>]) -> Result<TestResult, String> {
    if groups.len() < 2 {
        return Err("ANOVA en az iki grup ister".into());
    }
    for g in groups {
        check(g, 1)?;
    }
    let total: f64 = groups.iter().map(|g| g.len() as f64).sum();
    let grand = groups.iter().flatten().sum::<f64>() / total;
    let (mut between, mut within) = (0.0, 0.0);
    for g in groups {
        let m = mean(g).ok_or("Boş grup")?;
        between += g.len() as f64 * (m - grand).powi(2);
        within += g.iter().map(|x| (x - m).powi(2)).sum::<f64>();
    }
    let (a, b) = (groups.len() as f64 - 1.0, total - groups.len() as f64);
    if b < 1.0 || within <= 0.0 {
        return Err(CONSTANT.into());
    }
    let f = between / a / (within / b);
    Ok(TestResult { name: "Tek yönlü ANOVA (H₀: bütün ortalamalar eşit)".into(), symbol: "F", statistic: f, df: vec![a, b], p_value: f_upper(f, a, b)?, interval: None })
}

pub fn chi2_fit(observed: &[f64], expected: &[f64]) -> Result<TestResult, String> {
    check(observed, 2)?;
    if observed.len() != expected.len() || expected.iter().any(|e| e.is_nan() || *e <= 0.0) || observed.iter().any(|o| *o < 0.0) {
        return Err("Gözlenen ve beklenen sayılar eşit uzunlukta ve pozitif olmalı".into());
    }
    let (a, b): (f64, f64) = (observed.iter().sum(), expected.iter().sum());
    if (a - b).abs() > 1e-8 * a.max(1.0) {
        return Err(format!("Gözlenen toplam ({a}) ile beklenen toplam ({b}) eşit olmalı"));
    }
    let x = observed.iter().zip(expected).map(|(o, e)| (o - e).powi(2) / e).sum();
    let df = observed.len() as f64 - 1.0;
    Ok(TestResult { name: "χ² uyum testi".into(), symbol: "χ²", statistic: x, df: vec![df], p_value: chi2_upper(x, df)?, interval: None })
}

/// Independence in a contingency table (no continuity correction).
pub fn chi2_independence(table: &[Vec<f64>]) -> Result<TestResult, String> {
    let columns = table.first().map_or(0, Vec::len);
    if table.len() < 2 || columns < 2 || table.iter().any(|r| r.len() != columns || r.iter().any(|x| x.is_nan() || *x < 0.0)) {
        return Err("Tablo en az 2×2 olmalı ve negatif sayı içermemeli".into());
    }
    let rows: Vec<f64> = table.iter().map(|r| r.iter().sum()).collect();
    let sums: Vec<f64> = (0..columns).map(|j| table.iter().map(|r| r[j]).sum()).collect();
    let total: f64 = rows.iter().sum();
    if rows.iter().chain(&sums).any(|s| *s <= 0.0) {
        return Err("Tabloda tamamen sıfır satır veya sütun var".into());
    }
    let mut x = 0.0;
    for (row, r) in table.iter().zip(&rows) {
        for (o, c) in row.iter().zip(&sums) {
            let e = r * c / total;
            x += (o - e).powi(2) / e;
        }
    }
    let df = (table.len() - 1) as f64 * (columns - 1) as f64;
    Ok(TestResult { name: "χ² bağımsızlık testi".into(), symbol: "χ²", statistic: x, df: vec![df], p_value: chi2_upper(x, df)?, interval: None })
}

/// Tail of the limiting Kolmogorov distribution.
fn kolmogorov(x: f64) -> f64 {
    if x < 0.2 {
        return 1.0;
    }
    if x < 1.18 {
        // The dual series converges fast for small arguments.
        let t = -std::f64::consts::PI.powi(2) / (8.0 * x * x);
        let s: f64 = (0..20).map(|k| (f64::from(2 * k + 1).powi(2) * t).exp()).sum();
        return (1.0 - (2.0 * std::f64::consts::PI).sqrt() / x * s).clamp(0.0, 1.0);
    }
    let s: f64 = (1..100).map(|k| (if k % 2 == 1 { 1.0 } else { -1.0 }) * (-2.0 * f64::from(k * k) * x * x).exp()).sum();
    (2.0 * s).clamp(0.0, 1.0)
}

/// Exact `P(D_n ≥ d)` by the matrix power of Marsaglia, Tsang and Wang.
fn kolmogorov_exact(n: usize, d: f64) -> f64 {
    let nd = n as f64 * d;
    let k = nd.floor() as usize + 1;
    let (m, h) = (2 * k - 1, k as f64 - nd);
    let mut a = vec![vec![0.0f64; m]; m];
    for (i, row) in a.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = if i + 1 >= j { 1.0 } else { 0.0 };
        }
    }
    for i in 0..m {
        a[i][0] -= h.powi(i as i32 + 1);
        a[m - 1][i] -= h.powi((m - i) as i32);
    }
    a[m - 1][0] += if 2.0 * h > 1.0 { (2.0 * h - 1.0).powi(m as i32) } else { 0.0 };
    for (i, row) in a.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            for g in 1..=(i + 1).saturating_sub(j) {
                *x /= g as f64;
            }
        }
    }
    let product = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Vec<Vec<f64>> {
        a.iter().map(|r| (0..m).map(|j| r.iter().zip(b).map(|(x, c)| x * c[j]).sum()).collect()).collect()
    };
    let mut power: Vec<Vec<f64>> = (0..m).map(|i| (0..m).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
    let mut left = n;
    while left > 0 {
        if left & 1 == 1 {
            power = product(&power, &a);
        }
        a = product(&a, &a);
        left >>= 1;
    }
    let p = (1..=n).fold(power[k - 1][k - 1], |p, i| p * i as f64 / n as f64);
    (1.0 - p).clamp(0.0, 1.0)
}

/// Kolmogorov–Smirnov against `Normal(μ, σ)`; exact p-value up to 100 values, asymptotic above.
pub fn ks_normal(xs: &[f64], mu: f64, sigma: f64) -> Result<TestResult, String> {
    check(xs, 5)?;
    if sigma.is_nan() || sigma <= 0.0 {
        return Err("σ pozitif olmalı".into());
    }
    let mut s = xs.to_vec();
    s.sort_by(f64::total_cmp);
    let n = s.len() as f64;
    let d = s.iter().enumerate().fold(0.0f64, |d, (k, x)| {
        let f = normal_cdf(*x, mu, sigma);
        d.max(f - k as f64 / n).max((k as f64 + 1.0) / n - f)
    });
    let exact = xs.len() <= 100;
    let p_value = if exact { kolmogorov_exact(xs.len(), d) } else { kolmogorov(n.sqrt() * d) };
    let name = format!("Kolmogorov–Smirnov testi (normal dağılım; {} p)", if exact { "kesin" } else { "asimptotik" });
    Ok(TestResult { name, symbol: "D", statistic: d, df: vec![], p_value, interval: None })
}
