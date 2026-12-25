use super::*;
pub(super) fn pca(args: &[&str], a: &mut Answer) -> Run {
    let &[src] = args else { return Err(syntax()) };
    let mut x = matrix(src)?;
    let (n, p) = (x.len(), x[0].len());
    if n < 2 {
        return Err(syntax());
    }
    let mut means = vec![];
    for j in 0..p {
        let m = moments(&x.iter().map(|r| r[j]).collect::<Vec<_>>())?.0;
        means.push(m);
        for row in &mut x {
            row[j] -= m
        }
    }
    let (_, s, vt) = rm::Matrix::new(x)
        .and_then(|m| m.svd())
        .map_err(|_| failed())?;
    let total = finite(dot(&s, &s))?;
    if total <= 0. {
        return Err(failed());
    }
    let mut output = vec![means];
    for (sigma, v) in s.iter().zip(vt.data) {
        let mut row = vec![sigma * sigma / (n - 1) as f64, sigma * sigma / total];
        row.extend(v);
        output.push(row)
    }
    rows(
        a,
        "Merkezlenmiş PCA",
        "Ortalamalar / her bileşen için özdeğer, açıklanan oran ve yön",
        output,
    )
}
// Right censoring. Tied failures are counted before removals at the same time.
pub(super) fn survival(args: &[&str], a: &mut Answer) -> Run {
    let &[src] = args else { return Err(syntax()) };
    let mut x = matrix(src)?;
    if x[0].len() != 2 || x.iter().any(|r| r[0] < 0. || !matches!(r[1], 0. | 1.)) {
        return Err(domain());
    }
    x.sort_by(|u, v| u[0].total_cmp(&v[0]));
    let (mut i, mut s, mut green, mut hazard) = (0, 1., 0f64, 0.);
    let mut data = vec![];
    while i < x.len() {
        let t = x[i][0];
        let n = (x.len() - i) as f64;
        let start = i;
        let mut d = 0.;
        while i < x.len() && x[i][0] == t {
            d += x[i][1];
            i += 1
        }
        s *= 1. - d / n;
        hazard += d / n;
        if n > d {
            green += d / (n * (n - d))
        }
        data.push(vec![
            t,
            n,
            d,
            (i - start) as f64 - d,
            s,
            s * green.sqrt(),
            hazard,
        ]);
    }
    rows(
        a,
        "Kaplan–Meier",
        "Zaman, riskteki sayı, olay, sansür, sağkalım, Greenwood standart hatası, Nelson–Aalen",
        data,
    )
}
pub(super) fn design(args: &[&str], a: &mut Answer) -> Run {
    let &[method, p, centers, seed] = args else {
        return Err(syntax());
    };
    let (p, centers) = (nat(p, 1, 10)?, nat(centers, 0, 128)?);
    let mut rng = noise(seed)?;
    let mut data = vec![];
    for mask in 0..(1 << p) {
        data.push(
            (0..p)
                .map(|k| if mask & (1 << k) == 0 { -1. } else { 1. })
                .collect(),
        )
    }
    if method == "ccd" {
        if p == 1 {
            return Err(domain());
        }
        for j in 0..p {
            for v in [-1., 1.] {
                let mut r = vec![0.; p];
                r[j] = v;
                data.push(r)
            }
        }
    } else if method != "factorial" {
        return Err(syntax());
    }
    data.extend(std::iter::repeat_n(vec![0.; p], centers));
    shuffle(&mut data, &mut rng);
    a.step(format!(
        "{} deney, {centers} merkez tekrarı, tohum {seed}",
        data.len()
    ));
    rows(
        a,
        method,
        "Kodlanmış faktörler, rastgele deney sırası",
        data,
    )
}
fn shuffle<T>(x: &mut [T], rng: &mut Noise) {
    for i in (1..x.len()).rev() {
        let j = (rng.uniform() * (i + 1) as f64) as usize;
        x.swap(i, j)
    }
}
pub(super) fn sample(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[src, spec, n, seed] = args else {
        return Err(syntax());
    };
    let (vars, b) = numerics::tape::bounds(spec)?;
    if b.iter().any(|v| !v.width().is_finite() || v.lo == v.hi) {
        return Err(domain());
    }
    let f = Tape::new(src, &vars)?;
    let n = nat(n, 2, 20000)?;
    let mut rng = noise(seed)?;
    let mut data = vec![vec![]; n];
    for v in b {
        let mut bins = (0..n).collect::<Vec<_>>();
        if op == "lhs" {
            shuffle(&mut bins, &mut rng)
        }
        for (row, i) in data.iter_mut().zip(bins) {
            let u = if op == "lhs" {
                (i as f64 + rng.uniform()) / n as f64
            } else {
                rng.uniform()
            };
            row.push((v.lo + u * v.width()).clamp(v.lo, v.hi));
        }
    }
    let mut y = Vec::with_capacity(n);
    for row in &mut data {
        let z = f.value(row)?;
        y.push(z);
        row.push(z)
    }
    let (m, var) = moments(&y)?;
    let mut summary = vec![m, var];
    if op == "mc" {
        let se = (var / n as f64).sqrt();
        summary.push(se);
        a.estimated_error = Some(se)
    }
    data.insert(0, summary);
    a.variables = vars;
    a.value = Some(m);
    rows(
        a,
        op,
        "Ortalama, örnek varyansı, MC için standart hata / örnek koordinatları ve çıktı",
        data,
    )?;
    a.evidence = Evidence::Sampled;
    Ok(())
}
