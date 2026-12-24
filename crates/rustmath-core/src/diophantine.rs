//! Integer solutions of linear equations and of quadratic equations in two unknowns.
use crate::bigint::BigInt;
use crate::number_theory::extended_gcd;
use crate::poly::{Monomial, MultiPoly};

fn signed(value: i128, name: &str, first: bool) -> String {
    let sign = if value < 0 { "-" } else if first { "" } else { "+" };
    let size = value.unsigned_abs();
    let body = if name.is_empty() { size.to_string() } else if size == 1 { name.into() } else { format!("{size}{name}") };
    if first { format!("{sign}{body}") } else { format!(" {sign} {body}") }
}

fn combination(constant: i128, terms: &[(i128, &str)]) -> String {
    let mut out = String::new();
    if constant != 0 || terms.iter().all(|t| t.0 == 0) {
        out = signed(constant, "", true);
    }
    for (c, name) in terms.iter().filter(|t| t.0 != 0) {
        out += &signed(*c, name, out.is_empty());
    }
    out
}

/// `Σ a_i x_i = c`: a particular solution and a basis of the homogeneous solutions.
#[allow(clippy::type_complexity)]
pub fn linear(a: &[i128], c: i128) -> Option<(Vec<i128>, Vec<Vec<i128>>)> {
    let count = a.len();
    // Unimodular column operations: a·U = (g, 0, …, 0)
    let mut row = a.to_vec();
    let mut u: Vec<Vec<i128>> = (0..count).map(|i| (0..count).map(|j| i128::from(i == j)).collect()).collect();
    for k in 1..count {
        if row[k] == 0 {
            continue;
        }
        let (g, s, t) = extended_gcd(row[0], row[k]);
        let (p, q) = (row[0] / g, row[k] / g);
        for r in &mut u {
            let (x, y) = (r[0], r[k]);
            r[0] = x.checked_mul(s)?.checked_add(y.checked_mul(t)?)?;
            r[k] = y.checked_mul(p)?.checked_sub(x.checked_mul(q)?)?;
        }
        (row[0], row[k]) = (g, 0);
    }
    let g = row[0];
    if g == 0 || c % g != 0 {
        return None;
    }
    let mut particular: Vec<i128> = u.iter().map(|r| r[0].checked_mul(c / g)).collect::<Option<_>>()?;
    let basis: Vec<Vec<i128>> = (1..count).map(|k| u.iter().map(|r| r[k]).collect()).collect();
    // Shorten the particular solution along each direction.
    for _ in 0..4 {
        for b in &basis {
            let norm: f64 = b.iter().map(|x| (*x as f64).powi(2)).sum();
            let k = (particular.iter().zip(b).map(|(x, y)| *x as f64 * *y as f64).sum::<f64>() / norm).round() as i128;
            for (x, y) in particular.iter_mut().zip(b) {
                *x = x.checked_sub(k.checked_mul(*y)?)?;
            }
        }
    }
    Some((particular, basis))
}

fn root(n: u128) -> u128 {
    let mut r = (n as f64).sqrt() as u128;
    while r * r > n {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= n {
        r += 1;
    }
    r
}

/// Least positive solution of `x² − D y² = ±1`: `(x, y, sign)`.
fn pell_unit(d: i128) -> (BigInt, BigInt, i32) {
    let a0 = root(d as u128) as i128;
    let (mut m, mut q, mut a) = (0, 1, a0);
    let (mut p0, mut p1) = (BigInt::one(), BigInt::from_i128(a0));
    let (mut q0, mut q1) = (BigInt::zero(), BigInt::one());
    let mut sign = -1;
    loop {
        m = a * q - m;
        q = (d - m * m) / q;
        if q == 1 {
            return (p1, q1, sign);
        }
        a = (a0 + m) / q;
        let step = BigInt::from_i128(a);
        (p0, p1) = (p1.clone(), step.clone() * p1 + p0);
        (q0, q1) = (q1.clone(), step * q1 + q0);
        sign = -sign;
    }
}

fn pell(d: i128, target: i128, x: &str, y: &str) -> Result<String, String> {
    let (u, w, sign) = pell_unit(d);
    let big = BigInt::from_i128;
    // Least solution of x² − D y² = 1.
    let (t, s) = if sign == 1 { (u, w) } else { (u.clone() * u.clone() + big(d) * w.clone() * w.clone(), big(2) * u * w) };
    // Every class has a member with y² ≤ |N| (t ± 1) / (2D).
    let reach = (target.unsigned_abs() as f64 * (t.to_f64() + 1.0) / (2.0 * d as f64)).sqrt();
    if !reach.is_finite() || reach > 2e6 {
        return Err("Temel çözümler bu yöntem için çok büyük".into());
    }
    let mut classes: Vec<(i128, i128)> = Vec::new();
    for b in 0..=reach as i128 + 1 {
        let square = target + d * b * b;
        if square < 0 {
            continue;
        }
        let a = root(square as u128) as i128;
        if a * a == square {
            for pair in [(a, b), (-a, b)] {
                let equivalent = |&(p, q): &(i128, i128)| {
                    // (a − b√D)(p + q√D) / N must be integral with sign included.
                    let (r, k) = (pair.0 * p - d * pair.1 * q, pair.0 * q - pair.1 * p);
                    r % target == 0 && k % target == 0
                };
                if !classes.iter().any(equivalent) {
                    classes.push(pair);
                }
            }
        }
    }
    if classes.is_empty() {
        return Ok("\\emptyset".into());
    }
    let surd = |a: &str, b: &str| format!("{a} + {b}\\sqrt{{{d}}}");
    let list: Vec<String> = classes.iter().map(|(a, b)| surd(&a.to_string(), &b.to_string())).collect();
    Ok(format!(
        "{x} + {y}\\sqrt{{{d}}} = \\pm\\left(a\\right)\\left({}\\right)^{{k}},\\quad k \\in \\mathbb{{Z}},\\quad a \\in \\left\\{{{}\\right\\}}",
        surd(&t.to_string(), &s.to_string()),
        list.join(",\\; ")
    ))
}

fn pairs(list: &[(i128, i128)], x: &str, y: &str) -> String {
    if list.is_empty() {
        return "\\emptyset".into();
    }
    let body: Vec<String> = list.iter().map(|(a, b)| format!("\\left({a}, {b}\\right)")).collect();
    format!("\\left({x}, {y}\\right) \\in \\left\\{{{}\\right\\}}", body.join(",\\; "))
}

/// Integers solving `p = 0`.
pub fn solve(p: &MultiPoly) -> Result<String, String> {
    const BIG: &str = "Katsayılar çok büyük";
    let names: Vec<String> = p.terms.keys().flat_map(|m| m.keys().cloned()).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let scale = p.terms.values().try_fold(1i128, |l, c| {
        let g = crate::number_theory::gcd(l.unsigned_abs(), c.den.unsigned_abs()) as i128;
        (l / g).checked_mul(c.den)
    });
    let scale = scale.ok_or(BIG)?;
    let at = |m: &[(&str, u32)]| -> i128 {
        let key: Monomial = m.iter().map(|(k, d)| ((*k).to_string(), *d)).collect();
        p.terms.get(&key).map_or(0, |c| c.num * (scale / c.den))
    };
    let degree = p.terms.keys().map(|m| m.values().sum::<u32>()).max().unwrap_or(0);
    if names.is_empty() {
        return Err("Denklemde bilinmeyen yok".into());
    }
    if degree == 1 {
        let a: Vec<i128> = names.iter().map(|k| at(&[(k, 1)])).collect();
        let Some((start, basis)) = linear(&a, -at(&[])) else { return Ok("\\emptyset".into()) };
        let letters: Vec<String> = if basis.len() == 1 { vec!["k".into()] } else { (1..=basis.len()).map(|i| format!("k_{i}")).collect() };
        let rows: Vec<String> = names
            .iter()
            .enumerate()
            .map(|(i, name)| {
                let terms: Vec<(i128, &str)> = basis.iter().zip(&letters).map(|(b, l)| (b[i], l.as_str())).collect();
                format!("{name} = {}", combination(start[i], &terms))
            })
            .collect();
        let tail = if letters.is_empty() { String::new() } else { format!(",\\quad {} \\in \\mathbb{{Z}}", letters.join(", ")) };
        return Ok(rows.join(",\\quad ") + &tail);
    }
    if let [x, y, z] = &names[..]
        && degree == 2
        && p.terms.len() == 3
    {
        // x² + y² = z² in any order
        let c = [x, y, z].map(|k| at(&[(k, 2)]));
        if c.iter().all(|k| k.abs() == c[0].abs() && *k != 0)
            && let Some(odd) = (0..3).find(|&i| c[i].signum() != c[(i + 1) % 3].signum() && c[i].signum() != c[(i + 2) % 3].signum())
        {
            let (a, b) = (&names[(odd + 1) % 3], &names[(odd + 2) % 3]);
            return Ok(format!(
                "{a} = k\\left(m^{{2}} - n^{{2}}\\right),\\quad {b} = 2kmn,\\quad {} = \\pm k\\left(m^{{2}} + n^{{2}}\\right)\\quad\\text{{({a} ve {b} yer değiştirebilir)}},\\quad k, m, n \\in \\mathbb{{Z}},\\; \\gcd(m, n) = 1",
                names[odd]
            ));
        }
    }
    let [x, y] = &names[..] else { return Err("İkinci dereceden denklemler iki bilinmeyenli olmalı".into()) };
    if degree != 2 {
        return Err("Yalnızca doğrusal ve iki bilinmeyenli ikinci derece denklemler desteklenir".into());
    }
    let (a, b, c) = (at(&[(x, 2)]), at(&[(x, 1), (y, 1)]), at(&[(y, 2)]));
    let (d, e, f) = (at(&[(x, 1)]), at(&[(y, 1)]), at(&[]));
    if [a, b, c, d, e, f].iter().any(|k| k.abs() > 1_000_000_000) {
        return Err(BIG.into());
    }
    let value = |i: i128, j: i128| a * i * i + b * i * j + c * j * j + d * i + e * j + f;
    let disc = b * b - 4 * a * c;
    if disc < 0 {
        // Ellipse: the discriminant in y bounds x.
        let (p, q, r) = (disc as f64, (2 * b * e - 4 * c * d) as f64, (e * e - 4 * c * f) as f64);
        let inner = q * q - 4.0 * p * r;
        if inner < 0.0 {
            return Ok("\\emptyset".into());
        }
        let (lo, hi) = ((-q + inner.sqrt()) / (2.0 * p), (-q - inner.sqrt()) / (2.0 * p));
        if hi - lo > 5e6 {
            return Err("Aranacak aralık çok büyük".into());
        }
        let mut found = Vec::new();
        for i in lo.floor() as i128 - 1..=hi.ceil() as i128 + 1 {
            let (h, k) = (b * i + e, a * i * i + d * i + f);
            let under = h * h - 4 * c * k;
            if under < 0 {
                continue;
            }
            let s = root(under as u128) as i128;
            if s * s == under {
                let mut ys: Vec<i128> = [-h - s, -h + s].into_iter().filter(|t| t % (2 * c) == 0).map(|t| t / (2 * c)).collect();
                ys.sort_unstable();
                ys.dedup();
                found.extend(ys.into_iter().map(|j| (i, j)));
            }
        }
        debug_assert!(found.iter().all(|&(i, j)| value(i, j) == 0));
        if found.len() > 400 {
            return Err(format!("{} çözüm var; liste çok uzun", found.len()));
        }
        return Ok(pairs(&found, x, y));
    }
    if a == 0 && c == 0 {
        // b x y + d x + e y + f = 0  ⇔  (b x + e)(b y + d) = d e − b f
        let target = d * e - b * f;
        if target == 0 {
            let line = |k: i128, name: &str, other: &str| (k % b == 0).then(|| format!("{name} = {},\\; {other} \\in \\mathbb{{Z}}", -k / b));
            let rows: Vec<String> = [line(e, x, y), line(d, y, x)].into_iter().flatten().collect();
            return Ok(if rows.is_empty() { "\\emptyset".into() } else { rows.join(" \\;\\text{ veya }\\; ") });
        }
        let size = target.unsigned_abs();
        if size > 1_000_000_000_000 {
            return Err(BIG.into());
        }
        let mut found = Vec::new();
        for k in (1..=root(size)).filter(|k| size % k == 0) {
            for r in [k as i128, -(k as i128), (size / k) as i128, -((size / k) as i128)] {
                let s = target / r;
                if (r - e) % b == 0 && (s - d) % b == 0 {
                    found.push(((r - e) / b, (s - d) / b));
                }
            }
        }
        found.sort_unstable();
        found.dedup();
        return Ok(pairs(&found, x, y));
    }
    if b == 0 && d == 0 && e == 0 && a != 0 && c != 0 {
        // a x² + c y² + f = 0 with opposite signs
        let (p, q, k, x, y) = if a.abs() == 1 { (a, c, f, x, y) } else if c.abs() == 1 { (c, a, f, y, x) } else { return Err("Pell denkleminde bir karenin katsayısı ±1 olmalı".into()) };
        let (d, target) = (-q * p, -k * p);
        let s = root(d as u128) as i128;
        if s * s != d {
            if target == 0 {
                return Ok(pairs(&[(0, 0)], x, y));
            }
            return pell(d, target, x, y);
        }
        if target == 0 {
            return Ok(format!("{x} = \\pm {},\\quad {y} = k,\\quad k \\in \\mathbb{{Z}}", signed(s, "k", true)));
        }
        // (x − s y)(x + s y) = N
        let size = target.unsigned_abs();
        let mut found = Vec::new();
        for r in (1..=root(size)).filter(|r| size % r == 0).flat_map(|r| [r as i128, -(r as i128), (size / r) as i128, -((size / r) as i128)]) {
            let t = target / r;
            if (r + t) % 2 == 0 && (t - r) % (2 * s) == 0 {
                found.push(((r + t) / 2, (t - r) / (2 * s)));
            }
        }
        found.sort_unstable();
        found.dedup();
        return Ok(pairs(&found, x, y));
    }
    Err("Bu ikinci derece denklem türü desteklenmiyor (elips, xy'li çarpan ve Pell türleri destekleniyor)".into())
}
