//! Dimensional analysis and SI engineering calculations.
use super::*;
use numerics::{domain, num, rows, syntax, vector};
use rm::units::{Quantity, parse_unit};
use std::f64::consts::PI;
fn check(ok: bool) -> Run {
    if ok { Ok(()) } else { Err(domain()) }
}
fn unit_error(s: String) -> Fault {
    fail(Reason::Domain, s)
}
fn groups(units: &[&str], a: &mut Answer) -> Run {
    use rm::{BigInt as Z, BigRational as Q};
    let n = units.len();
    check((1..=48).contains(&n))?;
    let z = Q::from_int(Z::zero());
    let mut m = vec![vec![z.clone(); n]; 7];
    for (j, s) in units.iter().enumerate() {
        let u = parse_unit(s).map_err(unit_error)?;
        check(u.offset_si == 0.)?;
        let d = u.dimension;
        for (i, v) in [
            d.mass,
            d.length,
            d.time,
            d.current,
            d.temperature,
            d.amount,
            d.luminosity,
        ]
        .into_iter()
        .enumerate()
        {
            m[i][j] = Q::from_int(Z::from_i64(v.into()))
        }
    }
    let mut pivots = vec![];
    for j in 0..n {
        let k = pivots.len();
        let Some(i) = (k..7).find(|&i| m[i][j] != z) else {
            continue;
        };
        m.swap(i, k);
        let pivot = m[k][j].clone();
        for v in &mut m[k] {
            *v = (v.clone() / pivot.clone()).ok_or_else(domain)?
        }
        let row = m[k].clone();
        for (i, r) in m.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let f = r[j].clone();
            for (v, w) in r.iter_mut().zip(&row) {
                *v = v.clone() - f.clone() * w.clone()
            }
        }
        pivots.push(j)
    }
    for j in 0..n {
        if pivots.contains(&j) {
            continue;
        }
        let mut x = vec![z.clone(); n];
        x[j] = Q::from_int(Z::one());
        for (i, &p) in pivots.iter().enumerate() {
            x[p] = -m[i][j].clone()
        }
        let scale = x.iter().fold(Z::one(), |v, q| v.lcm(&q.den));
        a.components.push(
            x.iter()
                .map(|v| (v.num.clone() * scale.clone() / v.den.clone()).to_string())
                .collect(),
        );
    }
    let count = n - pivots.len();
    a.value = Some(count as f64);
    a.success(
        format!("{count} independent Pi groups, rank {}", pivots.len()),
        Evidence::Exact,
    );
    Ok(())
}
fn convert(x: f64, from: &str, to: &str) -> Run<f64> {
    let reference = |s: &str| match s {
        "dBm" => Some(0.001),
        "dBW" => Some(1.),
        _ => None,
    };
    let q = if let Some(scale) = reference(from) {
        let w = scale * 10f64.powf(x / 10.);
        check(w > 0. && w.is_finite())?;
        Quantity::with_unit(w, "W")
    } else {
        Quantity::with_unit(x, from)
    }
    .map_err(unit_error)?;
    let y = if let Some(scale) = reference(to) {
        let w = q.convert_to("W").map_err(unit_error)?;
        check(w > 0.)?;
        10. * (w / scale).log10()
    } else {
        q.convert_to(to).map_err(unit_error)?
    };
    check(y.is_finite())?;
    Ok(y)
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let (&op, args) = args.split_first().ok_or_else(syntax)?;
    if op == "pi" {
        return groups(args, a);
    }
    if let ("convert", [x, from, to]) = (op, args) {
        let y = vector(x)?
            .into_iter()
            .map(|v| convert(v, from, to))
            .collect::<Run<Vec<_>>>()?;
        if y.len() == 1 {
            a.value = Some(y[0])
        }
        a.unit = Some(to.to_string());
        rows(a, vec![y], op)?;
        a.result.push_str(&format!(" {to}"));
        return Ok(());
    }
    let p = args.iter().map(|v| num(v)).collect::<Run<Vec<_>>>()?;
    let (label, data) = model(op, &p)?;
    rows(a, vec![data], label)
}

fn model(op: &str, p: &[f64]) -> Run<(&'static str, Vec<f64>)> {
    let positive = || check(p.iter().all(|&x| x > 0.));
    Ok(match (op, p) {
        ("gas", &[pressure, t, r, cp]) => {
            positive()?;
            check(cp > r)?;
            let gamma = cp / (cp - r);
            (
                "density, cv, gamma, sound speed",
                vec![pressure / (r * t), cp - r, gamma, (gamma * r * t).sqrt()],
            )
        }
        ("sutherland", &[t, t0, mu, s]) => {
            positive()?;
            (
                "dynamic viscosity",
                vec![mu * (t / t0).powf(1.5) * (t0 + s) / (t + s)],
            )
        }
        ("elastic", &[e, v, x, y, z, xy, yz, zx]) => {
            check(e > 0. && v > -1. && v < 0.5)?;
            let g = e / (2. * (1. + v));
            let bulk = e / (3. * (1. - 2. * v));
            let mean = (x + y + z) / 3.;
            let normal = |s| 2. * g * (s - mean) + bulk * (x + y + z);
            let (a, b, c) = (normal(x), normal(y), normal(z));
            let vm = (0.5 * ((a - b).powi(2) + (b - c).powi(2) + (c - a).powi(2))
                + 3. * g * g * (xy * xy + yz * yz + zx * zx))
                .sqrt();
            (
                "stress xx yy zz xy yz zx, von Mises",
                vec![a, b, c, g * xy, g * yz, g * zx, vm],
            )
        }
        ("wave", &[eps, mu, f]) => {
            positive()?;
            let c = 1. / (eps * mu).sqrt();
            (
                "lossless speed, impedance, wavelength, wave number",
                vec![c, (mu / eps).sqrt(), c / f, 2. * PI * f / c],
            )
        }
        ("faraday", &[turns, area, db]) => {
            check(turns >= 1. && turns.fract() == 0. && area > 0.)?;
            ("induced EMF", vec![-turns * area * db])
        }
        ("wall", &[k, l, h1, h2, area, t1, t2]) => {
            check(k > 0. && l > 0. && h1 > 0. && h2 > 0. && area > 0.)?;
            let u = 1. / (1. / h1 + l / k + 1. / h2);
            let flux = u * (t1 - t2);
            (
                "U, heat flux, rate, surface temperatures",
                vec![u, flux, area * flux, t1 - flux / h1, t2 + flux / h2],
            )
        }
        ("fick", &[d, l, area, c1, c2]) => {
            check(d > 0. && l > 0. && area > 0. && c1 >= 0. && c2 >= 0.)?;
            let flux = d * (c1 - c2) / l;
            ("diffusive flux, rate", vec![flux, area * flux])
        }
        ("pipe", &[rho, mu, v, d, l, rough]) => {
            check(rho > 0. && mu > 0. && v > 0. && d > 0. && l > 0. && rough >= 0. && rough < d)?;
            let re = rho * v * d / mu;
            let f = if re < 2300. {
                64. / re
            } else {
                if re < 4000. {
                    return Err(fail(Reason::UnsupportedDomain, "Transition flow"));
                }
                let mut x = 7.;
                for _ in 0..80 {
                    let next = -2. * (rough / (3.7 * d) + 2.51 * x / re).log10();
                    if (next - x).abs() < 1e-12 {
                        break;
                    }
                    x = next;
                }
                check((x + 2. * (rough / (3.7 * d) + 2.51 * x / re).log10()).abs() < 1e-9)?;
                1. / (x * x)
            };
            (
                "Re, Darcy friction factor, pressure drop, flow",
                vec![re, f, f * l / d * rho * v * v / 2., PI * d * d * v / 4.],
            )
        }
        ("composite", &[ef, vf, em, vm, f]) => {
            check(
                ef > 0.
                    && em > 0.
                    && (-1.0..0.5).contains(&vf)
                    && vf > -1.
                    && vm > -1.
                    && vm < 0.5
                    && (0.0..=1.).contains(&f),
            )?;
            let mix = |a, b| f * a + (1. - f) * b;
            let harmonic = |a: f64, b: f64| 1. / mix(1. / a, 1. / b);
            let e1 = mix(ef, em);
            let e2 = harmonic(ef, em);
            let nu = mix(vf, vm);
            let g = harmonic(ef / (2. * (1. + vf)), em / (2. * (1. + vm)));
            let den = 1. - nu * nu * e2 / e1;
            (
                "Voigt E1, Reuss E2, nu12, G12, Q11 Q22 Q12 Q66",
                vec![e1, e2, nu, g, e1 / den, e2 / den, nu * e2 / den, g],
            )
        }
        _ => return Err(syntax()),
    })
}
