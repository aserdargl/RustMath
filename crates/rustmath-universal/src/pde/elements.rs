//! Scalar -Δu=f on unit squares and cubes. Conforming Kuhn simplices
//! share edge nodes even across adjacent cube faces.
use super::*;
use numerics::Sparse;
type V = [f64; 3];
type Id = [usize; 3];
type Basis = Vec<(f64, V)>;
fn digits(mut i: usize, n: usize) -> Id {
    std::array::from_fn(|_| {
        let j = i % n;
        i /= n;
        j
    })
}
fn lin([i, j, k]: Id, n: usize) -> usize {
    i + n * (j + n * k)
}
fn knots(p: usize) -> Vec<f64> {
    match p {
        1 => vec![0., 1.],
        2 => vec![0., 0.5, 1.],
        _ => {
            let r = 1. / 5f64.sqrt();
            vec![0., (1. - r) / 2., (1. + r) / 2., 1.]
        }
    }
}
fn lagrange(nodes: &[f64], i: usize, x: f64) -> (f64, f64) {
    let (mut y, mut d) = (1., 0.);
    for (j, &z) in nodes.iter().enumerate() {
        if i != j {
            d = (d * (x - z) + y) / (nodes[i] - z);
            y *= (x - z) / (nodes[i] - z)
        }
    }
    (y, d)
}
struct Rule {
    ids: Vec<Id>,
    samples: Vec<(V, f64, Basis)>,
}
fn rule(dim: usize, p: usize, perm: Option<Id>) -> Rule {
    let mut ids = vec![];
    let nodes = knots(p);
    if let Some(order) = perm {
        let mut v = [0; 3];
        ids.push(v);
        for &axis in &order[..dim] {
            v[axis] = p;
            ids.push(v)
        }
        if p == 2 {
            for i in 0..=dim {
                for j in i + 1..=dim {
                    ids.push(std::array::from_fn(|k| (ids[i][k] + ids[j][k]) / 2))
                }
            }
        }
    } else {
        ids.extend((0..(p + 1).pow(dim as u32)).map(|i| digits(i, p + 1)))
    }
    let mut samples = vec![];
    let g = [
        0.06943184420297371,
        0.33000947820757187,
        0.6699905217924281,
        0.9305681557970262,
    ];
    let w = [
        0.17392742256872693,
        0.32607257743127307,
        0.32607257743127307,
        0.17392742256872693,
    ];
    for k in 0..4usize.pow(dim as u32) {
        let index = digits(k, 4);
        let mut x = [0.; 3];
        let mut weight = 1.;
        for j in 0..dim {
            x[j] = g[index[j]];
            weight *= w[index[j]]
        }
        let basis = if let Some(order) = perm {
            // Duffy map onto 1 >= x[order[0]] >= ... >= 0.
            let mut b = vec![(0., [0.; 3]); dim + 1];
            b[0].0 = 1.;
            let mut prod = 1.;
            for (i, &axis) in order[..dim].iter().enumerate() {
                weight *= prod;
                prod *= g[index[i]];
                x[axis] = prod;
                b[i].0 -= prod;
                b[i].1[axis] = -1.;
                b[i + 1].0 = prod;
                b[i + 1].1[axis] = 1.;
            }
            if p == 2 {
                for i in 0..=dim {
                    for j in i + 1..=dim {
                        let ((u, du), (v, dv)) = (b[i], b[j]);
                        b.push((
                            4. * u * v,
                            std::array::from_fn(|k| 4. * (du[k] * v + u * dv[k])),
                        ));
                    }
                }
                for (v, d) in &mut b[..=dim] {
                    *d = d.map(|z| z * (4. * *v - 1.));
                    *v *= 2. * *v - 1.;
                }
            }
            b
        } else {
            ids.iter()
                .map(|id| {
                    let mut y = 1.;
                    let mut grad = [0.; 3];
                    for j in 0..dim {
                        let (t, d) = lagrange(&nodes, id[j], x[j]);
                        grad = grad.map(|v| v * t);
                        grad[j] = y * d;
                        y *= t
                    }
                    (y, grad)
                })
                .collect()
        };
        samples.push((x, weight, basis))
    }
    Rule { ids, samples }
}
struct Grid {
    dim: usize,
    axis: Vec<f64>,
    values: Vec<f64>,
}
fn assemble(dim: usize, p: usize, rules: &[Rule], grid: &[f64], f: &Expr, b: &Expr) -> Run<Grid> {
    let n = grid.len() - 1;
    let m = n * p + 1;
    let size = m.pow(dim as u32);
    if size > 16000
        || n.pow(dim as u32) * rules.len() * rules[0].samples.len() * rules[0].ids.len().pow(2)
            > 45_000_000
    {
        return Err(limit());
    }
    let labels = &["x", "y", "z"][..dim];
    let mut axis = vec![];
    for pair in grid.windows(2) {
        for t in &knots(p)[..p] {
            axis.push(pair[0] + t * (pair[1] - pair[0]))
        }
    }
    axis.push(1.);
    let mut indices = vec![None; size];
    let mut values = vec![0.; size];
    let mut rhs = vec![];
    for i in 0..size {
        let d = digits(i, m);
        if d[..dim].iter().any(|&j| j == 0 || j == m - 1) {
            values[i] = eval(b, labels, &d.map(|k| axis[k]))?
        } else {
            indices[i] = Some(rhs.len());
            rhs.push(0.)
        }
    }
    if rhs.is_empty() {
        return Err(syntax());
    }
    let mut mat = vec![];
    for cell in 0..n.pow(dim as u32) {
        rm::limits::tick();
        let base = digits(cell, n);
        let h = base.map(|j| grid[j + 1] - grid[j]);
        let vol = h[..dim].iter().product::<f64>();
        for r in rules {
            let ids = r
                .ids
                .iter()
                .map(|id| lin(std::array::from_fn(|i| base[i] * p + id[i]), m))
                .collect::<Vec<_>>();
            let l = ids.len();
            let mut local = vec![0.; l * l];
            for (x, w, shape) in &r.samples {
                let at: V = std::array::from_fn(|j| grid[base[j]] + h[j] * x[j]);
                let load = eval(f, labels, &at)?;
                for (i, (phi, d)) in shape.iter().enumerate() {
                    if let Some(row) = indices[ids[i]] {
                        rhs[row] += w * vol * phi * load;
                    }
                    for (j, (_, e)) in shape[..=i].iter().enumerate() {
                        local[i * l + j] +=
                            w * vol * (0..dim).map(|k| d[k] * e[k] / h[k].powi(2)).sum::<f64>();
                    }
                }
            }
            for (i, &id) in ids.iter().enumerate() {
                if let Some(row) = indices[id] {
                    for (j, &other) in ids.iter().enumerate() {
                        let k = local[i.max(j) * l + i.min(j)];
                        if let Some(col) = indices[other] {
                            mat.push((row, col, k))
                        } else {
                            rhs[row] -= k * values[other]
                        }
                    }
                }
            }
        }
    }
    let sol = Sparse::new(rhs.len(), mat)
        .and_then(|m| m.cg(&rhs, 1e-11, 4096))
        .ok_or_else(failed)?;
    for (i, row) in indices.iter().enumerate() {
        if let Some(j) = row {
            values[i] = sol.vector[*j]
        }
    }
    Ok(Grid { dim, axis, values })
}
// Refine strips adjacent to the largest jump of the normal derivative.
// Splitting the same coordinate lines on each axis keeps the grid conforming.
fn refine(g: &Grid) -> Run<(Vec<f64>, f64)> {
    let m = g.axis.len();
    let mut score = vec![0f64; m - 1];
    for (i, &u) in g.values.iter().enumerate() {
        let d = digits(i, m);
        for (k, &j) in d[..g.dim].iter().enumerate() {
            if j == 0 || j == m - 1 {
                continue;
            }
            let stride = m.pow(k as u32);
            let (a, b) = (g.axis[j] - g.axis[j - 1], g.axis[j + 1] - g.axis[j]);
            let jump = ((g.values[i + stride] - u) / b - (u - g.values[i - stride]) / a).abs();
            score[j - 1] = score[j - 1].max(jump * a);
            score[j] = score[j].max(jump * b);
        }
    }
    let max = score.iter().copied().fold(0., f64::max);
    if !max.is_finite() {
        return Err(failed());
    }
    let mut next = vec![0.];
    for (i, &s) in score.iter().enumerate() {
        if s >= 0.6 * max && max > 1e-12 {
            next.push(g.axis[i].midpoint(g.axis[i + 1]))
        }
        next.push(g.axis[i + 1])
    }
    Ok((next, max))
}
pub(super) fn solve(
    kind: &str,
    p: usize,
    n: usize,
    f: &str,
    b: &str,
    rounds: usize,
    a: &mut Answer,
) -> Run {
    let dim = match kind {
        "tri" | "quad" => 2,
        "tet" | "hex" => 3,
        _ => return Err(syntax()),
    };
    let labels = &["x", "y", "z"][..dim];
    let (f, b) = (formula(f, labels)?, formula(b, labels)?);
    let rules = if matches!(kind, "tri" | "tet") {
        if p > 2 {
            return Err(syntax());
        }
        [
            [0, 1, 2],
            [1, 0, 2],
            [0, 2, 1],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ][..if dim == 2 { 2 } else { 6 }]
            .iter()
            .map(|&perm| rule(dim, p, Some(perm)))
            .collect::<Vec<_>>()
    } else {
        vec![rule(dim, p, None)]
    };
    let mut grid = (0..=n).map(|i| i as f64 / n as f64).collect::<Vec<_>>();
    let mut g = assemble(dim, p, &rules, &grid, &f, &b)?;
    for _ in 0..rounds {
        let (next, eta) = refine(&g)?;
        a.step(format!(
            "{} intervals, derivative jump indicator {eta}",
            grid.len() - 1
        ));
        if grid.len() == next.len() {
            break;
        }
        grid = next;
        g = assemble(dim, p, &rules, &grid, &f, &b)?;
    }
    let data = g
        .values
        .iter()
        .enumerate()
        .map(|(i, &v)| {
            let d = digits(i, g.axis.len());
            let mut row = d[..dim].iter().map(|&j| g.axis[j]).collect::<Vec<_>>();
            row.push(v);
            row
        })
        .collect();
    let mut cols = labels.to_vec();
    cols.push("u");
    output(
        a,
        &cols,
        data,
        &format!("FEM {kind}, p={p}, {} cells per axis", grid.len() - 1),
    )
}
pub(super) fn volume(n: usize, f: &str, b: &str, a: &mut Answer) -> Run {
    let vars = ["x", "y"];
    let (f, b) = (formula(f, &vars)?, formula(b, &vars)?);
    let h = 1. / n as f64;
    let mut rows = vec![];
    let mut rhs = vec![];
    let mut mat = vec![];
    for i in 0..n * n {
        let (x, y) = ((i % n) as f64 * h + h / 2., (i / n) as f64 * h + h / 2.);
        let mut r = h * h * eval(&f, &vars, &[x, y])?;
        let mut diag = 0.;
        for (dx, dy) in [(-1, 0), (1, 0), (0, -1), (0, 1)] {
            let (j, k) = ((i % n) as i32 + dx, (i / n) as i32 + dy);
            if j < 0 || k < 0 || j >= n as i32 || k >= n as i32 {
                diag += 2.;
                r += 2. * eval(&b, &vars, &[x + dx as f64 * h / 2., y + dy as f64 * h / 2.])?;
            } else {
                diag += 1.;
                mat.push((i, j as usize + n * k as usize, -1.))
            }
        }
        mat.push((i, i, diag));
        rhs.push(r);
        rows.push(vec![x, y]);
    }
    let result = Sparse::new(n * n, mat)
        .and_then(|m| m.cg(&rhs, 1e-11, 4096))
        .ok_or_else(failed)?;
    for (row, u) in rows.iter_mut().zip(result.vector) {
        row.push(u)
    }
    output(a, &["x", "y", "u"], rows, "Cell-centered finite volumes")
}
