//! Vector calculus in curvilinear coordinates, curvature of a metric and index contraction.
use std::collections::{BTreeMap, HashMap};

use crate::build::{add, call, div, free_vars, mul, n, neg, parse, sub, v};
use crate::cas::{Expr, differentiate, eval, expr_to_latex, simplify};
use crate::random_variables::split_top;
mod calculus;
pub use calculus::Form;

/// Orthogonal coordinates with their scale factors.
pub struct Coordinates {
    pub names: [String; 3],
    pub scale: [Expr; 3],
}

impl Coordinates {
    pub fn parse(name: &str) -> Result<Self, String> {
        let names = |a: &str, b: &str, c: &str| [a.to_string(), b.to_string(), c.to_string()];
        Ok(match name.trim().to_lowercase().as_str() {
            "" | "kartezyen" | "cartesian" => Self { names: names("x", "y", "z"), scale: [n(1.0), n(1.0), n(1.0)] },
            "silindirik" | "cylindrical" => Self { names: names("r", "θ", "z"), scale: [n(1.0), v("r"), n(1.0)] },
            // θ is the polar angle, φ the azimuth.
            "küresel" | "spherical" => Self { names: names("r", "θ", "φ"), scale: [n(1.0), v("r"), mul(v("r"), call("sin", v("θ")))] },
            other => return Err(format!("Bilinmeyen koordinat sistemi '{other}' (kartezyen, silindirik, küresel)")),
        })
    }

    fn d(&self, e: &Expr, i: usize) -> Result<Expr, String> {
        differentiate(e, &self.names[i])
    }
    fn volume(&self) -> Expr {
        let [a, b, c] = self.scale.clone();
        mul(a, mul(b, c))
    }

    pub fn gradient(&self, f: &Expr) -> Result<Vec<Expr>, String> {
        (0..3).map(|i| Ok(neat(&div(self.d(f, i)?, self.scale[i].clone())))).collect()
    }
    pub fn divergence(&self, field: &[Expr; 3]) -> Result<Expr, String> {
        let mut sum = n(0.0);
        for i in 0..3 {
            let flux = simplify(&mul(field[i].clone(), simplify(&div(self.volume(), self.scale[i].clone()))));
            sum = add(sum, neat(&div(self.d(&flux, i)?, self.volume())));
        }
        Ok(neat(&sum))
    }
    pub fn curl(&self, field: &[Expr; 3]) -> Result<Vec<Expr>, String> {
        (0..3)
            .map(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                let along = |m: usize| simplify(&mul(self.scale[m].clone(), field[m].clone()));
                let turn = sub(self.d(&along(k), j)?, self.d(&along(j), k)?);
                Ok(neat(&div(turn, mul(self.scale[j].clone(), self.scale[k].clone()))))
            })
            .collect()
    }
    pub fn laplacian(&self, f: &Expr) -> Result<Expr, String> {
        let g: [Expr; 3] = self.gradient(f)?.try_into().map_err(|_| "Üç bileşen gerekli")?;
        self.divergence(&g)
    }

    /// `∇f`, `∇·(…)`, `∇×(…)`, `∇²f`, also in LaTeX.
    pub fn evaluate(&self, text: &str) -> Result<String, String> {
        let s = text.replace("\\nabla", "∇").replace("\\cdot", "·").replace("\\times", "×").replace("\\left", "").replace("\\right", "");
        let s = s.replace("^{2}", "²").replace("^2", "²").replacen("∇ ", "∇", 1);
        let s = s.trim().replace("\\theta", "θ").replace("\\varphi", "φ").replace("\\phi", "φ");
        let vector = |t: &str| -> Result<[Expr; 3], String> {
            let inner = t.trim().strip_prefix('(').and_then(|t| t.strip_suffix(')')).ok_or("Vektör alanı (P, Q, R) biçiminde olmalı")?;
            let parts: Vec<Expr> = split_top(inner).iter().map(|p| self.read(p)).collect::<Result<_, _>>()?;
            parts.try_into().map_err(|_| "Vektör alanının üç bileşeni olmalı".to_string())
        };
        let rest = s.strip_prefix('∇').ok_or("Girdi ∇ ile başlamalı: ∇f, ∇·(…), ∇×(…), ∇²f")?.trim();
        if let Some(t) = rest.strip_prefix('·') {
            return Ok(expr_to_latex(&self.divergence(&vector(t)?)?));
        }
        if let Some(t) = rest.strip_prefix('×') {
            return Ok(self.column(&self.curl(&vector(t)?)?));
        }
        if let Some(t) = rest.strip_prefix('²') {
            return Ok(expr_to_latex(&self.laplacian(&self.read(t)?)?));
        }
        Ok(self.column(&self.gradient(&self.read(rest)?)?))
    }

    fn read(&self, text: &str) -> Result<Expr, String> {
        // `²` was only meant for the operator.
        Ok(greek(&parse(&text.replace('²', "^2"))?))
    }

    fn column(&self, list: &[Expr]) -> String {
        let rows: Vec<String> = list.iter().map(expr_to_latex).collect();
        format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}\\quad\\text{{({} yönlerinde)}}", rows.join(" \\\\ "), self.names.join(", "))
    }
}

/// LaTeX names of the angles as the characters used here.
fn greek(e: &Expr) -> Expr {
    [("\\theta", "θ"), ("\\phi", "φ"), ("\\varphi", "φ"), ("ϕ", "φ"), ("theta", "θ"), ("phi", "φ")]
        .iter()
        .fold(e.clone(), |e, (from, to)| crate::calculus::substitute(&e, from, &v(to)))
}

/// Shortest of a few equivalent forms; zero when the value vanishes at many points.
fn neat(e: &Expr) -> Expr {
    let names = free_vars(e);
    let mut seen = 0;
    let mut zero = true;
    for k in 0..12 {
        let env: HashMap<String, f64> =
            names.iter().enumerate().map(|(i, name)| (name.clone(), 0.31 + ((i * 7 + k * 5) as f64 * 0.618_033_988_7).fract() * 1.9)).collect();
        if let Ok(value) = eval(e, &env)
            && value.is_finite()
        {
            seen += 1;
            zero &= value.abs() < 1e-10;
        }
    }
    if seen >= 6 && zero {
        return n(0.0);
    }
    crate::canonical::shortest(e)
}

fn is_zero(e: &Expr) -> bool {
    matches!(e, Expr::Num(x) if *x == 0.0)
}

/// Curvature of a metric `g_ij`.
pub struct Curvature {
    pub names: Vec<String>,
    pub inverse: Vec<Vec<Expr>>,
    pub determinant: Expr,
    /// `Γ^i_{jk}`
    pub christoffel: Vec<Vec<Vec<Expr>>>,
    /// `R^i_{jkl}`
    pub riemann: Vec<Vec<Vec<Vec<Expr>>>>,
    pub ricci: Vec<Vec<Expr>>,
    pub scalar: Expr,
}

fn determinant(m: &[Vec<Expr>]) -> Expr {
    if m.len() == 1 {
        return m[0][0].clone();
    }
    let mut sum = n(0.0);
    for (j, e) in m[0].iter().enumerate().filter(|(_, e)| !is_zero(e)) {
        let term = mul(e.clone(), determinant(&minor(m, 0, j)));
        sum = if j % 2 == 0 { add(sum, term) } else { sub(sum, term) };
    }
    simplify(&sum)
}

fn minor(m: &[Vec<Expr>], r: usize, c: usize) -> Vec<Vec<Expr>> {
    m.iter().enumerate().filter(|(i, _)| *i != r).map(|(_, row)| row.iter().enumerate().filter(|(j, _)| *j != c).map(|(_, e)| e.clone()).collect()).collect()
}

pub fn curvature(names: &[String], metric: &[Vec<Expr>]) -> Result<Curvature, String> {
    compute_curvature(names, metric, neat)
}

/// Symbolic components without the display path's sampled zero heuristic.
pub fn geometry(names: &[String], metric: &[Vec<Expr>]) -> Result<Curvature, String> {
    compute_curvature(names, metric, crate::canonical::shortest)
}
fn compute_curvature(names: &[String], metric: &[Vec<Expr>], neat: fn(&Expr)->Expr) -> Result<Curvature, String> {
    let size = names.len();
    if !(1..=4).contains(&size) || metric.len() != size || metric.iter().any(|r| r.len() != size) {
        return Err("Metrik 1–4 boyutlu kare matris olmalı".into());
    }
    for i in 0..size {
        for j in 0..i {
            if !is_zero(&neat(&sub(metric[i][j].clone(), metric[j][i].clone()))) {
                return Err("Metrik simetrik olmalı".into());
            }
        }
    }
    if names.iter().any(String::is_empty) || names.iter().collect::<std::collections::BTreeSet<_>>().len()!=size {
        return Err("Distinct coordinates required".into());
    }
    let det = determinant(metric);
    if is_zero(&neat(&det)) {
        return Err("Metrik tekil".into());
    }
    let inverse: Vec<Vec<Expr>> = (0..size)
        .map(|i| {
            (0..size)
                .map(|j| {
                    let c = if size == 1 { n(1.0) } else { determinant(&minor(metric, j, i)) };
                    neat(&div(if (i + j) % 2 == 0 { c } else { neg(c) }, det.clone()))
                })
                .collect()
        })
        .collect();
    let d = |e: &Expr, k: usize| differentiate(e, &names[k]).map(|e| simplify(&e));
    let mut slopes = vec![vec![vec![n(0.0); size]; size]; size];
    for (k, layer) in slopes.iter_mut().enumerate() {
        for i in 0..size {
            for j in 0..size {
                layer[i][j] = d(&metric[i][j], k)?;
            }
        }
    }
    let mut christoffel = vec![vec![vec![n(0.0); size]; size]; size];
    for i in 0..size {
        for j in 0..size {
            for k in j..size {
                let mut sum = n(0.0);
                for l in (0..size).filter(|&l| !is_zero(&inverse[i][l])) {
                    let inner = sub(add(slopes[j][l][k].clone(), slopes[k][l][j].clone()), slopes[l][j][k].clone());
                    sum = add(sum, mul(inverse[i][l].clone(), inner));
                }
                let value = neat(&div(sum, n(2.0)));
                christoffel[i][j][k] = value.clone();
                christoffel[i][k][j] = value;
            }
        }
    }
    let g = &christoffel;
    let mut riemann = vec![vec![vec![vec![n(0.0); size]; size]; size]; size];
    for i in 0..size {
        for j in 0..size {
            for k in 0..size {
                for l in k + 1..size {
                    // R^i_{jkl} = ∂_k Γ^i_{lj} − ∂_l Γ^i_{kj} + Γ^i_{km}Γ^m_{lj} − Γ^i_{lm}Γ^m_{kj}
                    let mut sum = sub(d(&g[i][l][j], k)?, d(&g[i][k][j], l)?);
                    for m in 0..size {
                        if !is_zero(&g[i][k][m]) && !is_zero(&g[m][l][j]) {
                            sum = add(sum, mul(g[i][k][m].clone(), g[m][l][j].clone()));
                        }
                        if !is_zero(&g[i][l][m]) && !is_zero(&g[m][k][j]) {
                            sum = sub(sum, mul(g[i][l][m].clone(), g[m][k][j].clone()));
                        }
                    }
                    let value = neat(&sum);
                    riemann[i][j][l][k] = neat(&neg(value.clone()));
                    riemann[i][j][k][l] = value;
                }
            }
        }
    }
    let ricci: Vec<Vec<Expr>> = (0..size)
        .map(|j| (0..size).map(|l| neat(&(0..size).fold(n(0.0), |s, i| add(s, riemann[i][j][i][l].clone())))).collect())
        .collect();
    let mut scalar = n(0.0);
    for i in 0..size {
        for j in (0..size).filter(|&j| !is_zero(&inverse[i][j]) && !is_zero(&ricci[i][j])) {
            scalar = add(scalar, mul(inverse[i][j].clone(), ricci[i][j].clone()));
        }
    }
    Ok(Curvature { names: names.to_vec(), inverse, determinant: det, scalar: neat(&scalar), christoffel, riemann, ricci })
}

impl Curvature {
    /// Every nonzero component, one per line.
    pub fn to_latex(&self) -> String {
        let size = self.names.len();
        let mut out = Vec::new();
        for i in 0..size {
            for j in 0..size {
                for k in (j..size).filter(|&k| !is_zero(&self.christoffel[i][j][k])) {
                    let [a, b, c] = [i, j, k].map(|m| &self.names[m]);
                    out.push(format!("\\Gamma^{{{a}}}_{{{b}{c}}} = {}", expr_to_latex(&self.christoffel[i][j][k])));
                }
            }
        }
        let mut curved = false;
        for (i, layer) in self.riemann.iter().enumerate() {
            for (j, plane) in layer.iter().enumerate() {
                for (k, row) in plane.iter().enumerate() {
                    for (l, value) in row.iter().enumerate().skip(k + 1).filter(|(_, e)| !is_zero(e)) {
                        let [a, b, c, d] = [i, j, k, l].map(|m| &self.names[m]);
                        out.push(format!("R^{{{a}}}_{{{b}{c}{d}}} = {}", expr_to_latex(value)));
                        curved = true;
                    }
                }
            }
        }
        if !curved {
            out.push("R^{i}_{jkl} = 0 (düz uzay)".into());
        }
        for i in 0..size {
            for j in (i..size).filter(|&j| !is_zero(&self.ricci[i][j])) {
                out.push(format!("R_{{{}{}}} = {}", self.names[i], self.names[j], expr_to_latex(&self.ricci[i][j])));
            }
        }
        out.push(format!("R = {}", expr_to_latex(&self.scalar)));
        out.join("\n")
    }
}

/// `diag(a, b, …)` or `[[…],[…]]`.
pub fn read_matrix(text: &str) -> Result<Vec<Vec<Expr>>, String> {
    let read = |s: &str| parse(s).map(|e| greek(&e));
    if let Some(body) = text.trim().strip_prefix("diag(").and_then(|t| t.strip_suffix(')')) {
        let d: Vec<Expr> = split_top(body).iter().map(|s| read(s)).collect::<Result<_, _>>()?;
        return Ok((0..d.len()).map(|i| (0..d.len()).map(|j| if i == j { d[i].clone() } else { n(0.0) }).collect()).collect());
    }
    let body = text.trim().strip_prefix('[').and_then(|t| t.strip_suffix(']')).ok_or("Matris [[1,0],[0,1]] veya diag(…) biçiminde olmalı")?;
    split_top(body)
        .iter()
        .map(|row| {
            let row = row.strip_prefix('[').and_then(|t| t.strip_suffix(']')).ok_or("Matris satırları [..] içinde olmalı")?;
            split_top(row).iter().map(|s| read(s)).collect()
        })
        .collect()
}

/// Array with one length per index.
#[derive(Debug, Clone)]
pub struct Tensor {
    pub shape: Vec<usize>,
    pub data: Vec<Expr>,
}

impl Tensor {
    pub fn parse(text: &str) -> Result<Self, String> {
        let text = text.trim();
        let Some(body) = text.strip_prefix('[').and_then(|t| t.strip_suffix(']')) else {
            return Ok(Self { shape: Vec::new(), data: vec![greek(&parse(text)?)] });
        };
        let parts: Vec<Self> = split_top(body).iter().map(|s| Self::parse(s)).collect::<Result<_, _>>()?;
        let first = parts.first().ok_or("Boş dizi")?.shape.clone();
        if parts.iter().any(|p| p.shape != first) {
            return Err("Dizinin satırları eşit uzunlukta olmalı".into());
        }
        let mut shape = vec![parts.len()];
        shape.extend(first);
        Ok(Self { shape, data: parts.into_iter().flat_map(|p| p.data).collect() })
    }
    fn at(&self, index: &[usize]) -> &Expr {
        &self.data[index.iter().zip(&self.shape).fold(0, |k, (i, s)| k * s + i)]
    }
    pub fn to_text(&self) -> String {
        fn write(shape: &[usize], data: &[Expr]) -> String {
            let Some((first, rest)) = shape.split_first() else { return expr_to_latex(&data[0]) };
            let step = data.len() / first;
            format!("[{}]", data.chunks(step).map(|c| write(rest, c)).collect::<Vec<_>>().join(", "))
        }
        write(&self.shape, &self.data)
    }
}

/// Sum over repeated indices: `ij,jk->ik`.
pub fn contract(rule: &str, tensors: &[Tensor]) -> Result<Tensor, String> {
    let (left, right) = rule.split_once("->").ok_or("Kural ij,jk->ik biçiminde olmalı")?;
    let inputs: Vec<Vec<char>> = left.split(',').map(|s| s.trim().chars().collect()).collect();
    let output: Vec<char> = right.trim().chars().collect();
    if inputs.len() != tensors.len() {
        return Err(format!("Kural {} tensör bekliyor, {} verildi", inputs.len(), tensors.len()));
    }
    let mut sizes: BTreeMap<char, usize> = BTreeMap::new();
    for (letters, t) in inputs.iter().zip(tensors) {
        t.validate()?;
        if letters.len() != t.shape.len() {
            return Err("İndis sayısı tensörün mertebesine uymuyor".into());
        }
        for (c, s) in letters.iter().zip(&t.shape) {
            if *sizes.entry(*c).or_insert(*s) != *s {
                return Err(format!("'{c}' indisinin uzunlukları farklı"));
            }
        }
    }
    if output.iter().enumerate().any(|(i, c)| !sizes.contains_key(c) || output[..i].contains(c)) {
        return Err("Çıktı indisleri girdide geçmeli ve tekrarlanmamalı".into());
    }
    let summed: Vec<char> = sizes.keys().copied().filter(|c| !output.contains(c)).collect();
    let order: Vec<char> = output.iter().chain(&summed).copied().collect();
    let lengths: Vec<usize> = order.iter().map(|c| sizes[c]).collect();
    if lengths.iter().try_fold(1usize,|a,b|a.checked_mul(*b)).is_none_or(|v|v>200_000) {
        return Err("Daraltma çok büyük".into());
    }
    let shape: Vec<usize> = output.iter().map(|c| sizes[c]).collect();
    let inner: usize = summed.iter().map(|c| sizes[c]).product();
    let mut data = Vec::new();
    for k in 0..shape.iter().product::<usize>() {
        let mut terms = Vec::with_capacity(inner);
        for s in 0..inner {
            crate::limits::tick();
            let mut code = k * inner + s;
            let mut place = HashMap::new();
            for (c, l) in order.iter().zip(&lengths).rev() {
                place.insert(*c, code % l);
                code /= l;
            }
            let factors = inputs.iter().zip(tensors).map(|(letters, t)| t.at(&letters.iter().map(|c| place[c]).collect::<Vec<_>>()).clone());
            let term = factors.reduce(mul).unwrap_or(n(1.0));
            terms.push(term);
        }
        // Avoid a deeply nested left fold for a long contracted axis.
        while terms.len()>1 {
            terms=terms.chunks(2).map(|c|if c.len()==2{add(c[0].clone(),c[1].clone())}else{c[0].clone()}).collect();
        }
        data.push(simplify(&terms.remove(0)));
    }
    Ok(Tensor { shape, data })
}
