//! Stateless worksheet tools shared by both Qt hosts.
use crate::{from_c_str, to_c_str};
use rustmath_core::{Expr, mathlist_to_expr, parse_auto};
use rustmath_engineering::{
    differential::Geometry,
    geometry, graph,
    programming::{self, ComparisonOp, Domain, OptimizationDirection},
    sparse::Csr,
    tensor::{self, IxDyn, Tensor},
};
use serde_json::{Value, json};
use std::os::raw::c_char;

fn catalog() -> Value {
    let sparse = json!([
        "Elemanlar · satır sütun değer (1’den başlar)",
        "1 1 4; 1 2 1; 2 1 1; 2 2 3"
    ]);
    let a = json!(["A · satırları ; ile ayırın", "1 2; 3 4"]);
    let graph = json!([
        "Kenarlar · başlangıç bitiş ağırlık",
        "1 2 1; 2 3 2; 1 3 6; 3 4 1"
    ]);
    let n = json!(["Düğüm sayısı · 1’den başlar", "4"]);
    let coords = json!(["Koordinatlar", "t p"]);
    let metric = json!(["Metrik · satırları ; ile ayırın", "1 0; 0 sin(t)^2"]);
    let point = json!(["Nokta", "0.8 0"]);
    json!([
        [
            "Seyrek matris",
            [
                [
                    "cg",
                    "Doğrusal sistem · Ax = b",
                    [
                        sparse,
                        ["b · simetrik pozitif tanımlı A", "6 7"],
                        ["Tolerans", "1e-10"]
                    ]
                ],
                [
                    "matvec",
                    "Matris × vektör",
                    [sparse, ["Satır sayısı", "2"], ["Vektör", "1 2"]]
                ]
            ]
        ],
        [
            "Tensör hesabı",
            [
                [
                    "contract",
                    "Daraltma · A × B",
                    [
                        a,
                        ["B", "5 6; 7 8"],
                        ["Eksen çiftleri · A B (1’den başlar)", "2 1"]
                    ]
                ],
                [
                    "outer",
                    "Dış çarpım",
                    [["Vektör a", "1 2"], ["Vektör b", "3 4 5"]]
                ],
                [
                    "trace",
                    "Tensör izi",
                    [
                        ["Boyutlar", "2 2 2"],
                        ["Değerler · son indis en hızlı değişir", "1 2 3 4 5 6 7 8"],
                        ["İki eksen · 1’den başlar", "1 2"]
                    ]
                ],
                [
                    "transform",
                    "İndis dönüşümü",
                    [
                        a,
                        ["Dönüşüm matrisi", "0 -1; 1 0"],
                        ["Eksen · 1’den başlar", "1"]
                    ]
                ]
            ]
        ],
        [
            "Optimizasyon",
            [[
                "lp",
                "Doğrusal programlama · LP / MILP",
                [
                    ["Amaç", "En büyük", ["En büyük", "En küçük"]],
                    ["Amaç katsayıları", "3 4"],
                    ["Her değişken için R alt üst, Z alt üst veya B", "Z 0 5; B"],
                    ["Kısıtlar · katsayılar, ilişki ve sınır", "2 3 <= 5"]
                ]
            ]]
        ],
        [
            "Hesaplamalı geometri",
            [
                [
                    "mesh",
                    "Delaunay ve dışbükey zarf · 2B",
                    [["Noktalar · x y", "0 0; 2 0; 2 2; 0 2; 1 1"]]
                ],
                [
                    "solid",
                    "Dışbükey zarf · 3B",
                    [["Noktalar · x y z", "0 0 0; 1 0 0; 0 1 0; 0 0 1"]]
                ]
            ]
        ],
        [
            "Graf teorisi",
            [
                [
                    "path",
                    "En kısa yol",
                    [n, graph, ["Başlangıç ve hedef", "1 4"]]
                ],
                ["network", "Bileşenler, renklendirme ve eşleme", [n, graph]],
                ["forest", "Minimum yayılım ormanı", [n, graph]],
                ["lap", "Graf Laplasyeni", [n, graph]],
                [
                    "flow",
                    "Maksimum akış",
                    [
                        n,
                        [
                            "Yönlü kenarlar · kaynak hedef kapasite",
                            "1 2 3; 1 3 2; 2 4 2; 3 4 4; 2 3 1"
                        ],
                        ["Kaynak ve hedef", "1 4"]
                    ]
                ]
            ]
        ],
        [
            "Diferansiyel geometri",
            [
                ["curvature", "Eğrilik ve bağlantı", [coords, metric, point]],
                [
                    "gradient",
                    "Gradyan ve Laplace–Beltrami",
                    [coords, metric, point, ["Skaler alan", "cos(t)"]]
                ],
                [
                    "vector",
                    "Kovaryant türev ve diverjans",
                    [
                        coords,
                        metric,
                        point,
                        ["Vektör alanı · bileşenleri ; ile ayırın", "t; 0"]
                    ]
                ]
            ]
        ]
    ])
}
type Res<T> = Result<T, String>;
fn rows(s: &str) -> impl Iterator<Item = &str> {
    s.split([';', '\n'])
        .map(str::trim)
        .filter(|r| !r.is_empty())
}
fn number(s: &str) -> Res<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| format!("Geçersiz sayı: {s}"))
}
fn numbers(s: &str) -> Res<Vec<f64>> {
    let v = s.split_whitespace().map(number).collect::<Res<Vec<_>>>()?;
    if v.is_empty() {
        return Err("Sayı girin.".into());
    }
    Ok(v)
}
fn size(s: &str) -> Res<usize> {
    s.trim()
        .parse()
        .ok()
        .filter(|i| (1..=10000).contains(i))
        .ok_or("1 ile 10000 arasında pozitif tamsayı girin.".into())
}
fn columns<const N: usize>(s: &str) -> Res<[&str; N]> {
    s.split_whitespace()
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| format!("Her satırda {N} değer olmalı."))
}
fn pair(s: &str) -> Res<(usize, usize)> {
    let [i, j] = columns(s)?;
    Ok((size(i)? - 1, size(j)? - 1))
}
fn triples(s: &str) -> Res<Vec<(usize, usize, f64)>> {
    rows(s)
        .map(|r| {
            let [i, j, w] = columns(r)?;
            Ok((size(i)? - 1, size(j)? - 1, number(w)?))
        })
        .collect()
}
fn matrix(s: &str) -> Res<rustmath_core::Matrix> {
    rustmath_core::Matrix::new(rows(s).map(numbers).collect::<Res<_>>()?)
}
fn expression(s: &str) -> Res<Expr> {
    if s.is_empty() || s.len() > 128 {
        return Err("Alan ifadesi 1–128 bayt olmalı.".into());
    }
    mathlist_to_expr(&parse_auto(s))
}
fn solve_model(fields: &[String]) -> Res<programming::Assignment> {
    let c = numbers(&fields[1])?;
    let domains = rows(&fields[2])
        .map(
            |r| match r.split_whitespace().collect::<Vec<_>>().as_slice() {
                ["B"] => Ok(Domain::Binary),
                ["Z", lo, hi] => Ok(Domain::Integer(
                    lo.parse().map_err(|_| "Alt sınır tamsayı olmalı.")?,
                    hi.parse().map_err(|_| "Üst sınır tamsayı olmalı.")?,
                )),
                ["R", lo, hi] => Ok(Domain::Continuous(
                    lo.parse().map_err(|_| "Alt sınır geçersiz.")?,
                    hi.parse().map_err(|_| "Üst sınır geçersiz.")?,
                )),
                _ => Err("Değişken örnekleri: R 0 inf; Z 0 5; B"),
            },
        )
        .collect::<Result<Vec<_>, &str>>()?;
    let mut data = Vec::new();
    let mut constraints = Vec::new();
    for (i, r) in rows(&fields[3]).enumerate() {
        let mut parts = r.split_whitespace().collect::<Vec<_>>();
        if parts.len() != c.len() + 2 {
            return Err(
                "Her kısıtta katsayıları ve <=, = veya >= işaretini boşlukla ayırın.".into(),
            );
        }
        let rhs = number(parts.pop().unwrap())?;
        let sign = match parts.pop().unwrap() {
            "<=" | "≤" => ComparisonOp::Le,
            ">=" | "≥" => ComparisonOp::Ge,
            "=" => ComparisonOp::Eq,
            _ => return Err("İlişki <=, = veya >= olmalı.".into()),
        };
        constraints.push((sign, rhs));
        for (j, v) in parts.iter().enumerate() {
            data.push((i, j, number(v)?))
        }
    }
    let dir = if fields[0] == "En büyük" {
        OptimizationDirection::Maximize
    } else {
        OptimizationDirection::Minimize
    };
    programming::solve(
        dir,
        &c,
        &domains,
        &Csr::assemble(constraints.len(), c.len(), data)?,
        &constraints,
    )
    .map_err(|e| match e {
        programming::Error::Infeasible => "Kısıtları sağlayan çözüm yok.".into(),
        programming::Error::Unbounded => "Amaç fonksiyonu sınırsız.".into(),
        _ => e.to_string(),
    })
}

// Each selectable result has a human-readable preview and an editable worksheet expression.
#[derive(Default)]
struct Results(Vec<Value>);
impl Results {
    fn grid(&mut self, name: &str, values: impl IntoIterator<Item = f64>, width: usize) -> Res<()> {
        let vals = values
            .into_iter()
            .map(|x| {
                if x.is_finite() {
                    Ok(x.to_string())
                } else {
                    Err("Sonuç sonlu değil.")
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        if vals.is_empty() {
            return Ok(());
        }
        let rows = vals
            .chunks(width)
            .map(|r| r.join("  "))
            .collect::<Vec<_>>()
            .join("\n");
        let latex = if vals.len() == 1 {
            vals[0].clone()
        } else if vals.len() <= 256 {
            format!(
                "\\begin{{bmatrix}}{}\\end{{bmatrix}}",
                vals.chunks(width)
                    .map(|r| r.join(" & "))
                    .collect::<Vec<_>>()
                    .join(" \\\\ ")
            )
        } else {
            String::new()
        };
        self.0.push(json!({"name":name,"text":rows,"latex":latex}));
        Ok(())
    }
    fn scalar(&mut self, name: &str, v: f64) -> Res<()> {
        self.grid(name, [v], 1)
    }
    fn indices(
        &mut self,
        name: &str,
        it: impl IntoIterator<Item = usize>,
        width: usize,
    ) -> Res<()> {
        self.grid(name, it.into_iter().map(|i| (i + 1) as f64), width)
    }
    fn tensor(&mut self, name: &str, t: &Tensor) -> Res<()> {
        let w = t.shape().last().copied().unwrap_or(1);
        if t.ndim() > 2 {
            self.grid(
                &format!("{name} {:?} · düzleştirilmiş", t.shape()),
                t.iter().copied(),
                w,
            )
        } else {
            self.grid(name, t.iter().copied(), w)
        }
    }
}

fn calculate(id: &str, f: &[String]) -> Res<Results> {
    let spec = catalog();
    let fields = spec
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|g| g[1].as_array().unwrap())
        .find(|op| op[0] == id)
        .ok_or("Bilinmeyen işlem.")?[2]
        .as_array()
        .unwrap();
    if f.len() != fields.len()
        || f.iter()
            .any(|s| s.trim().is_empty() || rows(s).next().is_none() || s.len() > 32768)
    {
        return Err("Tüm alanları doldurun. Alan başına en fazla 32 KiB veri girin.".into());
    }
    let mut out = Results::default();
    let a = &f[0];
    match id {
        "cg" => {
            let b = numbers(&f[1])?;
            let m = Csr::assemble(b.len(), b.len(), triples(a)?)?;
            let solution = m.solve_cg(&b, number(&f[2])?, b.len() * 2)?;
            out.grid("Çözüm · x", solution.x, 1)?;
            out.scalar("Artık normu", solution.residual_norm)?;
            out.scalar("İterasyon", solution.iterations as f64)?;
        }
        "matvec" => {
            let x = numbers(&f[2])?;
            out.grid(
                "A × x",
                Csr::assemble(size(&f[1])?, x.len(), triples(a)?)?.apply(&x)?,
                1,
            )?;
        }
        "outer" | "contract" => {
            let vector = |s: &str| -> Res<Tensor> {
                let v = numbers(s)?;
                Tensor::from_shape_vec(IxDyn(&[v.len()]), v).map_err(|e| e.to_string())
            };
            let (left, right, pairs) = if id == "outer" {
                (vector(a)?, vector(&f[1])?, vec![])
            } else {
                (
                    tensor::from_matrix(&matrix(a)?)?,
                    tensor::from_matrix(&matrix(&f[1])?)?,
                    rows(&f[2]).map(pair).collect::<Res<Vec<_>>>()?,
                )
            };
            if left.len() * right.len() > 1_000_000 {
                return Err("Bu işlem için daha küçük tensörler girin.".into());
            }
            out.tensor("Çarpım", &tensor::contract(&left, &right, &pairs)?)?;
        }
        "trace" => {
            let shape = a.split_whitespace().map(size).collect::<Res<Vec<_>>>()?;
            if shape.len() > 8 {
                return Err("En fazla 8 eksen girin.".into());
            }
            let t = Tensor::from_shape_vec(IxDyn(&shape), numbers(&f[1])?)
                .map_err(|_| "Değer sayısı boyutlarla uyuşmuyor.")?;
            let (i, j) = pair(&f[2])?;
            out.tensor("İz", &tensor::trace(&t, i, j)?)?;
        }
        "transform" => {
            let t = tensor::from_matrix(&matrix(a)?)?;
            let map = matrix(&f[1])?;
            if t.len() * map.rows > 1_000_000 {
                return Err("Daha küçük matrisler girin.".into());
            }
            out.tensor(
                "Dönüşüm",
                &tensor::transform_axis(&t, size(&f[2])? - 1, &map)?,
            )?;
        }
        "lp" => {
            let result = solve_model(f)?;
            out.scalar(
                match result.status {
                    programming::SolutionStatus::Optimal => "En iyi amaç değeri",
                    _ => "Uygun amaç değeri",
                },
                result.objective,
            )?;
            out.grid("Değişkenler", result.values, 1)?;
        }
        "mesh" => {
            let pts = rows(a)
                .map(|r| {
                    let [x, y] = columns(r)?;
                    Ok([number(x)?, number(y)?])
                })
                .collect::<Res<Vec<_>>>()?;
            let m = geometry::delaunay(&pts)?;
            out.scalar("Alan", m.area)?;
            out.indices("Sınır noktaları", m.hull, 1)?;
            out.indices("Üçgenler", m.triangles.into_iter().flatten(), 3)?;
        }
        "solid" => {
            let pts = rows(a)
                .map(|r| {
                    let [x, y, z] = columns(r)?;
                    Ok([number(x)?, number(y)?, number(z)?])
                })
                .collect::<Res<Vec<_>>>()?;
            let m = geometry::convex_hull_3d(&pts)?;
            out.scalar("Hacim", m.volume)?;
            out.scalar("Yüzey alanı", m.area)?;
            out.grid("Köşeler", m.vertices.into_iter().flatten(), 3)?;
            out.indices(
                "Yüzler · zarf köşe numaraları",
                m.faces.into_iter().flatten().map(|v| v as usize),
                3,
            )?;
        }
        "flow" => {
            let arcs = rows(&f[1])
                .map(|r| {
                    let [i, j, w] = columns(r)?;
                    Ok((
                        size(i)? - 1,
                        size(j)? - 1,
                        w.parse::<u32>()
                            .map_err(|_| "Kapasite negatif olmayan tamsayı olmalı.")?
                            as u64,
                    ))
                })
                .collect::<Res<Vec<_>>>()?;
            let (s, t) = pair(&f[2])?;
            let (total, flows) = graph::max_flow(size(a)?, &arcs, s, t)?;
            out.scalar("Maksimum akış", total as f64)?;
            out.grid("Kenar akışları", flows.into_iter().map(|v| v as f64), 1)?;
        }
        "path" | "network" | "forest" | "lap" => {
            let n = size(a)?;
            let g = graph::Network::new(n, &triples(&f[1])?)?;
            match id {
                "path" => {
                    let (s, t) = pair(&f[2])?;
                    let (cost, path) = g
                        .shortest_path(s, t)?
                        .ok_or("Bu düğümler arasında yol yok.")?;
                    out.scalar("Uzaklık", cost)?;
                    out.indices("Yol", path, 1)?;
                }
                "network" => {
                    out.scalar("Bağlı bileşen sayısı", g.components() as f64)?;
                    out.indices("Düğüm renkleri", g.coloring(), 1)?;
                    out.indices(
                        "Maksimum eşleme",
                        g.matching().into_iter().flat_map(|(i, j)| [i, j]),
                        2,
                    )?;
                }
                "forest" => {
                    let forest = g.spanning_forest();
                    out.scalar("Toplam ağırlık", forest.iter().map(|e| e.2).sum())?;
                    out.grid(
                        "Kenarlar",
                        forest
                            .into_iter()
                            .flat_map(|(i, j, w)| [(i + 1) as f64, (j + 1) as f64, w]),
                        3,
                    )?;
                }
                _ => {
                    let l = g.laplacian()?;
                    out.grid(
                        "L · satır sütun değer",
                        l.storage()
                            .iter()
                            .flat_map(|(&v, (i, j))| [(i + 1) as f64, (j + 1) as f64, v]),
                        3,
                    )?;
                }
            }
        }
        "curvature" | "gradient" | "vector" => {
            let coords = a.split_whitespace().collect::<Vec<_>>();
            if coords.len() > 6 {
                return Err("En fazla 6 koordinat girin.".into());
            }
            let metric = rows(&f[1])
                .map(|r| {
                    r.split_whitespace()
                        .map(expression)
                        .collect::<Res<Vec<_>>>()
                })
                .collect::<Res<Vec<_>>>()?;
            let geo = Geometry::at(&coords, &metric, &numbers(&f[2])?)?;
            match id {
                "gradient" => {
                    let expr = expression(&f[3])?;
                    out.grid("Gradyan", geo.gradient(&expr)?, 1)?;
                    out.scalar("Laplace–Beltrami", geo.laplacian(&expr)?)?;
                }
                "vector" => {
                    let v = rows(&f[3]).map(expression).collect::<Res<Vec<_>>>()?;
                    let cov = geo.covariant_derivative(&v)?;
                    out.scalar("Diverjans", cov.trace().ok_or("Kare matris gerekli.")?)?;
                    out.grid(
                        "Kovaryant türev",
                        cov.data.into_iter().flatten(),
                        coords.len(),
                    )?;
                }
                _ => {
                    out.scalar("Skaler eğrilik", geo.scalar)?;
                    out.tensor("Ricci", &geo.ricci)?;
                    out.tensor("Christoffel", &geo.christoffel)?;
                    out.tensor("Riemann", &geo.riemann)?;
                }
            }
        }
        _ => return Err("Bilinmeyen işlem.".into()),
    }
    Ok(out)
}

/// # Safety
/// Pass null for the catalog or a NUL-terminated UTF-8 JSON pair [id, fields].
/// The caller releases the returned JSON via rm_free_str.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_engineering(request: *const c_char) -> *mut c_char {
    let response = std::panic::catch_unwind(|| -> Res<Value> {
        if request.is_null() {
            return Ok(catalog());
        }
        let (id, fields): (String, Vec<String>) =
            serde_json::from_str(from_c_str(request)).map_err(|_| "Geçersiz istek.")?;
        Ok(json!({"results":calculate(&id,&fields)?.0}))
    })
    .unwrap_or_else(|_| Err("Hesaplama tamamlanamadı.".into()))
    .unwrap_or_else(|e| json!({"error":e}));
    to_c_str(response.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn engineering_examples() {
        let groups = catalog();
        assert_eq!(groups.as_array().unwrap().len(), 6);
        for group in groups.as_array().unwrap() {
            for op in group[1].as_array().unwrap() {
                let id = op[0].as_str().unwrap();
                let fields = op[2]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v[1].as_str().unwrap().to_string())
                    .collect::<Vec<_>>();
                let output = calculate(id, &fields).unwrap_or_else(|e| panic!("{id}: {e}"));
                assert!(!output.0.is_empty());
                for entry in output.0 {
                    let formula = entry["latex"].as_str().unwrap();
                    assert!(!formula.is_empty());
                    assert!(!parse_auto(formula).is_empty());
                }
                assert!(calculate(id, &[]).is_err());
            }
        }
        assert!(calculate("cg", &["0 1 5".into(), "1".into(), "1e-6".into()]).is_err());
        assert!(calculate("path", &["3".into(), "1 2 1".into(), "1 3".into()]).is_err());
    }
}
