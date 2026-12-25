use super::*;
use numerics::tape::Tape;
use rm::fields::{self, Form, Tensor};
fn syntax() -> Fault {
    fail(Reason::Syntax, "Invalid tensor arguments")
}
fn invalid(s: String) -> Fault {
    fail(Reason::Domain, s)
}
fn integer(s: &str) -> Run<usize> {
    s.parse().map_err(|_| syntax())
}
fn number(s: &str) -> Run<f64> {
    rm::eval(&parse(s)?, &HashMap::new())
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(syntax)
}
fn coords(s: &str) -> Run<Vec<String>> {
    let v = s
        .split(';')
        .map(|s| s.trim().to_string())
        .collect::<Vec<_>>();
    if v.len() > 10
        || v.iter().any(|x| {
            x.chars().count() != 1
                || !x.starts_with(char::is_alphabetic)
                || matches!(x.as_str(), "e" | "i" | "π")
        })
        || v.iter().collect::<BTreeSet<_>>().len() != v.len()
    {
        return Err(syntax());
    }
    Ok(v)
}
fn tensor(s: &str) -> Run<Tensor> {
    let t = Tensor::parse(s).map_err(invalid)?;
    t.validate().map_err(invalid)?;
    for e in &t.data {
        plan::check_power_budget(e)?;
    }
    Ok(t)
}
fn emit(a: &mut Answer, t: Tensor) -> Run {
    t.validate().map_err(invalid)?;
    a.step(format!("shape {:?}", t.shape));
    a.components = t
        .data
        .chunks(t.shape.last().copied().unwrap_or(1))
        .map(|r| r.iter().map(tex).collect())
        .collect();
    a.success(t.to_text(), Evidence::Symbolic);
    Ok(())
}
fn point(s: &str) -> Run<[f64; 3]> {
    s.split(';')
        .map(number)
        .collect::<Run<Vec<_>>>()?
        .try_into()
        .map_err(|_| syntax())
}
fn basis(chart: &str, [r, t, p]: [f64; 3]) -> Run<[[f64; 3]; 3]> {
    let (s, c) = t.sin_cos();
    let (u, v) = p.sin_cos();
    match chart {
        "cart" => Ok([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]),
        "cyl" if r > 0. => Ok([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]]),
        "sphere" if r > 0. && t > 0. && t < std::f64::consts::PI => {
            Ok([[s * v, s * u, c], [c * v, c * u, -s], [-u, v, 0.]])
        }
        _ => Err(invalid("Singular coordinate frame".into())),
    }
}
fn convert(from: &str, to: &str, input: &str, vector: Option<&str>, a: &mut Answer) -> Run {
    let start = point(input)?;
    let [r, t, p] = start;
    let [x, y, z] = match from {
        "cart" => start,
        "cyl" if r >= 0. => [r * t.cos(), r * t.sin(), p],
        "sphere" if r >= 0. && (0.0..=std::f64::consts::PI).contains(&t) => {
            [r * t.sin() * p.cos(), r * t.sin() * p.sin(), r * t.cos()]
        }
        _ => return Err(syntax()),
    };
    let rho = x.hypot(y);
    let phi = y.atan2(x);
    let finish = match to {
        "cart" => [x, y, z],
        "cyl" => [rho, phi, z],
        "sphere" => [rho.hypot(z), rho.atan2(z), phi],
        _ => return Err(syntax()),
    };
    let mut data = vec![finish.to_vec()];
    if let Some(v) = vector {
        let v = point(v)?;
        let source = basis(from, start)?;
        let dest = basis(to, finish)?;
        let xyz: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| source[j][i] * v[j]).sum());
        data.push(
            dest.iter()
                .map(|axis| axis.iter().zip(xyz).map(|(c, x)| c * x).sum())
                .collect(),
        );
    }
    numerics::rows(a, data, "Position and orthonormal vector components")
}
fn metric(op: &str, names: &str, s: &str, rest: &[&str], a: &mut Answer) -> Run {
    let names = coords(names)?;
    let d = names.len();
    let g = fields::read_matrix(s).map_err(invalid)?;
    for x in g.iter().flatten() {
        plan::check_power_budget(x)?;
    }
    let geom = fields::geometry(&names, &g).map_err(invalid)?;
    a.variables = names;
    a.condition(format!("{} ≠ 0", tex(&geom.determinant)));
    let result = match (op, rest) {
        ("metric", []) => Tensor {
            shape: vec![d, d],
            data: g.into_iter().flatten().collect(),
        },
        ("inverse", []) => Tensor {
            shape: vec![d, d],
            data: geom.inverse.into_iter().flatten().collect(),
        },
        ("christoffel", []) => Tensor {
            shape: vec![d; 3],
            data: geom.christoffel.into_iter().flatten().flatten().collect(),
        },
        ("riemann", []) => Tensor {
            shape: vec![d; 4],
            data: geom
                .riemann
                .into_iter()
                .flatten()
                .flatten()
                .flatten()
                .collect(),
        },
        ("ricci", []) => Tensor {
            shape: vec![d, d],
            data: geom.ricci.into_iter().flatten().collect(),
        },
        ("scalar", []) => Tensor {
            shape: vec![],
            data: vec![geom.scalar],
        },
        ("einstein", []) => geom.einstein(&g).map_err(invalid)?,
        ("cov" | "contra", [flags, s]) => {
            let t = tensor(s)?;
            let upper = if *flags == "scalar" {
                vec![]
            } else {
                flags
                    .chars()
                    .map(|c| match c {
                        'u' => Ok(true),
                        'd' => Ok(false),
                        _ => Err(syntax()),
                    })
                    .collect::<Run<Vec<_>>>()?
            };
            if op == "cov" {
                geom.covariant(&t, &upper)
            } else {
                geom.contravariant(&t, &upper)
            }
            .map_err(invalid)?
        }
        ("raise" | "lower", [axis, s]) => tensor(s)?
            .transform(
                integer(axis)?,
                if op == "raise" { &geom.inverse } else { &g },
            )
            .map_err(invalid)?,
        _ => return Err(syntax()),
    };
    emit(a, result)
}
fn form(dim: usize, k: &str, s: &str) -> Run<Form> {
    Form::new(dim, integer(k)?, tensor(s)?.data).map_err(invalid)
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let t = match args.as_slice() {
        ["outer", x, y] => tensor(x)?.outer(&tensor(y)?).map_err(invalid)?,
        ["permute", x, p] => tensor(x)?
            .permute(&p.split(';').map(integer).collect::<Run<Vec<_>>>()?)
            .map_err(invalid)?,
        ["einsum", pattern, inputs @ ..] if !inputs.is_empty() && inputs.len() <= 16 => {
            let ts = inputs.iter().map(|s| tensor(s)).collect::<Run<Vec<_>>>()?;
            fields::contract(&pattern.replace(';', ","), &ts).map_err(invalid)?
        }
        ["coords", from, to, s, v @ ..] if v.len() <= 1 => {
            return convert(from, to, s, v.first().copied(), a);
        }
        [
            op @ ("metric" | "inverse" | "christoffel" | "riemann" | "ricci" | "scalar"
            | "einstein" | "cov" | "contra" | "raise" | "lower"),
            vars,
            s,
            rest @ ..,
        ] => return metric(op, vars, s, rest, a),
        ["wedge", vars, p, x, r, y] => {
            let dim = coords(vars)?.len();
            let data = form(dim, p, x)?
                .wedge(&form(dim, r, y)?)
                .map_err(invalid)?
                .coefficients();
            if data.is_empty() {
                a.success("0".into(), Evidence::Exact);
                return Ok(());
            }
            Tensor {
                shape: vec![data.len()],
                data,
            }
        }
        ["exterior", vars, k, x] => {
            let vars = coords(vars)?;
            let data = form(vars.len(), k, x)?
                .exterior_derivative(&vars)
                .map_err(invalid)?
                .coefficients();
            if data.is_empty() {
                a.success("0".into(), Evidence::Exact);
                return Ok(());
            }
            Tensor {
                shape: vec![data.len()],
                data,
            }
        }
        ["simplify", x] => tensor(x)?.simplify_components().map_err(invalid)?,
        ["partial", vars, x] => tensor(x)?.partials(&coords(vars)?).map_err(invalid)?,
        ["ad", names, point, s] => {
            let vars = coords(names)?;
            let x = point.split(';').map(number).collect::<Run<Vec<_>>>()?;
            if vars.len() != x.len() {
                return Err(syntax());
            }
            let t = tensor(s)?;
            let mut data = vec![];
            for e in t.data {
                let tape = Tape::from_expr(&e, &vars)?;
                data.push(tape.gradient(&x, true)?)
            }
            a.variables = vars;
            return numerics::rows(a, data, "Reverse AD: value and derivatives per component");
        }
        _ => return Err(syntax()),
    };
    emit(a, t)
}
