use super::*;

pub(super) fn point(x: f64) -> I {
    I { lo: x, hi: x }
}
pub(super) fn checked(x: I) -> Run<I> {
    if !x.lo.is_finite() || !x.hi.is_finite() || x.lo > x.hi {
        return Err(domain());
    }
    Ok(x)
}
pub(crate) fn bounds(s: &str) -> Run<(Vec<String>, Vec<I>)> {
    let mut vars = vec![];
    let mut xs = vec![];
    for spec in s.split(';') {
        let fields = spec.split(':').map(str::trim).collect::<Vec<_>>();
        let (v, l, h) = match fields.as_slice() {
            [v, x] => (*v, *x, *x),
            [v, l, h] => (*v, *l, *h),
            _ => return Err(syntax()),
        };
        if v.chars().count() != 1
            || !v.starts_with(char::is_alphabetic)
            || matches!(v, "i" | "e" | "π")
            || vars.iter().any(|x| x == v)
        {
            return Err(syntax());
        }
        vars.push(v.to_owned());
        xs.push(I::new(num(l)?, num(h)?).ok_or_else(domain)?)
    }
    if xs.len() > 16 {
        return Err(limit());
    }
    Ok((vars, xs))
}
// Outward rounding after every multiplication. A single next_up on powi
// cannot bound an arbitrary chain of multiplications.
fn power(x: I, n: i32) -> Run<I> {
    if n == 0 {
        return Ok(point(1.));
    }
    if n < 0 {
        return checked(point(1.).checked_div(power(x, -n)?).ok_or_else(domain)?);
    }
    if n == 1 {
        return Ok(x);
    }
    let a = power(x, n / 2)?;
    let mut y = checked(a.mul(a))?;
    y.lo = y.lo.max(0.);
    if n % 2 == 1 { checked(y.mul(x)) } else { Ok(y) }
}
#[derive(Clone, Copy)]
enum Op {
    Var(usize),
    Const(f64),
    Neg,
    Add,
    Sub,
    Mul,
    Div,
    Pow(i32),
    Sin,
    Cos,
    Exp,
    Log,
    Sqrt,
}
struct Node(Op, usize, usize);
pub(crate) struct Tape(Vec<Node>, usize);
impl Tape {
    pub(crate) fn new(src: &str, vars: &[String]) -> Run<Self> {
        Self::from_expr(&parse(src)?, vars)
    }
    pub(crate) fn from_expr(expr: &Expr, vars: &[String]) -> Run<Self> {
        let mut t = Self(vec![], vars.len());
        t.build(expr, vars)?;
        Ok(t)
    }
    fn build(&mut self, e: &Expr, vars: &[String]) -> Run<usize> {
        use Expr::*;
        let mut i = 0;
        let mut j = 0;
        let op = match e {
            Num(v) => Op::Const(finite(*v)?),
            Var(v) => Op::Var(vars.iter().position(|x| x == v).ok_or_else(syntax)?),
            Neg(a) => {
                i = self.build(a, vars)?;
                Op::Neg
            }
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
                i = self.build(a, vars)?;
                j = self.build(b, vars)?;
                match e {
                    Add(..) => Op::Add,
                    Sub(..) => Op::Sub,
                    Mul(..) => Op::Mul,
                    _ => Op::Div,
                }
            }
            Pow(a, b) => {
                let n = rm::eval_exact_rational(b, &HashMap::new())
                    .filter(|n| n.den == 1 && (-64..=64).contains(&n.num))
                    .ok_or_else(unsupported)?;
                i = self.build(a, vars)?;
                Op::Pow(n.num as i32)
            }
            Call(f, a) => {
                i = self.build(a, vars)?;
                match f.as_str() {
                    "sin" => Op::Sin,
                    "cos" => Op::Cos,
                    "exp" => Op::Exp,
                    "ln" => Op::Log,
                    "sqrt" => Op::Sqrt,
                    _ => return Err(unsupported()),
                }
            }
            _ => return Err(unsupported()),
        };
        let k = self.0.len();
        self.0.push(Node(op, i, j));
        Ok(k)
    }
    // One interval tangent column, or only the range for axis=None.
    pub(crate) fn interval(&self, x: &[I], axis: Option<usize>) -> Run<(I, I)> {
        use Op::*;
        rm::limits::tick();
        let z = point(0.);
        let mut v = vec![(z, z); self.0.len()];
        for (k, &Node(op, i, j)) in self.0.iter().enumerate() {
            let ((a, da), (b, db)) = (v[i], v[j]);
            // Preserve exact small-integer boundary equalities (e.g. x+y=3).
            let integer =
                |u: I| u.lo == u.hi && u.lo.fract() == 0. && u.lo.abs() < 4503599627370496.;
            let exact = |v: f64| integer(a) && integer(b) && v.abs() < 4503599627370496.;
            let y = checked(match op {
                Add if exact(a.lo + b.lo) => point(a.lo + b.lo),
                Sub if exact(a.lo - b.lo) => point(a.lo - b.lo),
                Mul if exact(a.lo * b.lo) => point(a.lo * b.lo),
                Const(c) => point(c),
                Var(r) => x[r],
                Neg => a.neg(),
                Add => a.add(b),
                Sub => a.sub(b),
                Mul => a.mul(b),
                Div => a.checked_div(b).ok_or_else(domain)?,
                Pow(n) => power(a, n)?,
                Sqrt if a.lo >= 0. => a.sqrt().ok_or_else(domain)?,
                Sqrt => return Err(domain()),
                _ => return Err(unsupported()),
            })?;
            let d = if let Some(col) = axis {
                checked(match op {
                    Const(_) => z,
                    Var(r) => point(if r == col { 1. } else { 0. }),
                    Neg => da.neg(),
                    Add => da.add(db),
                    Sub => da.sub(db),
                    Mul => checked(da.mul(b))?.add(checked(a.mul(db))?),
                    Div => checked(da.sub(checked(y.mul(db))?))?
                        .checked_div(b)
                        .ok_or_else(domain)?,
                    Pow(0) => z,
                    Pow(n) => checked(power(a, n - 1)?.mul(point(n as f64)))?.mul(da),
                    Sqrt => da
                        .checked_div(checked(point(2.).mul(y))?)
                        .ok_or_else(domain)?,
                    _ => return Err(unsupported()),
                })?
            } else {
                z
            };
            v[k] = (y, d);
        }
        Ok(*v.last().ok_or_else(syntax)?)
    }
    pub(crate) fn value(&self, x: &[f64]) -> Run<f64> {
        Ok(self.pass(x, false)?.0)
    }
    fn pass(&self, x: &[f64], diff: bool) -> Run<(f64, Vec<(f64, f64)>)> {
        use Op::*;
        rm::limits::tick();
        let mut v = vec![0.; self.0.len()];
        let mut slopes = vec![];
        for (k, &Node(op, i, j)) in self.0.iter().enumerate() {
            let (a, b) = (v[i], v[j]);
            let y = finite(match op {
                Var(r) => x[r],
                Const(c) => c,
                Neg => -a,
                Add => a + b,
                Sub => a - b,
                Mul => a * b,
                Div => a / b,
                Pow(n) => a.powi(n),
                Sin => a.sin(),
                Cos => a.cos(),
                Exp => a.exp(),
                Log => a.ln(),
                Sqrt => a.sqrt(),
            })?;
            v[k] = y;
            if diff {
                let (l, r) = match op {
                    Var(_) | Const(_) | Pow(0) => (0., 0.),
                    Neg => (-1., 0.),
                    Add => (1., 1.),
                    Sub => (1., -1.),
                    Mul => (b, a),
                    Div => (1. / b, -y / b),
                    Pow(n) => (n as f64 * a.powi(n - 1), 0.),
                    Sin => (a.cos(), 0.),
                    Cos => (-a.sin(), 0.),
                    Exp => (y, 0.),
                    Log => (1. / a, 0.),
                    Sqrt => (0.5 / y, 0.),
                };
                slopes.push((finite(l)?, finite(r)?));
            }
        }
        Ok((*v.last().ok_or_else(syntax)?, slopes))
    }
    pub(crate) fn gradient(&self, x: &[f64], reverse: bool) -> Run<Vec<f64>> {
        let (y, s) = self.pass(x, true)?;
        let mut result = vec![y];
        result.resize(self.1 + 1, 0.);
        let mut d = vec![0.; s.len()];
        let end = d.len() - 1;
        if reverse {
            d[end] = 1.;
            for (k, &Node(op, i, j)) in self.0.iter().enumerate().rev() {
                let v = d[k];
                if let Op::Var(r) = op {
                    result[1 + r] += v
                }
                d[i] += v * s[k].0;
                d[j] += v * s[k].1;
            }
        } else {
            for r in 0..self.1 {
                for (k, &Node(op, i, j)) in self.0.iter().enumerate() {
                    d[k] = match op {
                        Op::Var(p) => {
                            if p == r {
                                1.
                            } else {
                                0.
                            }
                        }
                        Op::Const(_) => 0.,
                        _ => d[i] * s[k].0 + d[j] * s[k].1,
                    };
                }
                result[1 + r] = d[end];
            }
        }
        Ok(result)
    }
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[src, spec] = args else {
        return Err(syntax());
    };
    let (vars, b) = bounds(spec)?;
    let f = Tape::new(src, &vars)?;
    a.variables = vars;
    if op == "bounds" {
        let (y, _) = f.interval(&b, None)?;
        let m = y.midpoint();
        let error = (m - y.lo).max(y.hi - m).next_up();
        rows(
            a,
            vec![vec![y.lo, y.hi, m, error]],
            "Dışa yuvarlanmış alt ve üst sınır, merkez ve mutlak hata",
        )?;
        a.value = Some(m);
        a.estimated_error = Some(error);
        a.evidence = Evidence::Certified;
    } else {
        if b.iter().any(|v| v.lo != v.hi) {
            return Err(syntax());
        }
        let x = b.iter().map(|v| v.lo).collect::<Vec<_>>();
        rows(a, vec![f.gradient(&x, op == "reverse")?], op)?;
    }
    Ok(())
}
