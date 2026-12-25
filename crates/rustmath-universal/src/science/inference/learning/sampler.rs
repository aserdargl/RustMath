use super::*;
#[derive(Clone)]
struct Point {
    x: V,
    p: V,
    g: V,
    log: f64,
}
impl Point {
    fn new(f: &Tape, x: V, p: V) -> Run<Self> {
        let mut grad = f.gradient(x.as_slice(), true)?;
        let log = grad.remove(0);
        let g = V::from_vec(grad);
        require(
            log.is_finite()
                && g.iter()
                    .chain(p.iter())
                    .chain(x.iter())
                    .all(|v| v.is_finite()),
        )?;
        Ok(Self { x, p, g, log })
    }
    fn leap(&self, f: &Tape, h: f64) -> Run<Self> {
        rm::limits::tick();
        let p = &self.p + &self.g * (h * 0.5);
        let mut next = Self::new(f, &self.x + &p * h, p)?;
        next.p += &next.g * (h * 0.5);
        Ok(next)
    }
    fn joint(&self) -> Run<f64> {
        finite(self.log - self.p.norm_squared() * 0.5)
    }
}
struct Tree {
    left: Point,
    right: Point,
    pick: Point,
    count: usize,
    keep: bool,
}
impl Tree {
    fn forward(&self) -> bool {
        let delta = &self.right.x - &self.left.x;
        delta.dot(&self.left.p) >= 0. && delta.dot(&self.right.p) >= 0.
    }
    fn extend(&mut self, f: &Tape, depth: usize, h: f64, slice: f64, rng: &mut Noise) -> Run<()> {
        if depth == 0 {
            let next = if h > 0. { &self.right } else { &self.left }.leap(f, h)?;
            let joint = next.joint()?;
            require(joint > slice - 1000.)?;
            if joint >= slice {
                self.count += 1;
                if rng.uniform() < 1. / self.count as f64 {
                    self.pick = next.clone()
                }
            }
            if h > 0. {
                self.right = next
            } else {
                self.left = next
            }
            return Ok(());
        }
        self.extend(f, depth - 1, h, slice, rng)?;
        if self.keep {
            let start = if h > 0. { &self.right } else { &self.left };
            let mut other = Tree::start(start, 0);
            other.extend(f, depth - 1, h, slice, rng)?;
            self.merge(other, h, rng, false);
        }
        Ok(())
    }
    fn start(p: &Point, count: usize) -> Self {
        Self {
            left: p.clone(),
            right: p.clone(),
            pick: p.clone(),
            count,
            keep: true,
        }
    }
    fn merge(&mut self, t: Self, h: f64, rng: &mut Noise, outer: bool) {
        if h > 0. {
            self.right = t.right
        } else {
            self.left = t.left
        }
        let denom = if outer {
            self.count
        } else {
            self.count + t.count
        };
        if t.keep && t.count > 0 && rng.uniform() < t.count as f64 / denom as f64 {
            self.pick = t.pick
        }
        self.count += t.count;
        self.keep = t.keep && self.forward()
    }
}
pub(super) fn sample(op: &str, args: &[&str]) -> Run<Table> {
    let &[log, start, eps, steps, warm, draws, seed] = args else {
        return Err(syntax());
    };
    let (vars, b) = numerics::tape::bounds(start)?;
    require(b.iter().all(|v| v.lo == v.hi))?;
    let f = Tape::new(log, &vars)?;
    let mut rng = noise(seed)?;
    let nuts = op == "nuts";
    let n = nat(steps, 1, if nuts { 10 } else { 256 })?;
    let (warm, draws, h) = (nat(warm, 0, 10000)?, nat(draws, 1, 10000)?, num(eps)?);
    require(h > 0. && (warm + draws) * (if nuts { 1 << n } else { n }) <= 500000)?;
    let mut x = V::from_iterator(b.len(), b.iter().map(|v| v.lo));
    let mut out = vec![];
    let mut moves = 0;
    for k in 0..warm + draws {
        let p = V::from_fn(x.len(), |_, _| rng.normal());
        let mut point = Point::new(&f, x.clone(), p)?;
        let slice = point.joint()? + rng.uniform().ln();
        let proposed = if nuts {
            let mut tree = Tree::start(&point, 1);
            for depth in 0..n {
                let step = if rng.uniform() < 0.5 { h } else { -h };
                let mut branch = Tree::start(if step > 0. { &tree.right } else { &tree.left }, 0);
                branch.extend(&f, depth, step, slice, &mut rng)?;
                tree.merge(branch, step, &mut rng, true);
                if !tree.keep {
                    break;
                }
            }
            tree.pick.x
        } else {
            for _ in 0..n {
                point = point.leap(&f, h)?
            }
            if point.joint()? >= slice {
                point.x
            } else {
                x.clone()
            }
        };
        if k >= warm {
            moves += usize::from(proposed != x);
            out.push(proposed.as_slice().to_vec())
        }
        x = proposed;
    }
    if moves == 0 {
        return Err(failed());
    }
    Ok(out)
}
