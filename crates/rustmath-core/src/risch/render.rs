//! Real projection of Q(i) tower elements, without calling the heuristic CAS
//! simplifier (in particular, large exact coefficients stay exact).
use super::*;

pub(super) fn num(n: i64) -> Expr {
    Expr::Num(n as f64)
}
pub(super) fn call(name: &str, a: Expr) -> Expr {
    Expr::Call(name.into(), Box::new(a))
}
pub(super) fn log_abs(a: Expr) -> Expr {
    call("ln", Expr::Abs(Box::new(a)))
}
pub(super) fn plus(a: Expr, b: Expr) -> Expr {
    if a == num(0) {
        b
    } else if b == num(0) {
        a
    } else if let Expr::Neg(t) = b {
        minus(a, *t)
    } else {
        Expr::Add(Box::new(a), Box::new(b))
    }
}
pub(super) fn minus(a: Expr, b: Expr) -> Expr {
    if b == num(0) {
        a
    } else if a == num(0) {
        neg(b)
    } else {
        Expr::Sub(Box::new(a), Box::new(b))
    }
}
pub(super) fn neg(a: Expr) -> Expr {
    match a {
        Expr::Num(v) => Expr::Num(-v),
        Expr::Neg(b) => *b,
        Expr::Call(n, b)
            if matches!(n.as_str(), "arctan" | "arcsin" | "asinh" | "sin")
                && matches!(&*b, Expr::Neg(_)) =>
        {
            call(&n, neg(*b))
        }
        _ => Expr::Neg(Box::new(a)),
    }
}
pub(super) fn times(a: Expr, b: Expr) -> Expr {
    if a == num(0) || b == num(0) {
        num(0)
    } else if a == num(1) {
        b
    } else if b == num(1) {
        a
    } else if a == num(-1) {
        neg(b)
    } else if b == num(-1) {
        neg(a)
    } else {
        Expr::Mul(Box::new(a), Box::new(b))
    }
}
pub(super) fn over(a: Expr, b: Expr) -> Expr {
    if a == num(0) || b == num(1) {
        a
    } else {
        Expr::Div(Box::new(a), Box::new(b))
    }
}
pub(super) fn power(a: Expr, b: Expr) -> Expr {
    if b == num(0) {
        num(1)
    } else if b == num(1) {
        a
    } else {
        Expr::Pow(Box::new(a), Box::new(b))
    }
}
pub(super) fn rat(a: &Q) -> Expr {
    fn integer(n: &BigInt) -> Expr {
        if let Some(v) = n.to_i128().filter(|v| v.unsigned_abs() < 1_000_000_000_000) {
            num(v as i64)
        } else if n.is_negative() {
            neg(Expr::ExactInt(n.abs().to_string()))
        } else {
            Expr::ExactInt(n.to_string())
        }
    }
    over(integer(&a.num), integer(&a.den))
}
pub(super) fn sqrt_expr(a: &Q) -> Expr {
    if let Some(s) = rational_sqrt(&F::real(a.clone()))
        && let Some(r) = s.as_q()
    {
        return rat(r);
    }
    call("sqrt", rat(a))
}

type Pair = (Expr, Expr);
fn product((a, b): Pair, (c, d): Pair) -> Pair {
    (
        minus(times(a.clone(), c.clone()), times(b.clone(), d.clone())),
        plus(times(a, d), times(b, c)),
    )
}
fn norm((a, b): Pair) -> Expr {
    plus(times(a.clone(), a), times(b.clone(), b))
}

impl Tower {
    fn pair_poly(&self, l: usize, p: &P) -> Result<Pair> {
        let s = self.step(l);
        let mut v = (num(0), num(0));
        for (j, c) in p.0.iter().enumerate().rev() {
            if c.is_zero() {
                continue;
            }
            let term = if j == 0 {
                self.pair(c)?
            } else {
                let x = if matches!(s.kind, Kind::Exp(_, true)) {
                    let phase = times(num(j as i64), s.symbol.clone());
                    (call("cos", phase.clone()), call("sin", phase))
                } else {
                    (power(s.symbol.clone(), num(j as i64)), num(0))
                };
                product(self.pair(c)?, x)
            };
            v = (plus(v.0, term.0), plus(v.1, term.1));
            check_size(&v.0, 8192)?;
            check_size(&v.1, 8192)?;
        }
        Ok(v)
    }
    pub(super) fn pair(&self, f: &F) -> Result<Pair> {
        field::charge(1)?;
        match f {
            F::C(z) => Ok((rat(&z.0), rat(&z.1))),
            F::Rat(l, p) => {
                if matches!(self.step(*l).kind, Kind::Exp(_, true)) && p.1.deg() == p.1.ord() as i32
                {
                    // Pair opposite Laurent powers before projecting to
                    // real coordinates. This avoids artificial denominators
                    // and cancels conjugate Fourier coefficients exactly.
                    let m = p.1.ord();
                    let mut sum = self.pair(&p.0.at(m))?;
                    for j in 1..=m.max(p.0.0.len().saturating_sub(m + 1)) {
                        let pos = p.0.at(m + j);
                        let neg = m.checked_sub(j).map_or_else(|| int(0), |k| p.0.at(k));
                        if pos.is_zero() && neg.is_zero() {
                            continue;
                        }
                        let phase = times(num(j as i64), self.step(*l).symbol.clone());
                        let (a, b) = self.pair(&pos.add(&neg)?)?;
                        let (c, d) = self.pair(&pos.sub(&neg)?.mul(&F::i())?)?;
                        let (cos, sin) = (call("cos", phase.clone()), call("sin", phase));
                        sum.0 = plus(sum.0, plus(times(a, cos.clone()), times(c, sin.clone())));
                        sum.1 = plus(sum.1, plus(times(b, cos), times(d, sin)));
                        check_size(&sum.0, 8192)?;
                        check_size(&sum.1, 8192)?;
                    }
                    return Ok(sum);
                }
                let n = self.pair_poly(*l, &p.0)?;
                // A monic q satisfying (x+h)q' = m q is (x+h)^m.
                // Preserve that power: the expanded polynomial loses
                // many digits close to the pole, even at moderate m.
                if *l == self.base && p.1.deg() >= 2 {
                    let m = p.1.deg() as i64;
                    let h = p.1.at(m as usize - 1).div(&int(m))?;
                    if !h.is_zero()
                        && p.1.partial()?.mul(&P(vec![h.clone(), int(1)]))? == p.1.scale(&int(m))?
                    {
                        let (v, w) = self.pair(&h)?;
                        if w == num(0) {
                            let den = power(plus(self.step(*l).symbol.clone(), v), num(m));
                            return Ok((over(n.0, den.clone()), over(n.1, den)));
                        }
                    }
                }
                let (a, b) = self.pair_poly(*l, &p.1)?;
                if b == num(0) {
                    return Ok((over(n.0, a.clone()), over(n.1, a)));
                }
                let d = norm((a.clone(), b.clone()));
                let (u, v) = product(n, (a, neg(b)));
                Ok((over(u, d.clone()), over(v, d)))
            }
        }
    }
    pub fn real(&self, f: &F) -> Result<Expr> {
        Ok(self.pair(f)?.0)
    }
    pub fn show(&self, f: &F) -> Result<String> {
        if let F::Rat(l, p) = f
            && matches!(self.step(*l).kind, Kind::Exp(_, true))
            && p.1.deg() > p.1.ord() as i32
        {
            // Keep a complex quotient in certificate text. Multiplying by
            // its conjugate would obscure the equation and its poles.
            let n = self.show(&F::poly(*l, p.0.clone()))?;
            let d = self.show(&F::poly(*l, p.1.clone()))?;
            return Ok(format!("({n})/({d})"));
        }
        let (a, b) = self.pair(f)?;
        Ok(if b == num(0) {
            crate::expr_to_latex(&a)
        } else {
            format!(
                "({}) + i·({})",
                crate::expr_to_latex(&a),
                crate::expr_to_latex(&b)
            )
        })
    }
    pub fn log_term(&self, c: &F, v: &F) -> Result<Expr> {
        if c.is_zero() {
            return Ok(num(0));
        }
        let (coeff, im) = self.pair(c)?;
        if im != num(0) || c.level() >= self.base {
            return Err("Karmaşık logaritma dalı belirlenemedi".into());
        }
        if let F::Rat(l, p) = v
            && matches!(self.step(*l).kind, Kind::Exp(_, true))
            && p.1 == P::one()
            && p.0.deg() == 2
            && p.0.at(1).is_zero()
            && p.0.lc().is_one()
            && (p.0.at(0).is_one() || p.0.at(0) == int(-1))
        {
            // |z² ± 1| = 2 |cos u| or 2 |sin u| for z = exp(i u).
            let name = if p.0.at(0).is_one() { "cos" } else { "sin" };
            return Ok(times(
                coeff,
                log_abs(call(name, self.step(*l).symbol.clone())),
            ));
        }
        let (a, b) = self.pair(v)?;
        if b == num(0) {
            return Ok(times(coeff, log_abs(a)));
        }
        Ok(times(over(coeff, num(2)), call("ln", norm((a, b)))))
    }
    pub fn description(&self) -> String {
        let mut s = if self
            .steps
            .iter()
            .any(|s| matches!(s.kind, Kind::Exp(_, true)))
        {
            "K0=Q(i)".to_string()
        } else {
            "K0=Q".to_string()
        };
        for (i, step) in self.steps.iter().enumerate() {
            let a = crate::expr_to_latex(&step.symbol);
            let name = if matches!(step.kind, Kind::Exp(_, true)) {
                format!("exp(i·({a}))")
            } else {
                a
            };
            s.push_str(&format!(", t{}={name}", i + 1));
        }
        format!("{s}. Kⱼ=Kⱼ₋₁(tⱼ).")
    }
}
