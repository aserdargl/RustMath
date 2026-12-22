//! Construction of a regular elementary tower. The structure tests are over
//! the algebraic closure of the constants. Only integer powers are actually
//! adjoined or substituted; an unresolved radical or constant stops descent.
use super::*;
use linear::{Row, divisors, dot, relation};

#[derive(Clone)]
pub(super) enum Kind {
    Constant(String),
    Base,
    Log(F),
    Exp(F, bool), // exponent, imaginary phase
}
pub(super) struct Step {
    pub kind: Kind,
    pub rate: F, // Dt for primitives, Dt/t for exponentials
    pub symbol: Expr,
}
pub(super) struct Tower {
    pub steps: Vec<Step>,
    pub var: String,
    // Levels below base form Q(i)(a,b,...), with zero derivation.
    pub base: usize,
    pub exceptions: std::cell::RefCell<Vec<String>>,
    scales: [i32; 16],
}
impl Tower {
    pub fn new(var: &str) -> Self {
        Self::with_constants(var, &[])
    }
    pub fn with_constants(var: &str, names: &[String]) -> Self {
        let mut steps: Vec<_> = names
            .iter()
            .map(|s| Step {
                kind: Kind::Constant(s.clone()),
                rate: int(0),
                symbol: if s == parameters::LOG2 {
                    call("ln", num(2))
                } else {
                    Expr::Var(s.clone())
                },
            })
            .collect();
        steps.push(Step {
            kind: Kind::Base,
            rate: int(1),
            symbol: Expr::Var(var.into()),
        });
        Self {
            base: steps.len(),
            exceptions: Default::default(),
            var: var.into(),
            scales: [1; 16],
            steps,
        }
    }
    // If a later exponent requires a rational power of a previous
    // exponential, refine that generator and replay the entire construction.
    // No fraction calculated in the old coordinates survives this restart.
    pub fn build(&mut self, e: &Expr) -> Result<F> {
        loop {
            match self.prepare_powers(e).and_then(|()| self.read(e)) {
                Err(Failure::Refine(i, d)) => {
                    self.scales[i] = self.scales[i]
                        .checked_mul(d)
                        .filter(|&n| n <= 128)
                        .ok_or(LIMIT)?;
                    self.steps.truncate(self.base);
                }
                other => return other,
            }
        }
    }
    // Install constant powers before unrelated exponential levels. This
    // keeps logarithmic weights over their base during SPDE descent,
    // regardless of the input order of the factors.
    fn prepare_powers(&mut self, e: &Expr) -> Result<()> {
        if self.base == 1 {
            return Ok(());
        }
        use Expr::*;
        match e {
            Pow(a, b)
                if !matches!(&**a,Var(s) if s=="e") && {
                    let vars = parameters::names(b, "");
                    !vars.is_empty() && !vars.contains(&self.var)
                } =>
            {
                self.read(e)?;
            }
            Neg(a) | Call(_, a) | Abs(a) => self.prepare_powers(a)?,
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                self.prepare_powers(a)?;
                self.prepare_powers(b)?;
            }
            _ => {}
        }
        Ok(())
    }
    pub fn constant_names(&self) -> Vec<String> {
        self.steps[..self.base - 1]
            .iter()
            .filter_map(|s| match &s.kind {
                Kind::Constant(v) => Some(v.clone()),
                _ => None,
            })
            .collect()
    }
    pub fn step(&self, l: usize) -> &Step {
        &self.steps[l - 1]
    }
    pub fn exp(&self, l: usize) -> bool {
        matches!(self.step(l).kind, Kind::Exp(..))
    }
    pub fn dp(&self, l: usize, p: &P) -> Result<P> {
        let coeff = P::new(p.0.iter().map(|a| self.d(a)).collect::<Result<_>>()?);
        let chain = p
            .partial()?
            .scale(&self.step(l).rate)?
            .shift(usize::from(self.exp(l)))?;
        coeff.add(&chain)
    }
    pub fn d(&self, a: &F) -> Result<F> {
        let F::Rat(l, p) = a else { return Ok(int(0)) };
        if *l < self.base {
            return Ok(int(0));
        }
        let (u, v) = &**p;
        let du = self.dp(*l, u)?;
        if v.deg() == 0 {
            return Ok(F::poly(*l, du));
        }
        F::frac(*l, du.mul(v)?.sub(&u.mul(&self.dp(*l, v)?)?)?, v.mul(v)?)
    }

    // Rothstein-Caviness: Dg is a rational linear combination of logarithmic
    // derivatives iff g modulo constants lies in the Q-span of the primitive
    // logs and the exponents. Indeed a normal pole in g gives a higher pole,
    // a special Laurent term cannot cancel by regularity, and at a primitive
    // level only a constant multiple of t can survive polynomial comparison.
    pub fn generators(&self, l: usize) -> (Row, Row) {
        let (mut exps, mut values) = (vec![], vec![]);
        for (i, s) in self.steps[..l].iter().enumerate() {
            match &s.kind {
                Kind::Log(v) => {
                    exps.push(F::t(i + 1));
                    values.push(v.clone());
                }
                Kind::Exp(a, _) => {
                    exps.push(a.clone());
                    values.push(F::t(i + 1));
                }
                Kind::Constant(_) | Kind::Base => {}
            }
        }
        (exps, values)
    }
    pub fn coordinates(&self, l: usize, g: &F) -> Result<Option<Row>> {
        let mut cols = vec![self.d(g)?];
        for a in self.generators(l).0 {
            cols.push(self.d(&a)?);
        }
        relation(cols.len(), vec![cols])
    }
    fn push(&mut self, kind: Kind, rate: F, symbol: Expr) -> Result<F> {
        if self.steps.len() >= 16 {
            return Err(LIMIT.into());
        }
        self.steps.push(Step { kind, rate, symbol });
        Ok(F::t(self.steps.len()))
    }
    fn exponential(&mut self, mut g: F, phase: bool) -> Result<F> {
        // Peel integral log terms before testing dependence, even if the
        // remaining exponential has never been seen (exp(x+ln x)).
        let mut factor = int(1);
        if !phase {
            for l in (self.base + 1..=self.steps.len()).rev() {
                if let Kind::Log(u) = &self.step(l).kind
                    && g.level() == l
                {
                    let (a, b) = g.parts(l);
                    let k = a.qr(&b)?.0.at(1);
                    if let Some(n) = k.as_q().filter(|n| n.is_integer() && !n.is_zero()) {
                        // A log of |u| can only be exponentiated back to u
                        // when its sign is known. Such logs use Abs in the AST.
                        if !absolute_log(&self.step(l).symbol) {
                            factor = factor.mul(&u.pow(small(n)?)?)?;
                            g = g.sub(&k.mul(&F::t(l))?)?;
                        }
                    }
                }
            }
        }
        if g.is_zero() {
            return Ok(factor);
        }
        let l = self.steps.len();
        if let Some(v) = self.coordinates(l, &g)? {
            let (args, values) = self.generators(l);
            if dot(&v, &args)? != g {
                return Err("Üstel bağıntıda sabit çarpan belirlenemedi".into());
            }
            for (j, (k, u)) in v.iter().zip(values).enumerate() {
                if !k.is_zero() {
                    let power = k.as_q().ok_or(LIMIT)?;
                    if !power.is_integer() && self.exp(self.base + j + 1) {
                        return Err(Failure::Refine(
                            self.base + j,
                            small(&Q::from_int(power.den.clone()))?,
                        ));
                    }
                    let n = small(power)?;
                    if n % 2 != 0 && absolute_log(&self.step(self.base + j + 1).symbol) {
                        return Err("Mutlak değerli logaritmanın işareti bilinmiyor".into());
                    }
                    factor = factor.mul(&u.pow(n)?)?;
                }
            }
            return Ok(factor);
        }
        // Use a primitive integer content for e.g. exp(2x) before exp(x).
        let content = integer_content(&g);
        let n = content
            .to_u64()
            .filter(|v| (2..=64).contains(v))
            .unwrap_or(1) as i32;
        let n = n * self.scales.get(l).ok_or(LIMIT)?;
        if n > 128 {
            return Err(LIMIT.into());
        }
        let mut a = g.div(&int(n as i64))?;
        let mut power = n;
        if negative_leading(&a) {
            a = a.neg();
            power = -power;
        }
        let real = if phase { a.div(&F::i())? } else { a.clone() };
        let arg = self.real(&real)?;
        let symbol = if phase { arg } else { call("exp", arg) };
        let rate = self.d(&a)?;
        let t = self.push(Kind::Exp(a, phase), rate, symbol)?;
        factor.mul(&t.pow(power)?)
    }

    // A logarithm is dependent iff a nonzero power of its argument is a
    // product of previous log arguments, exponential generators and a constant.
    // Compare all normal valuations, then descend on leading coefficients.
    fn logarithm(&mut self, u: F, symbol: Expr) -> Result<F> {
        if u.is_zero() {
            return Err("Logaritmanın içi sıfır".into());
        }
        if let Some(c) = u.as_q()
            && c.signum() <= 0
            && !absolute_log(&symbol)
        {
            return Err("Logaritmanın gerçel tanım kümesi boş".into());
        }
        let mut args = vec![u.clone()];
        let mut logs = vec![];
        for (i, s) in self.steps.iter().enumerate() {
            if let Kind::Log(a) = &s.kind {
                args.push(a.clone());
                logs.push(F::t(i + 1));
            }
        }
        let mut equations = vec![];
        let mut units = vec![int(0); args.len()];
        for l in (self.base..=self.steps.len()).rev() {
            let mut polys = vec![];
            for (j, a) in args.iter_mut().enumerate() {
                let (mut n, mut d) = a.parts(l);
                *a = n.lc().div(&d.lc())?;
                if let Kind::Exp(g, phase) = &self.step(l).kind {
                    let k = n.ord() as i64 - d.ord() as i64;
                    if !phase {
                        units[j] = units[j].add(&g.mul(&int(k))?)?;
                    }
                    n = P(n.0[n.ord()..].to_vec());
                    d = P(d.0[d.ord()..].to_vec());
                }
                polys.extend([n, d]);
            }
            for (_, v) in divisors(&polys)? {
                equations.push(
                    v.as_chunks::<2>()
                        .0
                        .iter()
                        .map(|c| c[0].sub(&c[1]))
                        .collect::<Result<_>>()?,
                );
            }
        }
        if let Some(v) = relation(args.len(), equations)? {
            let mut den = BigInt::one();
            for c in &v {
                den = den.lcm(&c.as_q().ok_or(LIMIT)?.den);
            }
            let d = F::real(Q::from_int(den));
            let mut constant = args[0].pow(small(d.as_q().ok_or(LIMIT)?)?)?;
            for (c, b) in v.iter().zip(&args[1..]) {
                constant = constant.div(&b.pow(small(c.mul(&d)?.as_q().ok_or(LIMIT)?)?)?)?;
            }
            let F::C(z) = constant else {
                return Err(LIMIT.into());
            };
            if z.0.clone() * z.0.clone() + z.1.clone() * z.1.clone() != q(1) {
                return Err("Logaritmik bağıntıda sabit alan genişliyor".into());
            }
            // For real logarithms take absolute values. Project imaginary
            // phase contributions away at the level of exponential units.
            let value = dot(&v, &logs)?
                .add(&units[0])?
                .sub(&dot(&v, &units[1..])?)?;
            if self.d(&value)? != self.d(&u)?.div(&u)? {
                return Err("Logaritmik bağıntının dalı doğrulanamadı".into());
            }
            return Ok(value);
        }
        let rate = self.d(&u)?.div(&u)?;
        self.push(Kind::Log(u), rate, symbol)
    }

    pub(super) fn read(&mut self, e: &Expr) -> Result<F> {
        use Expr::*;
        match e {
            Num(_) | ExactInt(_) => literal(e),
            Var(s) if s == &self.var => Ok(F::t(self.base)),
            Var(v) => self.steps[..self.base - 1]
                .iter()
                .position(|s| matches!(&s.kind,Kind::Constant(name) if name==v))
                .map(|j| F::t(j + 1))
                .ok_or_else(|| "Bilinmeyen sabit".into()),
            Neg(a) => Ok(self.read(a)?.neg()),
            Add(a, b) => self.read(a)?.add(&self.read(b)?),
            Sub(a, b) => self.read(a)?.sub(&self.read(b)?),
            Mul(a, b) => self.read(a)?.mul(&self.read(b)?),
            Div(a, b) => self.read(a)?.div(&self.read(b)?),
            Pow(a, b)
                if matches!(&**a,Var(s) if s=="e") && !matches!(&**b,Num(v) if v.fract()==0.) =>
            {
                let g = self.read(b)?;
                self.exponential(g, false)
            }
            Pow(a, b) => {
                let u = self.read(a)?;
                let v = self.read(b)?;
                if let Some(n) = v.as_q() {
                    return u.pow(small(n)?);
                }
                let log = self.logarithm(u, call("ln", *a.clone()))?;
                self.exponential(v.mul(&log)?, false)
            }
            Call(name, a) if name == "ln" => {
                if matches!(&**a,Var(s) if s=="e") {
                    return Ok(int(1));
                }
                if let Abs(b) = &**a {
                    let u = self.read(b)?;
                    return self.logarithm(u, e.clone());
                }
                // Choose log|u| for even powers, including negative real u.
                if let Pow(b, c) = &**a
                    && let Ok(k) = literal(c)
                    && let Some(n) = k.as_q()
                    && n.is_integer()
                    && !n.is_zero()
                    && small(n)? % 2 == 0
                {
                    let u = self.read(b)?;
                    return self.logarithm(u, log_abs(*b.clone()))?.mul(&k);
                }
                let u = self.read(a)?;
                self.logarithm(u, e.clone())
            }
            Call(name, a) if name == "exp" => {
                let g = self.read(a)?;
                self.exponential(g, false)
            }
            Call(name, a)
                if matches!(
                    name.as_str(),
                    "sin"
                        | "cos"
                        | "tan"
                        | "cot"
                        | "sec"
                        | "csc"
                        | "sinh"
                        | "cosh"
                        | "tanh"
                        | "coth"
                        | "sech"
                        | "csch"
                ) =>
            {
                let trig = !name.ends_with('h');
                let unit = if trig { F::i() } else { int(1) };
                let g = self.read(a)?.mul(&unit)?;
                let z = self.exponential(g, trig)?;
                let inv = z.inv()?;
                let s = z.sub(&inv)?.div(&unit.mul(&int(2))?)?;
                let c = z.add(&inv)?.div(&int(2))?;
                match name.trim_end_matches('h') {
                    "sin" => Ok(s),
                    "cos" => Ok(c),
                    "tan" => s.div(&c),
                    "cot" => c.div(&s),
                    "sec" => c.inv(),
                    _ => s.inv(),
                }
            }
            _ => Err("Bu uzantı Risch kulesinde desteklenmiyor".into()),
        }
    }
}
fn absolute_log(e: &Expr) -> bool {
    matches!(e,Expr::Call(n,a) if n=="ln" && matches!(&**a,Expr::Abs(_)))
}
fn integer_content(a: &F) -> BigInt {
    match a {
        F::C(z) => z.0.num.gcd(&z.1.num),
        F::Rat(_, p) => {
            p.0.0
                .iter()
                .fold(BigInt::zero(), |g, c| g.gcd(&integer_content(c)))
        }
    }
}
fn negative_leading(a: &F) -> bool {
    match a {
        F::C(z) => z.0.signum() < 0 || (z.0.is_zero() && z.1.signum() < 0),
        F::Rat(_, p) => negative_leading(&p.0.lc()),
    }
}
