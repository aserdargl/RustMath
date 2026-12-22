//! Local changes of variable. Work on an open component where the original
//! expression is real, the root has a fixed branch and the map is regular.
//! Both directions are elementary. A primitive in the original variable
//! would compose to a primitive of the pullback. Finite algebraic extensions
//! do not change elementarity (Liouville–Rosenlicht, trace and norm).
use super::*;
use Expr::*;

fn depends(e: &Expr, var: &str) -> bool {
    parameters::names(e, "").iter().any(|s| s == var)
}

pub(super) fn replace(e: &Expr, from: &Expr, to: &Expr) -> Expr {
    if e == from {
        to.clone()
    } else {
        e.map_children(&mut |a| replace(a, from, to))
    }
}

fn first<'a>(e: &'a Expr, test: &impl Fn(&Expr) -> bool) -> Option<&'a Expr> {
    if test(e) {
        return Some(e);
    }
    match e {
        Neg(a) | Abs(a) | Call(_, a) => first(a, test),
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
            first(a, test).or_else(|| first(b, test))
        }
        _ => None,
    }
}

pub(super) fn inverse(e: &Expr) -> Option<&Expr> {
    first(
        e,
        &|a| matches!(a,Call(s,_) if matches!(s.as_str(),"arcsin"|"asin"|"arctan"|"atan"|"asinh"|"arsinh"|"arcsinh")),
    )
}

fn transfer(t: &mut Tower, f: Expr, back: &Expr) -> Result<Expr> {
    check_size(&f, 4096)?;
    match transcendental(&f, t) {
        Ok(a) => {
            check_size(&a, 8192)?;
            let out = replace(&a, &Var(t.var.clone()), back);
            check_size(&out, 8192)?;
            Ok(stable_logs(&out, back))
        }
        Err(Failure::Proof(p)) => Err(Failure::Proof(format!(
            "Düzenli gerçel dallarda u={} tersinir. Temel bir ilkel fonksiyon dönüşümle taşınır. Sonlu cebirsel uzantıda temel integrallenebilirlik değişmez (Liouville–Rosenlicht, iz ve norm). Dönüştürülmüş değişken {}=u için {p}",
            crate::expr_to_latex(back),
            t.var
        ))),
        r => r,
    }
}

// Keep polynomial moments of inverse functions small. One integration
// by parts leaves a rational differential or a conic, both already
// supported by the exact base integration routines.
fn moment(t: &Tower, e: &Expr, inverse: &Expr, slope: &Expr) -> Result<Expr> {
    let Call(name, arg) = inverse else {
        return Err(LIMIT.into());
    };
    let poly = match e {
        Mul(a, b) if **a == *inverse => *b.clone(),
        Mul(a, b) if **b == *inverse => *a.clone(),
        _ if e == inverse => num(1),
        _ => return Err("Polinom çarpanı yok".into()),
    };
    let mut k = constant_tower(t);
    let p = k.build(&poly)?;
    if rational(&k, &p)?.1.deg() != 0 {
        return Err("Polinom gerekli".into());
    }
    let v = k.integrate(k.base, p)?;
    let sq = power(*arg.clone(), num(2));
    let num_v = times(v.clone(), slope.clone());
    let rest = if matches!(name.as_str(), "arctan" | "atan") {
        let r = k.build(&over(num_v, plus(num(1), sq)))?;
        k.integrate(k.base, r)?
    } else {
        let q = if matches!(name.as_str(), "arcsin" | "asin") {
            minus(num(1), sq)
        } else {
            plus(num(1), sq)
        };
        algebraic::integrate(&over(num_v, call("sqrt", q)), &t.var)?
    };
    Ok(minus(times(v, inverse.clone()), rest))
}

// Pull back the entire integrand, not just the inverse function. The
// principal intervals make the circular substitutions injective.
pub(super) fn invert(e: &Expr, t: &mut Tower, inverse: &Expr) -> Result<Expr> {
    let Call(name, arg) = inverse else {
        return Err(LIMIT.into());
    };
    let x = Var(t.var.clone());
    let (a, b) = affine(t, arg)?;
    if let Ok(anti) = moment(t, e, inverse, &a) {
        return Ok(anti);
    }
    let u = x.clone();
    let (val, jac) = match name.as_str() {
        "arcsin" | "asin" => (call("sin", u.clone()), call("cos", u.clone())),
        "arctan" | "atan" => (
            call("tan", u.clone()),
            over(num(1), power(call("cos", u.clone()), num(2))),
        ),
        _ => (call("sinh", u.clone()), call("cosh", u.clone())),
    };
    let sub = over(minus(val, b), a.clone());
    let f = transform(e, inverse, &u, &x, &sub);
    transfer(t, times(f, over(jac, a)), inverse)
}

fn transform(e: &Expr, axis: &Expr, z: &Expr, x: &Expr, sub: &Expr) -> Expr {
    if e == axis {
        z.clone()
    } else if e == x {
        sub.clone()
    } else {
        e.map_children(&mut |a| transform(a, axis, z, x, sub))
    }
}

fn affine(t: &Tower, arg: &Expr) -> Result<(Expr, Expr)> {
    let mut field = constant_tower(t);
    let v = field.build(arg)?;
    let (p, d) = rational(&field, &v)?;
    if d.deg() != 0 || p.deg() != 1 {
        return Err("İç fonksiyon doğrusal değil".into());
    }
    t.leading(&p.lc())?;
    Ok((t.real(&p.lc())?, t.real(&p.at(0))?))
}

fn constant_tower(t: &Tower) -> Tower {
    Tower::with_constants(&t.var, &t.constant_names())
}

fn rational(t: &Tower, v: &F) -> Result<(P, P)> {
    if v.level() > t.base {
        return Err("Dönüşüm rasyonel değil".into());
    }
    Ok(v.parts(t.base))
}

fn fractional(e: &Expr) -> Result<Option<(&Expr, Q)>> {
    let (a, v) = match e {
        Call(n, _) if n == "sqrt" || n == "cbrt" => algebraic::factors(e)?,
        Pow(a, b) if !matches!(&**a,Var(s) if s=="e") => {
            let Some(v) = algebraic::constant(b)? else {
                return Ok(None);
            };
            (&**a, v)
        }
        _ => return Ok(None),
    };
    let q = v.as_q().ok_or(LIMIT)?;
    Ok((!q.is_integer()).then(|| (a, q.clone())))
}

pub(super) struct Root<'a> {
    pub p: &'a Expr,
    pub n: i32,
    pub y: Expr,
}
impl<'a> Root<'a> {
    fn find(e: &'a Expr) -> Result<Self> {
        let r = first(e, &|a| matches!(fractional(a), Ok(Some(_)))).ok_or("Kök bulunamadı")?;
        let (p, q) = fractional(r)?.ok_or(LIMIT)?;
        let mut den = q.den;
        let mut stack = vec![e];
        while let Some(v) = stack.pop() {
            if let Some((a, k)) = fractional(v)? {
                if a != p {
                    return Err("Birden fazla bağımsız kök desteklenmiyor".into());
                }
                den = den.lcm(&k.den);
            }
            match v {
                Neg(a) | Abs(a) | Call(_, a) => stack.push(a),
                Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                    stack.extend([a.as_ref(), b.as_ref()])
                }
                _ => {}
            }
        }
        let n = small(&Q::from_int(den))?;
        if n > 16 {
            return Err(LIMIT.into());
        }
        let y = match n {
            2 => call("sqrt", p.clone()),
            3 => call("cbrt", p.clone()),
            _ => power(p.clone(), over(num(1), num(n as i64))),
        };
        Ok(Self { p, n, y })
    }

    pub fn degree(&self, e: &Expr) -> Result<Option<i32>> {
        if let Some((a, q)) = fractional(e)?
            && a == self.p
        {
            return Ok(Some(small(&(q * field::q(self.n as i64)))?));
        }
        Ok(None)
    }
    fn rewrite(&self, e: &Expr, y: &Expr) -> Result<Expr> {
        if let Some(k) = self.degree(e)? {
            return Ok(power(y.clone(), num(k as i64)));
        }
        let mut err = None;
        let out = e.map_children(&mut |a| {
            self.rewrite(a, y).unwrap_or_else(|r| {
                err = Some(r);
                num(0)
            })
        });
        err.map_or(Ok(out), Err)
    }
}

// Return z(u), y(u), u(z,y). The three Euler charts use a rational
// point at infinity, over zero, or over a root of the quadratic.
fn chart(t: &Tower, r: &Root, axis: &Expr, p: P, d: P) -> Result<(F, F, Expr)> {
    let z = axis.clone();
    let y = r.y.clone();
    let u = F::t(t.base);
    if p.deg() <= 1 && d.deg() <= 1 {
        let v = u.pow(r.n)?;
        let det = p.at(1).mul(&d.at(0))?.sub(&d.at(1).mul(&p.at(0))?)?;
        if det.is_zero() {
            return Err("Sabit kök dönüşümü".into());
        }
        t.leading(&det)?;
        let x = v
            .mul(&d.at(0))?
            .sub(&p.at(0))?
            .div(&p.at(1).sub(&v.mul(&d.at(1))?)?)?;
        return Ok((x, u, y));
    }
    if r.n != 2 || p.deg() != 2 || d.deg() != 0 {
        return Err("Rasyonelleştirilebilir doğrusal veya ikinci derece kök gerekli".into());
    }
    let (a, b, c) = (p.at(2), p.at(1), p.at(0));
    let delta = b.pow(2)?.sub(&a.mul(&c)?.mul(&int(4))?)?;
    if delta.is_zero() {
        return Err("Çakışan köklerde dal belirlenemedi".into());
    }
    t.leading(&delta)?;
    if let Some(s) = rational_sqrt(&a) {
        let x = u.pow(2)?.sub(&c)?.div(&b.sub(&s.mul(&u)?.mul(&int(2))?)?)?;
        let v = s.mul(&x)?.add(&u)?;
        return Ok((x, v, minus(y, times(t.real(&s)?, z))));
    }
    let den = u.pow(2)?.sub(&a)?;
    // Secants through (h,s). Rationalize the inverse at z=h.
    for j in [0, 1, -1, 2, -2, 3, -3, 4, -4] {
        let h = int(j);
        if let Some(s) = rational_sqrt(&p.eval(&h)?) {
            let slope = b.add(&a.mul(&h)?.mul(&int(2))?)?;
            let w = slope.sub(&s.mul(&u)?.mul(&int(2))?)?.div(&den)?;
            let back = over(
                plus(t.real(&slope)?, times(t.real(&a)?, minus(z, t.real(&h)?))),
                plus(y, t.real(&s)?),
            );
            return Ok((h.add(&w)?, s.add(&u.mul(&w)?)?, back));
        }
    }
    if let Some(s) = rational_sqrt(&delta) {
        let h = s.sub(&b)?.div(&a.mul(&int(2))?)?;
        let w = s.div(&den)?;
        return Ok((h.add(&w)?, u.mul(&w)?, over(y, minus(z, t.real(&h)?))));
    }
    Err("Konik için rasyonel Euler noktası bulunamadı".into())
}

// A + B exp(mg) + C exp(2mg) is a conic in exp(mg), even when
// tower normalization has chosen exp(g) as the primitive generator.
fn compressed_conic(t: &Tower, l: usize, p: &P) -> Option<(Expr, P, P)> {
    let Call(_, g) = &t.step(l).symbol else {
        return None;
    };
    let m = p.deg() / 2;
    if m < 1
        || p.deg() != 2 * m
        || p.0
            .iter()
            .enumerate()
            .any(|(i, c)| c.level() >= t.base || (i % m as usize != 0 && !c.is_zero()))
    {
        return None;
    }
    let axis = call("exp", times(num(m as i64), *g.clone()));
    Some((axis, P(vec![p.at(0), p.at(m as usize), p.lc()]), P::one()))
}

// Identify a single coordinate in the radicand. Prefer its literal
// argument, then allow the tower to combine commensurate exponentials.
fn coordinate(t: &Tower, r: &Root, body: &Expr) -> Result<(Expr, P, P)> {
    let var = Var(t.var.clone());
    let axis = first(r.p, &|a| {
        matches!(a,Call(n,_) if matches!(n.as_str(),"ln"|"exp"|"tan"|"cot")) && depends(a, &t.var)
    })
    .unwrap_or(&var);
    let mut field = constant_tower(t);
    // exp(2g) may share its generator with exp(g) outside the root.
    if matches!(axis,Call(n,_) if n=="exp") && depends(&replace(body, axis, &num(0)), &t.var) {
        let mut common = constant_tower(t);
        let v = common.build(r.p)?;
        let l = v.level();
        if l == t.base + 1 && matches!(common.step(l).kind, Kind::Exp(_, false)) {
            let (a, b) = v.parts(l);
            if b.deg() == 0
                && let Some(chart) = compressed_conic(&common, l, &a)
            {
                return Ok(chart);
            }
        }
    }
    if axis == &var || !depends(&replace(r.p, axis, &num(0)), &t.var) {
        let rad = field.build(&replace(r.p, axis, &var))?;
        let (a, b) = rational(&field, &rad)?;
        return Ok((axis.clone(), a, b));
    }
    let rad = field.build(r.p)?;
    let l = rad.level();
    if l != t.base + 1 || !matches!(field.step(l).kind, Kind::Exp(_, false)) {
        return Err("Kök içinde alt kule katsayısı var".into());
    }
    let (a, b) = rad.parts(l);
    if a.0.iter().chain(&b.0).any(|v| v.level() >= t.base) {
        return Err("Kök içinde bağımsız değişken kaldı".into());
    }
    if b.deg() == 0
        && let Some(chart) = compressed_conic(&field, l, &a)
    {
        return Ok(chart);
    }
    Ok((field.step(l).symbol.clone(), a, b))
}

// Invert compositions of exp, ln and nondegenerate Möbius maps,
// transporting the differential at each layer by the chain rule.
fn pullback(t: &Tower, axis: &Expr, z: Expr, jac: Expr) -> Result<(Expr, Expr)> {
    if matches!(axis,Var(s) if s==&t.var) {
        return Ok((z, jac));
    }
    if let Call(name, arg) = axis {
        match name.as_str() {
            "exp" => return pullback(t, arg, call("ln", z.clone()), over(jac, z)),
            "ln" => {
                let v = call("exp", z);
                return pullback(t, arg, v.clone(), times(v, jac));
            }
            _ => return Err("İç fonksiyon tersine çevrilemedi".into()),
        }
    }
    let mut field = constant_tower(t);
    let value = field.build(axis)?;
    let (p, d) = rational(&field, &value)?;
    if p.deg() > 1 || d.deg() > 1 {
        return Err("İç fonksiyon Möbius biçiminde değil".into());
    }
    let det = p.at(1).mul(&d.at(0))?.sub(&p.at(0).mul(&d.at(1))?)?;
    if det.is_zero() {
        return Err("Sabit dönüşüm".into());
    }
    t.leading(&det)?;
    let den = minus(t.real(&p.at(1))?, times(t.real(&d.at(1))?, z.clone()));
    let sub = over(
        minus(times(t.real(&d.at(0))?, z), t.real(&p.at(0))?),
        den.clone(),
    );
    Ok((sub, times(over(t.real(&det)?, power(den, num(2))), jac)))
}

fn rationalize(e: &Expr, t: &mut Tower, r: &Root) -> Result<Expr> {
    let var = Var(t.var.clone());
    let (ref axis, p, d) = coordinate(t, r, e)?;
    let (z, y, back) = chart(t, r, axis, p, d)?;
    let dz = t.d(&z)?;
    if dz.is_zero() {
        return Err("Dönüşüm tersinir değil".into());
    }
    // Use a fresh temporary so x inside z(u) or y(u) is never replaced twice.
    let marker = Var("\0risch_root".into());
    if first(e, &|v| *v == marker).is_some() {
        return Err(LIMIT.into());
    }
    let body = r.rewrite(e, &marker)?;
    let (sub, jac) = if let Call(name, arg) = axis
        && matches!(name.as_str(), "tan" | "cot")
    {
        if depends(&replace(&body, axis, &num(0)), &t.var) {
            return Err("Tanjant ters dalı aralığa bağlı".into());
        }
        let (a, _) = affine(t, arg)?;
        let a = if name == "cot" { neg(a) } else { a };
        (num(0), over(t.real(&dz.div(&int(1).add(&z.pow(2)?)?)?)?, a))
    } else {
        pullback(t, axis, t.real(&z)?, t.real(&dz)?)?
    };
    let g = transform(&body, axis, &t.real(&z)?, &var, &sub);
    let f = times(replace(&g, &marker, &t.real(&y)?), jac);
    transfer(t, f, &back)
}

// For a product A(x) B(g(x)), test A/Dg in the original differential
// field. Only transport a constructed primitive: a negative decision in
// g need not transfer when an elementary inverse has not been exhibited.
fn chain(e: &Expr, t: &Tower, r: &Root) -> Result<Expr> {
    let g = first(r.p, &|a| matches!(a, Call(..)) && depends(a, &t.var))
        .ok_or("İç fonksiyon bulunamadı")?;
    fn split(e: &Expr, g: &Expr) -> (Expr, Expr) {
        match e {
            Mul(a, b) | Div(a, b) => {
                let (u, v) = split(a, g);
                let (w, z) = split(b, g);
                if matches!(e, Div(..)) {
                    (over(u, w), over(v, z))
                } else {
                    (times(u, w), times(v, z))
                }
            }
            _ if first(e, &|x| x == g).is_some() => (num(1), e.clone()),
            _ => (e.clone(), num(1)),
        }
    }
    let (a, b) = split(e, g);
    if depends(&replace(&b, g, &num(0)), &t.var) {
        return Err("Bağımsız çarpan kaldı".into());
    }
    let mut k = constant_tower(t);
    let u = k.build(g)?;
    let ratio = k.read(&a)?.div(&k.d(&u)?)?;
    if ratio.level() >= t.base {
        return Err("Zincir çarpanı sabit değil".into());
    }
    let x = Var(t.var.clone());
    let f = replace(&b, g, &x);
    let anti =
        algebraic::integrate(&f, &t.var).map_err(|_| Failure::from("İç integral kurulamıyor"))?;
    Ok(times(t.real(&ratio)?, replace(&anti, &x, g)))
}

// Proportional radicands on multiplicative factors do not need a
// second generator. For c>0, (cp)^q = c^q p^q on every real branch.
// Pull the nonzero algebraic constant outside before entering the tower.
fn proportional(e: &Expr, t: &Tower, base: &Expr) -> Result<(Expr, Expr)> {
    match e {
        Mul(a, b) | Div(a, b) => {
            let (c, u) = proportional(a, t, base)?;
            let (d, v) = proportional(b, t, base)?;
            if matches!(e, Div(..)) {
                Ok((over(c, d), Div(Box::new(u), Box::new(v))))
            } else {
                Ok((times(c, d), Mul(Box::new(u), Box::new(v))))
            }
        }
        Neg(a) => {
            let (c, u) = proportional(a, t, base)?;
            Ok((c, neg(u)))
        }
        _ => {
            if let Some((p, q)) = fractional(e)?
                && p != base
            {
                let mut k = constant_tower(t);
                let ratio = k.build(&over(p.clone(), base.clone()))?;
                if let Some(c) = ratio.as_q()
                    && c.signum() > 0
                {
                    return Ok((power(rat(c), rat(&q)), power(base.clone(), rat(&q))));
                }
            }
            Ok((num(1), e.clone()))
        }
    }
}

pub(super) fn integrate(e: &Expr, t: &mut Tower, names: &[String]) -> Result<Expr> {
    if let Ok(r) = Root::find(e) {
        return single(e, t, names, &r);
    }
    // Prefer the root inside a function, whose scale cannot be extracted.
    let inner=first(e,&|v|matches!(v,Call(n,a) if n!="sqrt" && n!="cbrt" && algebraic::needed(a).unwrap_or(false))).unwrap_or(e);
    let r = Root::find(inner)?;
    let (c, f) = proportional(e, t, r.p)?;
    let root = Root::find(&f)?;
    Ok(times(c, single(&f, t, names, &root)?))
}

fn single(e: &Expr, t: &mut Tower, names: &[String], r: &Root) -> Result<Expr> {
    match rationalize(e, t, r) {
        Err(Failure::Unknown(reason)) if reason != LIMIT => {
            *t = Tower::with_constants(&t.var, names);
            if let Ok(a) = chain(e, t, r) {
                return Ok(a);
            }
            radical::integrate(t, e, r)
        }
        other => other,
    }
}

// On y=sqrt(c+v), log|a*y-b| suffers catastrophic cancellation when
// v approaches zero and b²=a²c. The conjugate never vanishes for a,b>0.
// Use the norm identity before rounding, including inside log quotients.
fn stable_logs(e: &Expr, y: &Expr) -> Expr {
    fn factor(e: &Expr, y: &Expr) -> Option<Expr> {
        let Call(name, p) = y else { return None };
        if name != "sqrt" {
            return None;
        }
        let Add(a, b) = &**p else { return None };
        let constant = |x: &Expr| algebraic::constant(x).ok().flatten();
        let (c, v) = if let Some(c) = constant(a) {
            (c, b)
        } else {
            (constant(b)?, a)
        };
        let (left, right, sign) = match e {
            Add(l, r) => (l, r, 1),
            Sub(l, r) => (l, r, -1),
            _ => return None,
        };
        let h = match &**left {
            x if x == y => int(1),
            Neg(x) if **x == *y => int(-1),
            Mul(k, x) if **x == *y => constant(k)?,
            _ => return None,
        };
        let (square, d) = match &**right {
            Call(n, x) if n == "sqrt" => (constant(x)?, sign),
            x => {
                let k = constant(x)?;
                (k.pow(2).ok()?, sign * k.as_q()?.signum())
            }
        };
        if h.as_q()?.signum() * d >= 0 || square != h.pow(2).ok()?.mul(&c).ok()? {
            return None;
        }
        let log_v = if let Call(n, x) = &**v
            && n == "exp"
        {
            *x.clone()
        } else {
            log_abs(*v.clone())
        };
        let conjugate = plus(
            times(rat(&h.as_q()?.abs()), y.clone()),
            sqrt_expr(square.as_q()?),
        );
        let scale = h.pow(2).ok()?;
        let norm = if scale.is_one() {
            log_v
        } else {
            plus(log_v, call("ln", rat(scale.as_q()?)))
        };
        Some(minus(norm, log_abs(conjugate)))
    }
    if let Call(n, arg) = e
        && n == "ln"
        && let Abs(v) = &**arg
    {
        if let Div(a, b) = &**v {
            if let Some(x) = factor(a, y) {
                return minus(x, log_abs(*b.clone()));
            }
            if let Some(x) = factor(b, y) {
                return minus(log_abs(*a.clone()), x);
            }
        } else if let Some(x) = factor(v, y) {
            return x;
        }
    }
    e.map_children(&mut |x| stable_logs(x, y))
}
