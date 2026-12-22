//! Logarithm identities on proved real domains. Cancel only within proved
//! arguments, leaving unrelated terms and any unknown base restrictions intact.
use super::{AssumptionContext, Expr, Rational, expr_rational, rational_to_expr};
use Expr::*;

struct Base<'a> {
    name: &'a str,
    explicit: Option<&'a Expr>,
}

impl Base<'_> {
    fn make(&self, x: Expr) -> Expr {
        if let Some(b) = self.explicit {
            CallMulti("log".into(), vec![x, b.clone()])
        } else {
            Call(self.name.into(), Box::new(x))
        }
    }

    fn key(&self) -> Expr {
        self.explicit.cloned().unwrap_or_else(|| match self.name {
            "ln" => Var("e".into()),
            "log2" => Num(2.),
            _ => Num(10.),
        })
    }

    fn combined(&self, x: Expr, ctx: &AssumptionContext) -> Expr {
        let x = product(&x, ctx).unwrap_or(x);
        // A positive symbolic base may still be 1. Keep log_b(1) in
        // that case, so evaluation still checks the original restriction.
        if x == Num(1.)
            && self.explicit.is_none_or(|b| {
                expr_rational(b).is_some_and(|q| q.num != q.den)
                    || matches!(b, Var(v) if v=="e" || v=="pi")
            })
        {
            return Num(0.);
        }
        self.make(x)
    }
}

// Collect rational exponents locally. All leaves being cancelled are
// proved nonzero real values. Never split a fractional power over factors
// whose individual signs are unknown.
fn product(x: &Expr, ctx: &AssumptionContext) -> Option<Expr> {
    fn collect(
        e: &Expr,
        power: Rational,
        ctx: &AssumptionContext,
        factors: &mut Vec<(Expr, Rational)>,
        scalar: &mut Rational,
    ) -> Option<()> {
        match e {
            Mul(a, b) | Div(a, b) if positive(a, ctx) && positive(b, ctx) => {
                collect(a, power, ctx, factors, scalar)?;
                let p = if matches!(e, Div(..)) { -power } else { power };
                return collect(b, p, ctx, factors, scalar);
            }
            Pow(a, b)
                if positive(a, ctx)
                    && let Some(q) = expr_rational(b) =>
            {
                return collect(a, (power * q)?, ctx, factors, scalar);
            }
            Num(_)
                if power.is_integer()
                    && let Some(q) = expr_rational(e)
                    && let Ok(n) = i32::try_from(power.num)
                    && let Some(c) = q.pow_i32(n).and_then(|v| *scalar * v) =>
            {
                *scalar = c;
                return Some(());
            }
            _ => {}
        }
        if !positive(e, ctx) {
            return None;
        }
        if let Some((_, p)) = factors.iter_mut().find(|(base, _)| base == e) {
            *p = (*p + power)?;
        } else {
            factors.push((e.clone(), power));
        }
        Some(())
    }
    let one = Rational::from_int(1);
    let mut scalar = one;
    let mut factors = Vec::new();
    collect(x, one, ctx, &mut factors, &mut scalar)?;
    let mut numerator = rational_to_expr(Rational::from_int(scalar.num));
    let mut denominator = rational_to_expr(Rational::from_int(scalar.den));
    for (base, p) in factors {
        if p.is_zero() {
            continue;
        }
        let side = if p.num > 0 {
            &mut numerator
        } else {
            &mut denominator
        };
        let q = p.abs()?;
        let factor = if q == one {
            base
        } else {
            Pow(Box::new(base), Box::new(rational_to_expr(q)))
        };
        *side = if *side == Num(1.) {
            factor
        } else {
            Mul(Box::new(std::mem::replace(side, Num(1.))), Box::new(factor))
        };
    }
    Some(if denominator == Num(1.) {
        numerator
    } else {
        Div(Box::new(numerator), Box::new(denominator))
    })
}

fn positive(x: &Expr, ctx: &AssumptionContext) -> bool {
    ctx.is_positive(x) && ctx.is_real(x)
}

fn log<'a>(e: &'a Expr, ctx: &AssumptionContext) -> Option<(Base<'a>, &'a Expr)> {
    let (name, explicit, x) = match e {
        Call(f, x) if matches!(f.as_str(), "ln" | "log" | "log10" | "log2") => {
            (f.as_str(), None, x.as_ref())
        }
        CallMulti(f, args) if f == "log" => {
            let [x, b] = args.as_slice() else { return None };
            // Keep the explicit base (and its b != 1 restriction) on every call.
            if !positive(b, ctx) || *b == Num(1.) {
                return None;
            }
            (f.as_str(), Some(b), x)
        }
        _ => return None,
    };
    positive(x, ctx).then_some((Base { name, explicit }, x))
}

fn coefficient<'a>(
    e: &'a Expr,
    ctx: &AssumptionContext,
) -> Option<(Base<'a>, &'a Expr, Option<Expr>)> {
    if let Some((b, x)) = log(e, ctx) {
        return Some((b, x, None));
    }
    let times = |term, scalar: &Expr| {
        let (b, x, c) = coefficient(term, ctx)?;
        let value = match c {
            None => scalar.clone(),
            Some(c) => Mul(Box::new(scalar.clone()), Box::new(c)),
        };
        Some((b, x, Some(value)))
    };
    match e {
        Mul(l, r) => {
            if ctx.is_real(l)
                && let Some(v) = times(r, l)
            {
                return Some(v);
            }
            if ctx.is_real(r) { times(l, r) } else { None }
        }
        Div(l, r) if ctx.is_nonzero(r) && ctx.is_real(r) => {
            let (b, x, c) = coefficient(l, ctx)?;
            Some((b, x, Some(Div(Box::new(c.unwrap_or(Num(1.))), r.clone()))))
        }
        _ => None,
    }
}

fn terms<'a>(e: &'a Expr, minus: bool, out: &mut Vec<(bool, &'a Expr)>) {
    match e {
        Add(a, b) | Sub(a, b) => {
            terms(a, minus, out);
            terms(b, minus ^ matches!(e, Sub(..)), out)
        }
        Neg(a) => terms(a, !minus, out),
        _ => out.push((minus, e)),
    }
}

// Skip binders: a free variable's assumptions do not apply to a bound index.
fn children(e: &Expr, f: &mut dyn FnMut(&Expr) -> Expr) -> Expr {
    match e {
        Sum { .. } | Prod { .. } | Integral { .. } => e.clone(),
        _ => e.map_children(f),
    }
}

/// Combine sums and real multiples of equal-base logs with proved positive arguments.
pub fn combine_logs(expr: &Expr, ctx: &AssumptionContext) -> Expr {
    if let Some((b, x)) = log(expr, ctx) {
        return b.combined(combine_logs(x, ctx), ctx);
    }
    if !matches!(expr, Add(..) | Sub(..) | Neg(_) | Mul(..) | Div(..)) {
        return children(expr, &mut |v| combine_logs(v, ctx));
    }
    let mut parts = Vec::new();
    terms(expr, false, &mut parts);
    let mut groups: Vec<(Base, usize, Expr, bool)> = Vec::new();
    let mut result = Vec::new();
    let mut merged = false;
    for (minus, e) in parts {
        if let Some((base, x, c)) = coefficient(e, ctx) {
            let mut x = combine_logs(x, ctx);
            if let Some(c) = c {
                x = Pow(Box::new(x), Box::new(c))
            }
            if let Some((_, _, arg, negative)) =
                groups.iter_mut().find(|(b, ..)| b.key() == base.key())
            {
                let old = Box::new(std::mem::replace(arg, Num(1.)));
                *arg = match (*negative, minus) {
                    (true, false) => Div(Box::new(x), old),
                    (false, true) => Div(old, Box::new(x)),
                    _ => Mul(old, Box::new(x)),
                };
                *negative &= minus;
                merged = true;
            } else {
                groups.push((base, result.len(), x, minus));
                result.push((minus, Num(0.)));
            }
        } else {
            result.push((minus, children(e, &mut |v| combine_logs(v, ctx))));
        }
    }
    for (b, i, x, minus) in groups {
        result[i] = (minus, b.combined(x, ctx));
    }
    if !merged {
        // Preserve grouping, including any negated parenthesized sums.
        fn rebuild(e: &Expr, terms: &mut impl Iterator<Item = (bool, Expr)>) -> Expr {
            match e {
                Add(..) | Sub(..) | Neg(_) => e.map_children(&mut |a| rebuild(a, terms)),
                _ => terms.next().unwrap().1,
            }
        }
        if let Neg(_) = expr
            && result.len() == 1
            && result[0].0
            && let Some((base, x)) = log(&result[0].1, ctx)
        {
            return base.make(Pow(Box::new(x.clone()), Box::new(Num(-1.))));
        }
        return rebuild(expr, &mut result.into_iter());
    }
    let mut sum = None;
    for (minus, e) in result {
        if e == Num(0.) {
            continue;
        }
        sum = Some(match (sum, minus) {
            (None, true) => Neg(Box::new(e)),
            (None, false) => e,
            (Some(a), true) => Sub(Box::new(a), Box::new(e)),
            (Some(a), false) => Add(Box::new(a), Box::new(e)),
        })
    }
    sum.unwrap_or(Num(0.))
}

/// Expand products, quotients and powers of proved positive real arguments.
/// Even powers of nonzero real bases use the logarithm of the absolute value.
pub fn expand_logs(expr: &Expr, ctx: &AssumptionContext) -> Expr {
    let e = children(expr, &mut |v| expand_logs(v, ctx));
    let Some((b, x)) = log(&e, ctx) else { return e };
    let part = |a: &Expr| Box::new(expand_logs(&b.make(a.clone()), ctx));
    match x {
        Mul(a, c) | Div(a, c) if positive(a, ctx) && positive(c, ctx) => {
            if matches!(x, Mul(..)) {
                Add(part(a), part(c))
            } else {
                Sub(part(a), part(c))
            }
        }
        Pow(a, c) if ctx.is_real(c) && positive(a, ctx) => Mul(c.clone(), part(a)),
        Pow(a, c) if ctx.is_even(c) && ctx.is_nonzero(a) && ctx.is_real(a) => {
            Mul(c.clone(), part(&Abs(a.clone())))
        }
        _ => e,
    }
}

pub(super) fn shorter(e: Expr, ctx: &AssumptionContext) -> Expr {
    fn size(e: &Expr) -> usize {
        match e {
            Neg(a) | Abs(a) | Call(_, a) | Factorial(a) => 1 + size(a),
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => 1 + size(a) + size(b),
            CallMulti(_, args) => 1 + args.iter().map(size).sum::<usize>(),
            _ => 1,
        }
    }
    let combined = combine_logs(&e, ctx);
    if size(&combined) < size(&e) {
        combined
    } else {
        e
    }
}
