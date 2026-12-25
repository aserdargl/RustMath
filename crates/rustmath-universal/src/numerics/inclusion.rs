use super::*;
// Interval Newton in 1D and a preconditioned Krawczyk inclusion in nD.
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let &[src, spec] = args else {
        return Err(syntax());
    };
    let (vars, b) = bounds(spec)?;
    let n = b.len();
    let fs = src
        .split(';')
        .map(|s| Tape::new(s, &vars))
        .collect::<Run<Vec<_>>>()?;
    if fs.len() != n || b.iter().any(|x| x.lo >= x.hi) || op == "newton" && n != 1 {
        return Err(syntax());
    }
    let center = b.iter().map(|x| point(x.midpoint())).collect::<Vec<_>>();
    let f = fs
        .iter()
        .map(|f| Ok(f.interval(&center, None)?.0))
        .collect::<Run<Vec<_>>>()?;
    let jac = fs
        .iter()
        .map(|f| {
            (0..n)
                .map(|i| Ok(f.interval(&b, Some(i))?.1))
                .collect::<Run<Vec<_>>>()
        })
        .collect::<Run<Vec<_>>>()?;
    let mut image = vec![];
    let mut contraction = 0f64;
    if op == "newton" {
        image.push(checked(
            center[0].sub(f[0].checked_div(jac[0][0]).ok_or_else(failed)?),
        )?);
    } else {
        let m = rm::Matrix::new(
            jac.iter()
                .map(|row| row.iter().map(I::midpoint).collect())
                .collect(),
        )
        .and_then(|m| m.inverse())
        .map_err(|_| failed())?;
        for (i, r) in m.data.iter().enumerate() {
            let mut y = center[i];
            for (k, &c) in r.iter().enumerate() {
                y = checked(y.sub(checked(point(c).mul(f[k]))?))?
            }
            let mut norm = 0f64;
            for j in 0..n {
                let mut w = point(if i == j { 1. } else { 0. });
                for (k, &c) in r.iter().enumerate() {
                    w = checked(w.sub(checked(point(c).mul(jac[k][j]))?))?
                }
                norm = (norm + w.abs().hi).next_up();
                y = checked(y.add(checked(w.mul(checked(b[j].sub(center[j]))?))?))?;
            }
            contraction = contraction.max(norm);
            image.push(y)
        }
    }
    if contraction >= 1.
        || image
            .iter()
            .zip(&b)
            .any(|(y, x)| y.lo <= x.lo || y.hi >= x.hi)
    {
        return Err(failed());
    }
    a.variables = vars;
    rows(a, image.iter().map(|v| vec![v.lo, v.hi]).collect(), op)?;
    a.step("Görüntü başlangıç kutusunun içinde, tek kök");
    a.evidence = Evidence::Certified;
    Ok(())
}
