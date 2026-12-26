//! Bounded Turkish / English word problems. Each law is a product y = a*b.
use super::*;
use rm::units::{Dimension, Quantity, parse_unit};
struct Law {
    names: [&'static str; 3],
    units: [&'static str; 3],
}
const LAWS: &[Law] = &[
    Law {
        names: ["s", "v", "t"],
        units: ["m", "m/s", "s"],
    },
    Law {
        names: ["F", "m", "a"],
        units: ["N", "kg", "m/s^2"],
    },
    Law {
        names: ["V", "I", "R"],
        units: ["V", "A", "Ohm"],
    },
    Law {
        names: ["P", "V", "I"],
        units: ["W", "V", "A"],
    },
    Law {
        names: ["E", "P", "t"],
        units: ["J", "W", "s"],
    },
    Law {
        names: ["E", "F", "s"],
        units: ["J", "N", "m"],
    },
    Law {
        names: ["m", "rho", "volume"],
        units: ["kg", "kg/m^3", "m^3"],
    },
    Law {
        names: ["F", "p", "area"],
        units: ["N", "Pa", "m^2"],
    },
];
fn lower(s: &str) -> String {
    s.replace(['İ', 'I'], "i").to_lowercase()
}
pub(super) fn recognizes(s: &str) -> bool {
    let t = lower(s);
    !t.starts_with("ask(")
        && !t.contains('(')
        && t.split_whitespace().count() > 1
        && [
            "kaç",
            "nedir",
            "bulunuz",
            "how ",
            "what ",
            "find ",
            "calculate ",
            "hesapla",
            "ne kadar",
        ]
        .iter()
        .any(|w| t.contains(w))
}
fn unit(w: &str) -> Option<&str> {
    let s = match w {
        "km/saat" | "km/sa" | "kmph" | "kph" => "km/h",
        "kilometre" | "kilometres" | "kilometers" | "kilometer" => "km",
        "metre" | "metres" | "meters" | "meter" => "m",
        "hour" | "hours" | "hrs" | "saat" | "saatte" => "h",
        "minutes" | "minute" | "dakika" | "dk" => "min",
        "seconds" | "second" | "saniye" | "sn" | "sec" => "s",
        "kilogram" | "kilograms" => "kg",
        "newtons" | "newton" => "N",
        "ohm" | "ohms" | "Ω" => "Ohm",
        "volts" | "volt" => "V",
        "amperes" | "amper" | "amps" => "A",
        "joules" | "joule" => "J",
        "watts" | "watt" => "W",
        "m/s²" => "m/s^2",
        "cm²" => "cm^2",
        "cm³" => "cm^3",
        "m²" => "m^2",
        "m³" => "m^3",
        "kg/m³" => "kg/m^3",
        _ if [
            "m", "cm", "mm", "km", "s", "h", "min", "m/s", "km/h", "m/s^2", "kg", "g", "N", "kN",
            "V", "mV", "A", "mA", "Ohm", "kOhm", "W", "kW", "J", "kJ", "Pa", "kPa", "MPa", "m^2",
            "cm^2", "m^3", "L", "kg/m^3",
        ]
        .contains(&w) =>
        {
            w
        }
        _ => return None,
    };
    Some(s)
}
fn keyword(s: &str) -> Option<&'static str> {
    Some(match s {
        "far" | "distance" | "yol" | "mesafe" | "mesafeyi" => "m",
        "fast" | "speed" | "velocity" | "hız" | "hızı" => "m/s",
        "long" | "time" | "süre" | "süresi" => "s",
        "mass" | "kütle" | "kütlesi" => "kg",
        "force" | "kuvvet" | "kuvveti" => "N",
        "acceleration" | "ivme" | "ivmesi" => "m/s^2",
        "voltage" | "gerilim" | "gerilimi" => "V",
        "current" | "akım" | "akımı" => "A",
        "resistance" | "direnç" | "direnci" => "Ohm",
        "power" | "güç" | "gücü" => "W",
        "energy" | "work" | "enerji" | "iş" => "J",
        "pressure" | "basınç" | "basıncı" => "Pa",
        "area" | "alan" | "alanı" => "m^2",
        "volume" | "hacim" | "hacmi" => "m^3",
        "density" | "yoğunluk" | "yoğunluğu" => "kg/m^3",
        _ => return None,
    })
}
fn dim(u: &str) -> Run<Dimension> {
    parse_unit(u)
        .map(|d| d.dimension)
        .map_err(|s| fail(Reason::Domain, s))
}
fn missing() -> Fault {
    fail(
        Reason::MissingParameter,
        "Eksik bilgi / missing quantity or target",
    )
}
fn ambiguous() -> Fault {
    fail(
        Reason::Contradiction,
        "Belirsiz veya çelişkili veri / ambiguous or conflicting data",
    )
}
fn tokenize(s: &str) -> Vec<String> {
    let mut text = String::new();
    let chars: Vec<_> = s.chars().collect();
    for (i, &c) in chars.iter().enumerate() {
        let prev = i
            .checked_sub(1)
            .and_then(|j| chars.get(j))
            .is_some_and(char::is_ascii_digit);
        let next = chars.get(i + 1).is_some_and(char::is_ascii_digit);
        if prev && c.is_alphabetic() {
            text.push(' ')
        }
        text.push(match c {
            ',' | '.' if prev && next => '.',
            '?' | '!' | ',' | '.' | ';' | ':' | '=' => ' ',
            _ => c,
        })
    }
    text.replace("kilometres per hour", "km/h")
        .replace("kilometers per hour", "km/h")
        .replace("km per hour", "km/h")
        .replace("meters per second", "m/s")
        .replace("kilometre/saat", "km/h")
        .split_whitespace()
        .map(str::to_owned)
        .collect()
}

fn number(a: &mut Answer, y: f64, u: &str) -> Run {
    if !y.is_finite() {
        return Err(fail(Reason::Domain, "Nonfinite answer"));
    }
    a.value = Some(y);
    if !u.is_empty() {
        a.unit = Some(u.into())
    }
    let result = format!("{} {u}", rm::units::format_value(y))
        .trim()
        .to_string();
    a.step(&result);
    a.success(result, Evidence::Numeric);
    Ok(())
}
fn arithmetic(q: &Request, a: &mut Answer) -> Run<bool> {
    let s = &q.input;
    let mut text = lower(s.trim().trim_end_matches(['?', '.']));
    for prefix in ["what is ", "calculate ", "hesapla "] {
        if let Some(rest) = text.strip_prefix(prefix) {
            text = rest.trim().to_owned();
            break;
        }
    }
    for suffix in [" kaçtır", " kaç", " nedir"] {
        if let Some(rest) = text.strip_suffix(suffix) {
            text = rest.trim().to_owned();
            break;
        }
    }
    for (word, sym) in [
        (" plus ", "+"),
        (" artı ", "+"),
        (" minus ", "-"),
        (" eksi ", "-"),
        (" times ", "*"),
        (" çarpı ", "*"),
        (" divided by ", "/"),
        (" bölü ", "/"),
    ] {
        text = text.replace(word, sym)
    }
    if text.is_empty()
        || !text
            .chars()
            .all(|c| c.is_ascii_digit() || ".+-*/^() ".contains(c))
    {
        return Ok(false);
    }
    let e = parse(&text)?;
    a.step(&text);
    let request = Request {
        input: text,
        digits: q.digits,
        ..Default::default()
    };
    analysis::scalar(&e, &request, a)?;
    a.step(a.result.clone());
    Ok(true)
}
pub(super) fn answer(q: &Request, a: &mut Answer) -> Run {
    let s = &q.input;
    if linear(s, a)? || arithmetic(q, a)? {
        return Ok(());
    }
    let mut tokens = tokenize(s);
    // Turkish rates can precede the numeral ("saatte 80 km").
    for triple in tokens
        .windows(3)
        .enumerate()
        .filter_map(|(i, w)| {
            (lower(&w[0]) == "saatte" && w[1].parse::<f64>().is_ok() && unit(&w[2]) == Some("km"))
                .then_some(i)
        })
        .collect::<Vec<_>>()
    {
        tokens[triple].clear();
        tokens[triple + 2] = "km/h".into();
    }
    let mut known = vec![];
    let mut targets = vec![];
    let mut hints = vec![];
    let mut i = 0;
    let en = lower(s)
        .split_whitespace()
        .any(|v| matches!(v, "what" | "how" | "calculate" | "find"));
    while i < tokens.len() {
        let w = &tokens[i];
        if let Ok(v) = w.parse::<f64>() {
            if !v.is_finite() {
                return Err(ambiguous());
            }
            let u = tokens
                .get(i + 1)
                .and_then(|w| unit(w))
                .ok_or_else(missing)?;
            let q = Quantity::with_unit(v, u).map_err(|s| fail(Reason::Domain, s))?;
            if let Some(prev) = known
                .iter_mut()
                .find(|k: &&mut Quantity| k.dimension == q.dimension)
            {
                // Merge only adjacent, descending time units within one duration.
                let left = if i > 0 && matches!(tokens[i - 1].as_str(), "and" | "ve") {
                    i - 1
                } else {
                    i
                };
                if q.dimension != Dimension::TIME
                    || left < 2
                    || tokens[left - 2].parse::<f64>().is_err()
                    || !matches!(
                        (unit(&tokens[left - 1]), u),
                        (Some("h"), "min" | "s") | (Some("min"), "s")
                    )
                    || prev.si_value < 0.
                    || v < 0.
                    || v >= 60.
                {
                    return Err(ambiguous());
                }
                prev.si_value += q.si_value;
                prev.display_unit = Some("s".into());
                a.step(format!("{} s", prev.si_value));
            } else {
                known.push(q)
            }
            i += 2;
            continue;
        }
        // An initial English article is not a request for amperes.
        if i == 0 && en && w == "A" {
            i += 1;
            continue;
        }
        if let Some(u) = unit(w) {
            targets.push(u)
        } else if let Some(u) = keyword(&lower(w)) {
            hints.push(u)
        } else if w.chars().any(|v| v.is_ascii_digit()) {
            return Err(ambiguous());
        }
        i += 1;
    }
    if known.len() > 2 {
        return Err(ambiguous());
    }
    if let ([q], [to]) = (known.as_slice(), targets.as_slice())
        && q.dimension == dim(to)?
        && hints.iter().all(|u| dim(u).ok() == Some(q.dimension))
    {
        let value = q.convert_to(to).map_err(|msg| fail(Reason::Domain, msg))?;
        a.step(q.format_pretty());
        return number(a, value, to);
    }
    if known.len() < 2 {
        return Err(missing());
    }
    let have = |d| known.iter().any(|q| q.dimension == d);
    let mut target = None;
    let explicit = targets.len();
    for (i, u) in targets.into_iter().chain(hints).enumerate() {
        let d = dim(u)?;
        if have(d) {
            continue;
        }
        if let Some((old, prev)) = target {
            if prev != d {
                return Err(ambiguous());
            }
            if i < explicit && old != u {
                return Err(ambiguous());
            }
        } else {
            target = Some((u, d))
        }
    }
    let (requested, d) = target.ok_or_else(missing)?;
    let mut matches = vec![];
    for law in LAWS {
        let dims = law.units.iter().map(|s| dim(s)).collect::<Run<Vec<_>>>()?;
        if let Some(idx) = dims.iter().position(|v| *v == d)
            && dims.iter().all(|&v| v == d || have(v))
        {
            matches.push((law, idx, dims))
        }
    }
    if matches.is_empty() {
        return Err(fail(
            Reason::UnsupportedForm,
            "No matching physical relation / uygun bağıntı yok",
        ));
    }
    if matches.len() != 1 {
        return Err(ambiguous());
    }
    let (law, idx, dims) = matches.remove(0);
    let [y, b, c] = law.names;
    let mut values = [0.; 3];
    for (j, name) in law.names.iter().enumerate() {
        if j == idx {
            continue;
        }
        let q = known
            .iter()
            .find(|q| q.dimension == dims[j])
            .ok_or_else(missing)?;
        values[j] = q.si_value;
        let assignment = q.format_pretty();
        a.assignments.insert(name.to_string(), assignment.clone());
        a.step(format!(
            "{name} = {assignment} = {} {}",
            q.si_value, law.units[j]
        ))
    }
    let name = law.names[idx];
    a.variables = vec![name.to_owned()];
    a.variable = name.to_owned();
    a.step(if en {
        "Use SI units"
    } else {
        "SI birimleriyle hesapla"
    });
    a.step(format!("{y} = {b} * {c}"));
    let (l, op, r) = match idx {
        0 => (1, "*", 2),
        1 => (0, "/", 2),
        _ => (0, "/", 1),
    };
    if idx != 0 && values[r] == 0. {
        return Err(if values[l] == 0. {
            missing()
        } else {
            ambiguous()
        });
    }
    let value = if idx == 0 {
        values[l] * values[r]
    } else {
        values[l] / values[r]
    };
    a.step(format!(
        "{name} = {} {op} {} = {value} {}",
        values[l], values[r], law.units[idx]
    ));
    let mut to = requested;
    if requested == "m"
        && tokens.iter().all(|w| unit(w) != Some("m"))
        && known
            .iter()
            .any(|q| q.display_unit.as_deref() == Some("km/h"))
    {
        to = "km"
    }
    let final_value = Quantity::with_unit(value, law.units[idx])
        .and_then(|q| q.convert_to(to))
        .map_err(|s| fail(Reason::Domain, s))?;
    number(a, final_value, to)
}

// Explicit templates only. The unknown occurs exactly once.
fn linear(s: &str, a: &mut Answer) -> Run<bool> {
    let text = lower(s.trim().trim_end_matches(['?', '.'])).replace(". ", " ");
    let words = text.split_whitespace().collect::<Vec<_>>();
    let (factor, sign, offset, rhs, rest) = match words.as_slice() {
        ["twice", "a", "number", op, b, "equals", c, rest @ ..] => ("2", *op, *b, *c, rest),
        ["a", "number", op, b, "equals", c, rest @ ..] => ("1", *op, *b, *c, rest),
        [k, "times", "a", "number", op, b, "equals", c, rest @ ..] => (*k, *op, *b, *c, rest),
        ["bir", "sayının", k, "katının", b, op, c, rest @ ..] => (*k, *op, *b, *c, rest),
        _ => return Ok(false),
    };
    let sign = match sign {
        "plus" | "fazlası" => 1.,
        "minus" | "eksiği" => -1.,
        _ => return Err(ambiguous()),
    };
    if rest.iter().any(|w| w.chars().any(|c| c.is_ascii_digit())) {
        return Err(ambiguous());
    }
    let k = numerics::num(factor)?;
    let b = numerics::num(offset)? * sign;
    let c = numerics::num(rhs)?;
    if k == 0. {
        return Err(if b == c { missing() } else { ambiguous() });
    }
    a.variable = "x".into();
    a.variables = vec!["x".into()];
    a.step(format!("{k} * x + ({b}) = {c}"));
    a.step(format!("x = ({c} - ({b})) / {k}"));
    number(a, (c - b) / k, "")?;
    Ok(true)
}
