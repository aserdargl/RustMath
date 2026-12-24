use rustmath_units::{from_siunitx, lookup_atomic_unit, parse_unit, Dimension, Quantity};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1e-300), "{a} != {b}");
}

#[test]
fn a_space_is_a_product_and_never_a_new_unit() {
    let second = parse_unit("m s").unwrap();
    assert_eq!(second.dimension, Dimension::LENGTH.mul(Dimension::TIME));
    assert_eq!(parse_unit("ms").unwrap().dimension, Dimension::TIME);
    for text in ["m s^-2", "m·s⁻²", "m/s^2", "m/s²", "m * s**-2", "m/(s s)", "m s^(-2)"] {
        let unit = parse_unit(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        assert_eq!(unit.dimension, Dimension { length: 1, time: -2, ..Dimension::DIMENSIONLESS }, "{text}");
        close(unit.to_si, 1.0);
    }
}

#[test]
fn prefixes_do_not_hide_named_units() {
    for (text, si, like) in [
        ("mm", 1e-3, "m"), ("µm", 1e-6, "m"), ("μm", 1e-6, "m"), ("dm", 0.1, "m"), ("min", 60.0, "s"),
        ("ft", 0.3048, "m"), ("mol", 1.0, "mol"), ("mmol", 1e-3, "mol"), ("cd", 1.0, "cd"), ("kN", 1e3, "N"),
        ("mN", 1e-3, "N"), ("GPa", 1e9, "Pa"), ("hPa", 100.0, "Pa"), ("mbar", 100.0, "Pa"), ("kWh", 3.6e6, "J"),
        ("MeV", 1.602176634e-13, "J"), ("kΩ", 1e3, "Ohm"), ("µF", 1e-6, "F"), ("mT", 1e-3, "T"), ("t", 1e3, "kg"),
        ("mL", 1e-6, "m^3"), ("mg", 1e-6, "kg"),
    ] {
        let unit = parse_unit(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        close(unit.to_si, si);
        assert_eq!(unit.dimension, parse_unit(like).unwrap().dimension, "{text}");
    }
    for text in ["kkg", "mmm", "kmin", "foo", "m//s", "m^x", "m+s", "W/(m*K", "K^-2147483648", "[m]", "ΔK"] {
        assert!(parse_unit(text).is_err(), "{text}");
    }
}

#[test]
fn temperature_readings_and_differences() {
    close(Quantity::with_unit(20.0, "°C").unwrap().si_value, 293.15);
    close(Quantity::with_unit(20.0, "Δ°C").unwrap().si_value, 20.0);
    close(Quantity::with_unit(9.0, "ΔdegF").unwrap().si_value, 5.0);
    close(Quantity::with_unit(212.0, "degF").unwrap().convert_to("degC").unwrap(), 100.0);
    assert!(lookup_atomic_unit("degC").unwrap().offset_si != 0.0);
    assert_eq!(parse_unit("J/(kg °C)").unwrap().offset_si, 0.0);
}

#[test]
fn every_shown_unit_reads_back() {
    for text in ["kg/(m·s)", "N", "1/(m^2·s)", "W/(m*K)", "kg·m", "F", "Wb", "mol/m^3", "A/m^2"] {
        let unit = parse_unit(text).unwrap();
        let shown = unit.dimension.canonical_si_symbol();
        assert_eq!(parse_unit(&shown).unwrap().dimension, unit.dimension, "{text} -> {shown}");
    }
    assert_eq!(parse_unit("m^2").unwrap().dimension.powf(0.5), Some(Dimension::LENGTH));
    assert_eq!(Dimension::LENGTH.powf(0.5), None);
}

#[test]
fn siunitx_macros() {
    for (source, unit) in [
        (r"\kilo\newton\per\metre\squared", "kN/m^2"), (r"\newton\metre", "N·m"), (r"kN/mm^{2}", "kN/mm^2"),
        (r"m\,s^{-2}", "m·s^-2"), (r"\micro\metre", "µm"), (r"\kilo\Omega", "kΩ"), (r"^\circ C", "°C"),
        (r"\degreeCelsius", "°C"), (r"\mathrm{kg}", "kg"), (r"\Delta\celsius", "Δ°C"), (r"N \cdot m", "N · m"),
    ] {
        assert_eq!(from_siunitx(source), unit, "{source}");
        assert!(parse_unit(unit).is_ok(), "{unit}");
    }
}
