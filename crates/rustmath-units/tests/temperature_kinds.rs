use rustmath_units::Quantity;

#[test]
fn readings_and_differences_cannot_be_interchanged() {
    for (point, delta) in [
        ("°F", "Δ°C"),
        ("°C", "Δ°F"),
        ("degC", "∆degF"),
        ("℉", "delta_degC"),
        ("℃", "(Δ°F)"),
    ] {
        for (from, to) in [(point, delta), (delta, point)] {
            let value = Quantity::with_unit(10.0, from).unwrap();
            assert!(value.convert_to(to).is_err(), "{from} to {to}");
        }
    }
}

#[test]
fn matching_scales_and_kelvin_still_convert() {
    for (from, to, expected) in [
        ("Δ°C", "Δ°F", 18.0),
        ("°C", "°F", 50.0),
        ("°C", "K", 283.15),
        ("Δ°C", "K", 10.0),
        ("K", "Δ°C", 10.0),
        ("K", "°C", -263.15),
    ] {
        let result = Quantity::with_unit(10.0, from)
            .unwrap()
            .convert_to(to)
            .unwrap();
        assert!((result - expected).abs() < 1e-10, "{from} to {to}");
    }
}
