use rustmath_core::{cursor::Cursor, evaluation_scope::Scope, unit_text, Node};
use rustmath_editor::MathEditor;

fn typed(text: &str) -> MathEditor {
    let mut editor = MathEditor::new();
    for c in text.chars() {
        editor.insert_char(c);
    }
    editor
}

fn value(editor: &MathEditor) -> String {
    let source = rustmath_core::to_unicode_plain(&editor.root);
    let (value, _, error, _) = Scope::default().evaluate_editor(0, &source, Some(&editor.root));
    if error.is_empty() { value } else { format!("!{error}") }
}

#[test]
fn a_bracket_after_a_number_opens_the_box() {
    for (keys, latex, want) in [
        ("300[mm^2]", r"300\,\unit{mm^2}", "300 mm^2"),
        ("300[mm^2 +1[cm^2]", r"300\,\unit{mm^2}+1\,\unit{cm^2}", "4e-4 m^2"),
        ("12[kN]*2", r"12\,\unit{kN}\cdot2", "24 kN"),
        ("5[N*m]", r"5\,\unit{N·m}", "5 N·m"),
        ("9[m/s^2*kg]", r"9\,\unit{m/s^2·kg}", "9 m/s^2·kg"),
        ("3[min]", r"3\,\unit{min}", "3 min"),
        ("20[°C]", r"20\,\unit{°C}", "20 °C"),
        ("1500[m]->[km]", r"1500\,\unit{m}\to\,\unit{km}", "1.5 km"),
    ] {
        let editor = typed(keys);
        assert_eq!(editor.to_latex().replace(r"\to ", r"\to"), latex, "{keys}");
        assert_eq!(value(&editor), want, "{keys}");
    }
}

#[test]
fn a_bracket_elsewhere_stays_a_bracket() {
    let editor = typed("x[m]");
    assert!(matches!(editor.root.nodes[1], Node::Delimiter { .. }), "{:?}", editor.root);
}

#[test]
fn the_box_can_be_edited_and_undone() {
    let mut editor = typed("7[kN");
    assert!(editor.is_inside_unit());
    editor.backspace();
    editor.insert_char('g');
    let Node::Styled { body, .. } = &editor.root.nodes[1] else { panic!() };
    assert_eq!(unit_text(body), "kg");
    editor.insert_char(']');
    assert!(!editor.is_inside_unit());
    editor.insert_char('+');
    editor.insert_char('m');
    assert_eq!(editor.to_latex(), r"7\,\unit{kg}+m");
    assert!(editor.undo() && editor.undo());
    assert_eq!(editor.to_latex(), r"7\,\unit{kg}");
    editor.set_cursor(Cursor::new(Default::default(), 2));
    assert!(value(&typed("7[")).contains("Birim kutusu boş"));
}
