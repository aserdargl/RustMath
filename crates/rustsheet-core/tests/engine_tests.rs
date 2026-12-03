use rustsheet_core::*;

fn assert_num_close(val: &CellValue, expected: f64, eps: f64) {
    match val {
        CellValue::Number(n) => assert!(
            (*n - expected).abs() <= eps,
            "expected {expected} ± {eps}, got {n}"
        ),
        other => panic!("expected Number({expected}), got {other:?}"),
    }
}

#[test]
fn test_a1_and_reference_shifting() {
    assert_eq!(col_to_letters(0), "A");
    assert_eq!(col_to_letters(25), "Z");
    assert_eq!(col_to_letters(26), "AA");
    assert_eq!(letters_to_col("AA"), Some(26));

    let shifted = shift_formula_references("=B2/$J$2 + SUM(A2:A5)", 3, 1);
    assert_eq!(shifted, "=C5/$J$2 + SUM(B5:B8)");
}

#[test]
fn test_turkish_and_english_formulas() {
    let mut wb = Workbook::new("Test");
    wb.set_cell(0, 0, "10");
    wb.set_cell(1, 0, "20");
    wb.set_cell(2, 0, "30");
    wb.set_cell(3, 0, "40");

    wb.set_cell(0, 1, "=TOPLA(A1:A4)");
    wb.set_cell(1, 1, "=FARK(A4, A1)");
    wb.set_cell(2, 1, "=FARK(A1:A4)");
    wb.set_cell(3, 1, "=ORTALAMA(A1:A4)");
    wb.set_cell(4, 1, "=YÜZDE_FARK(A2, A1)");
    wb.set_cell(5, 1, "=EĞER(B1>50, \"OK\", \"LOW\")");
    wb.set_cell(6, 1, "=EĞERHATA(10/0, -1)");

    let s = wb.active();
    assert_num_close(&s.get_value(0, 1), 100.0, 1e-9);
    assert_num_close(&s.get_value(1, 1), 30.0, 1e-9);
    assert_num_close(&s.get_value(2, 1), 30.0, 1e-9);
    assert_num_close(&s.get_value(3, 1), 25.0, 1e-9);
    assert_num_close(&s.get_value(4, 1), 100.0, 1e-9);
    assert_eq!(s.get_value(5, 1), CellValue::Text("OK".into()));
    assert_num_close(&s.get_value(6, 1), -1.0, 1e-9);
}

#[test]
fn test_engineering_functions_slope_r2_trapz_and_cycles() {
    let mut wb = Workbook::new("Eng");
    // y = 2*x + 5 on x = 0, 1, 2, 3
    for i in 0..4 {
        wb.set_cell(i, 0, format!("{i}"));
        wb.set_cell(i, 1, format!("{}", 2 * i + 5));
    }
    wb.set_cell(0, 2, "=SLOPE(B1:B4, A1:A4)");
    wb.set_cell(1, 2, "=INTERCEPT(B1:B4, A1:A4)");
    wb.set_cell(2, 2, "=R2(B1:B4, A1:A4)");
    // Integral of 2x+5 from 0 to 3 = [x^2 + 5x]_0^3 = 9 + 15 = 24
    wb.set_cell(3, 2, "=TRAPZ(A1:A4, B1:B4)");

    // Cycle check
    wb.set_cell(5, 0, "=B6+1");
    wb.set_cell(5, 1, "=A6+1");

    let s = wb.active();
    assert_num_close(&s.get_value(0, 2), 2.0, 1e-9);
    assert_num_close(&s.get_value(1, 2), 5.0, 1e-9);
    assert_num_close(&s.get_value(2, 2), 1.0, 1e-9);
    assert_num_close(&s.get_value(3, 2), 24.0, 1e-9);
    assert_eq!(s.get_value(5, 0), CellValue::Error(CellError::Cycle));
    assert_eq!(s.get_value(5, 1), CellValue::Error(CellError::Cycle));
}

#[test]
fn test_fill_down_undo_redo_and_datenburg_payload() {
    let mut wb = Workbook::new("Ops");
    wb.set_cell(0, 0, "X [mm]");
    wb.set_cell(0, 1, "Y [N]");
    wb.set_cell(1, 0, "1");
    wb.set_cell(2, 0, "2");
    wb.set_cell(1, 1, "=A2*10");

    // Fill numeric series in col A and formula in col B
    wb.fill_down(CellRange::new(CellCoord::new(1, 0), CellCoord::new(4, 0)));
    wb.fill_down(CellRange::new(CellCoord::new(1, 1), CellCoord::new(4, 1)));
    assert_num_close(&wb.active().get_value(4, 0), 4.0, 1e-9);
    assert_num_close(&wb.active().get_value(4, 1), 40.0, 1e-9);

    assert!(wb.undo());
    assert_eq!(wb.active().get_value(4, 1), CellValue::Empty);
    assert!(wb.redo());
    assert_num_close(&wb.active().get_value(4, 1), 40.0, 1e-9);

    let payload = wb.active_to_datenburg_payload();
    assert_eq!(payload.rows, 4);
    assert_eq!(payload.columns[0].title, "X");
    assert_eq!(payload.columns[0].unit, "mm");
}

#[test]
fn test_demo_workbook_and_chart_evaluation() {
    let wb = Workbook::engineering_demo();
    assert_eq!(wb.sheets.len(), 2);
    assert!(!wb.charts.is_empty());

    // Stress at row 2 (strain 0.5%, force 420N / 100mm2 = 4.2 MPa) and row 3 (855N / 100 = 8.55 MPa)
    assert_num_close(&wb.sheets[0].get_value(2, 2), 4.2, 1e-6);
    assert_num_close(&wb.sheets[0].get_value(3, 2), 8.55, 1e-6);
    assert_num_close(&wb.sheets[0].get_value(5, 9), 28.2, 1e-6); // MAX stress = 2820/100
    assert_num_close(&wb.sheets[0].get_value(6, 9), 28.2, 1e-6); // FARK(C2:C13) = 28.2 - 0

    let mut spec = wb.charts[0].clone();
    spec.trendline = TrendlineKind::Linear;
    let eval = evaluate_chart(&wb, &spec).expect("chart evaluates");
    assert_eq!(eval.series.len(), 2);
    assert_eq!(eval.series[0].points.len(), 12);
    assert!(eval.series[0].trendline.is_some());

    let svg = render_chart_svg(&eval, &spec, 640.0, 400.0);
    assert!(svg.starts_with("<svg"));
    assert!(svg.contains("</svg>"));
}

#[test]
fn test_rustmech_doe_full_factorial_lhs_taguchi_and_rsm() {
    // 1. Explicit numbers with Turkish decimal commas & semicolons
    let nums = parse_explicit_numbers("0,5; 1,25; 2,5", false).expect("parse semicolon");
    assert_eq!(nums, vec![0.5, 1.25, 2.5]);

    // 2. Full Factorial (3 types x 3 solid fractions x 3 cell sizes = 27)
    let cfg = DoeConfig::preset_rustmech_tpms();
    let mat = generate_doe_matrix(&cfg).expect("full factorial");
    assert_eq!(mat.rows.len(), 27);
    assert!(!mat.has_duplicate_names);

    // Convert to live sheet and evaluate summary formulas
    let sheet = mat.to_sheet("TPMS Matrisi", true);
    let mut wb = Workbook::new("DoE");
    wb.add_existing_sheet(sheet);
    // Solid fraction is col 5 (Run=0, Std=1, Name=2, Rep=3, Type=4, SolidFrac=5)
    // Mean of [15, 25, 35] repeated evenly = 25.0
    assert_num_close(&wb.active().get_value(29, 5), 25.0, 1e-6);
    // Diff (Max - Min) = 35 - 15 = 20.0 (at row 29 + 4 = 33)
    assert_num_close(&wb.active().get_value(33, 5), 20.0, 1e-6);

    // 3. LHS (3 geometries x 20 samples = 60, deterministic across runs)
    let cfd = DoeConfig::preset_rustmech_cfd();
    let lhs1 = generate_doe_matrix(&cfd).expect("lhs 1");
    let lhs2 = generate_doe_matrix(&cfd).expect("lhs 2");
    assert_eq!(lhs1.rows.len(), 60);
    assert_eq!(lhs1.rows[7].values, lhs2.rows[7].values);

    // 4. CCD (3 numeric factors => 2^3 + 2*3 + 4 = 18)
    let rsm = DoeConfig::preset_process_rsm();
    let ccd = generate_doe_matrix(&rsm).expect("ccd");
    assert_eq!(ccd.rows.len(), 18);

    // 5. Box-Behnken (3 numeric factors => 3*4 + 4 = 16)
    let mut bbd_cfg = rsm.clone();
    bbd_cfg.method = DoeMethod::BoxBehnken;
    let bbd = generate_doe_matrix(&bbd_cfg).expect("bbd");
    assert_eq!(bbd.rows.len(), 16);

    // 6. Taguchi L9 (3 factors x 3 levels => 9)
    let mut l9_cfg = rsm;
    l9_cfg.method = DoeMethod::TaguchiL9;
    let l9 = generate_doe_matrix(&l9_cfg).expect("l9");
    assert_eq!(l9.rows.len(), 9);
}

#[test]
fn test_cross_matrix_flatten_sheet_export_and_chart() {
    // 1. Coordinate template: 2x3 => x1y1, x1y2, x1y3, x2y1, x2y2, x2y3
    let tpl = CrossMatrix::coordinate_template(2, 3);
    let by_x = tpl.flatten(FlattenOrder::ByXThenY, true);
    assert_eq!(by_x.len(), 6);
    assert_eq!(by_x[0].coord_tag, "x1y1");
    assert_eq!(by_x[1].coord_tag, "x1y2");
    assert_eq!(by_x[2].coord_tag, "x1y3");
    assert_eq!(by_x[3].coord_tag, "x2y1");

    let by_y = tpl.flatten(FlattenOrder::ByYThenX, true);
    assert_eq!(by_y[0].coord_tag, "x1y1");
    assert_eq!(by_y[1].coord_tag, "x2y1");
    assert_eq!(by_y[2].coord_tag, "x1y2");

    // 2. Engineering example -> list sheet with live summary formulas & multi-series chart
    let mut mat = CrossMatrix::engineering_example();
    mat.cells[1][2].clear(); // leave one cell empty
    let filtered = mat.flatten(FlattenOrder::ByXThenY, true);
    assert_eq!(filtered.len(), 8); // 9 - 1 empty

    let mut wb = Workbook::new("Cross");
    let list_sheet = mat.to_list_sheet("X-Y Listesi", FlattenOrder::ByXThenY, true, true);
    wb.add_existing_sheet(list_sheet);
    // Row 1..=8 have values; row 10 is TOPLAM, row 11 is ORTALAMA
    let sum_expected = 120.5 + 110.2 + 98.4 + 240.1 + 215.8 + 385.0 + 350.4 + 312.7;
    assert_num_close(&wb.active().get_value(10, 4), sum_expected, 1e-6);

    // 3. Matrix sheet (each X as its own series over Y) + live chart
    let full_mat = CrossMatrix::engineering_example();
    let series_sheet = full_mat.to_matrix_sheet("X Serileri", FlattenOrder::ByXThenY);
    let idx = wb.add_existing_sheet(series_sheet);
    let sname = wb.sheets[idx].name.clone();
    let chart_spec = full_mat.build_chart_for_matrix_sheet(&sname, FlattenOrder::ByXThenY);
    let eval = evaluate_chart(&wb, &chart_spec).expect("multi-series chart evaluates");
    assert_eq!(eval.series.len(), 3); // 3 X levels = 3 curves across Y!
    assert_eq!(eval.series[0].points.len(), 3);

    // 4. Import back from an Excel sheet range
    let raw_sheet = full_mat.to_matrix_sheet("Ham Matris", FlattenOrder::ByYThenX);
    let imported = CrossMatrix::from_sheet_range(
        &raw_sheet,
        CellRange::new(CellCoord::new(0, 0), CellCoord::new(3, 3)),
    )
    .expect("import 2D range");
    assert_eq!(imported.x_values, vec!["15", "25", "35"]);
    assert_eq!(imported.cells[0][0], "120.5");
}

