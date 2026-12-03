pub mod cell;
pub mod chart;
pub mod cross_matrix;
pub mod doe;
pub mod formula;
pub mod workbook;

pub use cell::{
    adjust_formula_for_structure, col_to_letters, format_number, letters_to_col, parse_a1,
    parse_a1_range, parse_literal_value, shift_formula_references, Cell, CellAlign, CellCoord,
    CellError, CellRange, CellStyle, CellValue, NumberFormat, ParsedCellRef,
};
pub use chart::{
    compute_trendline, evaluate_chart, render_chart_svg, ChartKind, ChartSeriesSpec, ChartSpec,
    EvaluatedChart, EvaluatedSeries, TrendlineKind, TrendlineResult, CHART_PALETTE,
};
pub use cross_matrix::{CrossMatrix, FlattenOrder, FlattenedEntry};
pub use doe::{
    generate_doe_matrix, parse_explicit_numbers, DoeConfig, DoeFactor, DoeMatrix, DoeMethod,
    DoeResponseColumn, DoeRow, DoeValue, FactorKind, NumericLevelMode, MAX_DOE_ROWS,
};
pub use formula::{
    collect_dependencies, eval_formula, parse_formula, FormulaExpr, FunctionDoc, ValueProvider,
    FUNCTION_CATALOG,
};
pub use workbook::{
    header_cell_style, parse_delimited_rows, summary_cell_style, AxisRole, ColumnMeta,
    DatenburgColumnPayload, DatenburgTablePayload, SelectionStats, Sheet, Workbook,
    DEFAULT_COLS, DEFAULT_COL_WIDTH, DEFAULT_ROWS, DEFAULT_ROW_HEIGHT,
};
