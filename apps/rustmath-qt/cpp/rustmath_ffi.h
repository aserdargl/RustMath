#pragma once
#include <stddef.h>
#include <stdint.h>
#ifndef __cplusplus
#include <stdbool.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct RustMathEngine RustMathEngine;

typedef struct RmImage {
    uint32_t px_w;
    uint32_t px_h;
    float logical_w;
    float logical_h;
    float pad;
    float caret_x;
    float caret_y;
    float caret_h;
    int32_t has_caret;
    uint8_t* rgba;
    size_t len;
} RmImage;

// Entry point implemented in C++
int rustmath_qt_run_app(RustMathEngine* engine);
void* rustmath_qt_create_studio(RustMathEngine* engine, void* parent, void* settings);
void rustmath_qt_save_studio(void* studio);
void rm_drop_studio_engine(RustMathEngine* engine);
void rm_bind_worksheet_row(RustMathEngine* e, size_t row, const char* id);
char* rm_studio_session(const RustMathEngine* engine);
// Significant digits of displayed results, 0 = automatic. Stored values stay unrounded.
void rm_set_result_digits(RustMathEngine* engine, int32_t digits);
char* rm_sheet_badges(const RustMathEngine* engine);
int32_t rm_restore_studio_session(RustMathEngine* engine, const char* json);

// Memory helpers
void rm_free_str(char* s);
// Null requests return the operation catalog. Release the JSON result with rm_free_str.
char* rm_engineering(const char* request);
void rm_free_image(RmImage img);

// Sheets
int32_t rm_sheet_count(const RustMathEngine* e);
int32_t rm_active_sheet(const RustMathEngine* e);
void rm_set_active_sheet(RustMathEngine* e, int32_t idx);
char* rm_sheet_name(const RustMathEngine* e, int32_t idx);
void rm_set_sheet_name(RustMathEngine* e, int32_t idx, const char* name);
int32_t rm_sheet_is_lean(const RustMathEngine* e, int32_t idx);
int32_t rm_add_sheet(RustMathEngine* e, int32_t is_lean);
int32_t rm_delete_sheet(RustMathEngine* e, int32_t idx);
int32_t rm_duplicate_sheet(RustMathEngine* e, int32_t idx);
void rm_set_sheet_lean(RustMathEngine* e, int32_t idx, int32_t is_lean);

// Rows
int32_t rm_row_height(const RustMathEngine* e, int32_t row);
void rm_set_row_height(RustMathEngine* e, int32_t row, int32_t height);
int32_t rm_row_count(const RustMathEngine* e);
int32_t rm_active_row(const RustMathEngine* e);
void rm_set_active_row(RustMathEngine* e, int32_t idx);
int32_t rm_row_is_note(const RustMathEngine* e, int32_t row);
char* rm_row_note_text(const RustMathEngine* e, int32_t row);
void rm_set_row_note_text(RustMathEngine* e, int32_t row, const char* text);
char* rm_row_latex(const RustMathEngine* e, int32_t row);
void rm_set_row_latex(RustMathEngine* e, int32_t row, const char* latex);
int32_t rm_add_row_after(RustMathEngine* e, int32_t after_idx, const char* latex);
int32_t rm_add_note_after(RustMathEngine* e, int32_t after_idx, const char* text);
void rm_delete_row(RustMathEngine* e, int32_t row);
void rm_duplicate_row(RustMathEngine* e, int32_t row);
void rm_swap_rows(RustMathEngine* e, int32_t a, int32_t b);

// WYSIWYG editing & rendering
RustMathEngine* rm_create_formula_engine(const char* source);
void rm_row_select_all(RustMathEngine* e, int32_t row);
char* rm_math_payload(RustMathEngine* e, int32_t row, bool selection, bool cut);
bool rm_paste_math(RustMathEngine* e, int32_t row, const char* json);
void rm_row_paste(RustMathEngine* e, int32_t row, const char* text);
RmImage rm_render_canvas_layout(const char* json, float scale, int32_t dark);
RmImage rm_render_row_image(const RustMathEngine* e, int32_t row, float font_px, float scale, int32_t dark, int32_t show_caret);
uint64_t rm_formula_font_revision(const RustMathEngine* e);
RmImage rm_render_input_name(const RustMathEngine* e, const char* name, float font_px, float max_w, float max_h, float scale, int32_t dark);
RmImage rm_render_math_tile(const char* json, float font_px, float max_w, float max_h, float scale, int32_t dark);
void rm_row_insert_text(RustMathEngine* e, int32_t row, const char* text);
int32_t rm_row_in_command_mode(const RustMathEngine* e, int32_t row);
// key_code: 1=Backspace, 2=Delete, 3=Left, 4=Right, 5=Up, 6=Down, 7=Home, 8=End, 9=Tab, 10=ShiftTab, 11=Enter, 12=Escape
void rm_row_key(RustMathEngine* e, int32_t row, int32_t key_code, int32_t shift);
void rm_row_click(RustMathEngine* e, int32_t row, float lx, float ly, float font_px, int32_t shift);
// tool_kind: 0=Template, 1=Command, 2=Sup, 3=Sub, 4=Delim(0=Paren,1=Bracket,2=Brace), 5=Matrix(r,c)
void rm_insert_tool(RustMathEngine* e, int32_t tool_kind, const char* arg, int32_t p1, int32_t p2);
int32_t rm_can_undo(const RustMathEngine* e);
int32_t rm_can_redo(const RustMathEngine* e);
void rm_undo(RustMathEngine* e);
void rm_redo(RustMathEngine* e);
char* rm_row_eval_badge(const RustMathEngine* e, int32_t row, int32_t* out_is_symbolic);

// Variables (Numeric + Symbolic)
int32_t rm_var_count(const RustMathEngine* e);
char* rm_var_name(const RustMathEngine* e, int32_t idx);
int32_t rm_var_is_symbolic(const RustMathEngine* e, const char* name);
double rm_var_numeric(const RustMathEngine* e, const char* name);
char* rm_var_symbolic_expr(const RustMathEngine* e, const char* name);
void rm_var_set_numeric(RustMathEngine* e, const char* name, double val);
void rm_var_set_symbolic(RustMathEngine* e, const char* name, const char* expr);
void rm_var_toggle_mode(RustMathEngine* e, const char* name);
void rm_var_add(RustMathEngine* e, const char* name, int32_t is_sym, const char* value_or_expr);
void rm_var_remove(RustMathEngine* e, const char* name);
void rm_insert_var_name(RustMathEngine* e, const char* name);

// CAS (0=Simplify, 1=Diff, 2=Integrate, 3=Solve, 4=Limit, 5=Taylor, 6=StepsDiff, 7=StepsSimp, 8=Grad, 9=Roots, 10=Factor, 11=Expand, 12=PartialFrac, 13=VerifySteps, 14=Inequality, 15=Laurent, 16=Hessian, 17=Laplacian, 18=MatrixInfo, 19=OdeRk45, 20=Interval, 21=Jacobian, 22=DivCurl, 23=Decompose, 24=Statistics, 25=Together, 26=SymbolicOde, 27=OdeSeries, 28=Pde, 29=Laplace, 30=InvLaplace, 31=Fourier, 32=InvFourier, 33=ZTransform, 34=InvZ, 35=Mellin, 36=Hankel, 37=ClosedForm, 38=MatrixProgram, 39=Sets, 40=CertifiedDigits)
char* rm_math_text(const char* json);
char* rm_cas_math(RustMathEngine* e, int32_t op_id, char** out_math, char** out_steps);
char* rm_cas_math_with_options(
    RustMathEngine* e, int32_t op_id,
    const char* var_name, const char* point_spec,
    int32_t taylor_order, int32_t assumption_mode,
    char** out_math, char** out_steps);
int32_t rm_row_inline_cas(RustMathEngine* e, int32_t row, int32_t mode);
char* rm_row_dependencies(const RustMathEngine* e, int32_t row);

// Lean 4
char* rm_row_lean_code(const RustMathEngine* e, int32_t row);
void rm_set_row_lean_code(RustMathEngine* e, int32_t row, const char* code);
void rm_refresh_row_lean_code(RustMathEngine* e, int32_t row);
void rm_row_lean_steps_calc(RustMathEngine* e, int32_t row);
void rm_warmup_lean_server(void);
int32_t rm_start_lean_verify(RustMathEngine* e, int32_t row);
int32_t rm_is_lean_verifying(const RustMathEngine* e);
char* rm_poll_lean_verify(RustMathEngine* e, int32_t* out_sheet, int32_t* out_row, int32_t* out_status);
char* rm_row_lean_result(const RustMathEngine* e, int32_t row, int32_t* out_status);

// Code & Export
char* rm_export_code(const RustMathEngine* e, int32_t format_idx);
// The sink copies the borrowed bytes before returning. Free a non-null error with rm_free_str.
char* rm_render_export(const RustMathEngine* e, int32_t kind,
                       void (*sink)(void*, const uint8_t*, size_t), void* context);
char* rm_plot_input(const RustMathEngine* e);
char* rm_notebook_save_json(const RustMathEngine* e, const char* path);
int32_t rm_notebook_load_json(RustMathEngine* e, const char* path);

// 2D Graph evaluation for active row (and optional multi-curve overlay)
char* rm_plot_multi_segments(const RustMathEngine* e, double minimum, double maximum, int32_t include_prev);
double rm_eval_graph_y(const RustMathEngine* e, double x, int32_t* out_ok);

#ifdef __cplusplus
}
#endif
