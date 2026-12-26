use super::*;

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_bind_worksheet_row(e: *mut RustMathEngine, row: usize, id: *const c_char) {
    let eng = unsafe { &mut *e };
    if let Some(cell) = eng.sheets[0].cells.get_mut(row) {
        cell.worksheet_id = Some(from_c_str(id).to_owned());
    }
}

/// Write beside the target and swap it in, so a failed save keeps the previous file.
fn write_whole(path: &std::path::Path, text: &str) -> std::io::Result<()> {
    let mut name = path.file_name().unwrap_or_default().to_owned();
    name.push(format!(".{}.tmp", std::process::id()));
    let temp = path.with_file_name(name);
    let written = std::fs::File::create(&temp)
        .and_then(|mut file| std::io::Write::write_all(&mut file, text.as_bytes()).and_then(|_| file.sync_all()))
        .and_then(|_| std::fs::rename(&temp, path));
    if written.is_err() {
        let _ = std::fs::remove_file(&temp);
    }
    written
}

/// `session` adds what only a restored session needs: worksheet links and the typed source.
pub(super) fn notebook_from_sheet(sheet: &CalcSheet, session: bool) -> NotebookFileDto {
    NotebookFileDto {
        name: sheet.name.clone(),
        lean_mode: sheet.engine == SheetEngine::Lean4,
        cells: sheet
            .cells
            .iter()
            .map(|c| NotebookCellDto {
                row_height: c.row_height,
                worksheet_id: if session { c.worksheet_id.clone() } else { None },
                source: (session && c.kind == CellKind::Equation).then(|| c.source()),
                math: (c.kind == CellKind::Equation).then(|| c.editor.root.clone()),
                kind: if c.kind == CellKind::Note {
                    "note".into()
                } else {
                    "equation".into()
                },
                content: if c.kind == CellKind::Note {
                    c.note_text.clone()
                } else {
                    companion_text(&c.editor.root)
                },
                custom_lean: c.lean_custom_edited
                    .then(|| c.lean_code.clone()),
            })
            .collect(),
        variables: sheet.sorted_var_names().iter()
            .map(|k| match &sheet.variables[k] {
                VarDef::Numeric(n) => NotebookVarDto {
                    name: k.clone(),
                    symbolic: false,
                    numeric: Some(*n),
                    expr: String::new(),
                },
                VarDef::Symbolic(s) => NotebookVarDto {
                    name: k.clone(),
                    symbolic: true,
                    numeric: Some(0.0),
                    expr: s.clone(),
                },
            })
            .collect(),
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_notebook_save_json(
    e: *const RustMathEngine,
    path: *const c_char,
) -> *mut c_char {
    let eng = unsafe { &*e };
    let path_str = from_c_str(path);
    match serde_json::to_string_pretty(&notebook_from_sheet(eng.sheet(), false)) {
        Ok(json) => match write_whole(std::path::Path::new(path_str), &json) {
            Ok(_) => to_c_str(format!("Kaydedildi: {}", path_str)),
            Err(err) => to_c_str(format!("Kaydetme hatası: {}", err)),
        },
        Err(err) => to_c_str(format!("JSON hatası: {}", err)),
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_notebook_load_json(e: *mut RustMathEngine, path: *const c_char) -> i32 {
    let eng = unsafe { &mut *e };
    let path_str = from_c_str(path);
    let Ok(raw) = std::fs::read_to_string(path_str) else {
        return 0;
    };
    let Ok(dto) = serde_json::from_str::<NotebookFileDto>(&raw) else {
        return 0;
    };
    eng.sheets.push(sheet_from_notebook(dto, 0));
    eng.active_sheet = eng.sheets.len() - 1;
    1
}

pub(super) fn sheet_from_notebook(dto: NotebookFileDto, active_cell: usize) -> CalcSheet {
    let mut vars = HashMap::new();
    for v in dto.variables {
        let def = match v.numeric.filter(|n| !v.symbolic && n.is_finite()) {
            Some(n) => VarDef::Numeric(n),
            None => VarDef::Symbolic(v.expr),
        };
        vars.insert(v.name, def);
    }
    let mut cells: Vec<MathCell> = dto
        .cells
        .into_iter()
        .enumerate()
        .map(|(index, c)| {
            let mut restored = if c.kind == "note" {
                MathCell::note(&c.content)
            } else {
                let mut cell = MathCell::equation("");
                cell.editor = match c.math {
                    Some(root) => MathEditor::from_nodes(root),
                    None => match c.source.as_deref() {
                        Some(source) => MathEditor::from_auto(source),
                        None => MathEditor::from_latex(&c.content), // Legacy Notebook file.
                    },
                };
                if let Some(source) = c.source {
                    cell.origin = Some((source, cell.editor.root.clone()));
                }
                cell.refresh_lean_code(index);
                if let Some(code) = c.custom_lean {
                    cell.lean_code = code;
                    cell.lean_custom_edited = true;
                }
                cell
            };
            restored.worksheet_id = c.worksheet_id;
            restored.row_height = c.row_height.and_then(valid_row_height);
            restored
        })
        .collect();
    if cells.is_empty() {
        let mut cell = MathCell::equation("");
        cell.refresh_lean_code(0);
        cells.push(cell);
    }
    CalcSheet {
        name: if dto.name.trim().is_empty() {
            "Notebook".into()
        } else {
            dto.name
        },
        engine: if dto.lean_mode {
            SheetEngine::Lean4
        } else {
            SheetEngine::RustCas
        },
        active_cell: active_cell.min(cells.len() - 1),
        cells,
        variables: vars,
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
struct StudioSheetDto {
    active_cell: usize,
    notebook: NotebookFileDto,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct StudioSessionDto {
    active_sheet: usize,
    sheets: Vec<StudioSheetDto>,
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_studio_session(e: *const RustMathEngine) -> *mut c_char {
    let engine = unsafe { &*e };
    let session = StudioSessionDto {
        active_sheet: engine.active_sheet,
        sheets: engine.sheets.iter().map(|sheet| StudioSheetDto {
            active_cell: sheet.active_cell,
            notebook: notebook_from_sheet(sheet, true),
        }).collect(),
    };
    serde_json::to_string(&session).map(to_c_str).unwrap_or(ptr::null_mut())
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_restore_studio_session(e: *mut RustMathEngine, json: *const c_char) -> i32 {
    let Ok(session) = serde_json::from_str::<StudioSessionDto>(from_c_str(json)) else {
        return 0;
    };
    if session.sheets.is_empty() {
        return 0;
    }
    let engine = unsafe { &mut *e };
    engine.lean_rx = None;
    engine.lean_running = None;
    engine.active_sheet = session.active_sheet.min(session.sheets.len() - 1);
    engine.sheets = session.sheets.into_iter()
        .map(|sheet| sheet_from_notebook(sheet.notebook, sheet.active_cell))
        .collect();
    1
}

