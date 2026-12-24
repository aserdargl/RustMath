//! # rustmath-editor
//!
//! Word-style structural formula editing. [`MathEditor`] keeps a formula as a
//! `rustmath_core::MathList` tree plus a cursor, and turns keystrokes into tree
//! edits: typing into an empty box replaces it, `/` builds a fraction from the
//! previous term, `^` and `_` open scripts, `\` searches LaTeX commands, and
//! `Tab` moves between matrix cells.
//!
//! The math itself (parsing, evaluation, export) lives in `rustmath-core`;
//! drawing and hit-testing live in `rustmath-layout`.
//!
//! ```
//! use rustmath_editor::MathEditor;
//! let mut ed = MathEditor::new();
//! for c in "x^2".chars() {
//!     ed.insert_char(c);
//! }
//! assert!(!ed.to_latex().is_empty());
//! ```

use serde::{Deserialize, Serialize};

use rustmath_core::ast::{
    BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, SlotId, SymbolClass,
};
use rustmath_core::codegen::{generate_code, TargetLang};
use rustmath_core::cursor::{
    clamp_cursor, collect_tab_stops, resolve_list, resolve_list_mut, resolve_parent_node,
    resolve_parent_node_mut, Cursor, Path, Selection,
};
use rustmath_core::export::to_latex;
use rustmath_core::parser::{parse_auto, parse_latex};
use rustmath_core::symbols::{auto_shortcuts, build_command_template, search_commands, LatexCommand};

/// External namespace-aware completion item (e.g. from Datenburg Definitions/DataSheets).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FormulaCompletion {
    pub label: String,
    pub insert: String,
    pub detail: String,
    pub category: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReferenceCompletionRange {
    cursor: Cursor,
    path: Path,
    start: usize,
    end: usize,
    text: String,
    pub token: String,
}

fn is_formula_space(node: &Node) -> bool {
    matches!(node, Node::Styled { style: rustmath_core::ast::StyleKind::Space(_), .. })
        || matches!(node, Node::Symbol { display, .. } if display.trim().is_empty())
}

fn reference_fragment(node: &Node) -> Option<&str> {
    let Node::Symbol { display, .. } = node else {
        return None;
    };
    (!display.is_empty() && display.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_' || c == b'.'))
        .then_some(display.as_str())
}

fn is_identifier(text: &str) -> bool {
    let mut bytes = text.bytes();
    bytes.next().is_some_and(|c| c.is_ascii_alphabetic() || c == b'_')
        && bytes.all(|c| c.is_ascii_alphanumeric() || c == b'_')
}

fn is_reference(text: &str) -> bool {
    text.split_once('.').map_or_else(
        || is_identifier(text),
        |(owner, name)| is_identifier(owner) && is_identifier(name),
    )
}

fn reference_range(
    cursor: &Cursor, path: Path, start: usize, end: usize, prefix: &str, text: String,
) -> Option<ReferenceCompletionRange> {
    let token = prefix.rsplit('.').next()?;
    if !is_reference(&text) || !is_reference(prefix) || !is_identifier(token) {
        return None;
    }
    Some(ReferenceCompletionRange {
        cursor: cursor.clone(),
        path,
        start,
        end,
        text,
        token: token.to_owned(),
    })
}

/// Unified suggestion item returned for autocomplete popups (built-in LaTeX + external aliases).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SuggestionItem {
    pub display: String,
    pub name: String,
    pub description: String,
    pub insert_value: Option<String>,
}

/// State of the interactive `\command` autocomplete prompt.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommandInput {
    pub buffer: String,
    pub selected_index: usize,
}

impl CommandInput {
    pub fn new() -> Self {
        Self {
            buffer: String::new(),
            selected_index: 0,
        }
    }

    pub fn suggestions(&self, limit: usize) -> Vec<&'static LatexCommand> {
        search_commands(&self.buffer, limit)
    }
}

impl Default for CommandInput {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Debug, Clone)]
struct Snapshot {
    root: MathList,
    selection: Selection,
}

/// Complete headless WYSIWYG math editor engine.
#[derive(Debug, Clone)]
pub struct MathEditor {
    pub root: MathList,
    pub selection: Selection,
    pub command_input: Option<CommandInput>,
    pub known_aliases: Vec<String>,
    pub formula_completions: Vec<FormulaCompletion>,
    undo_stack: Vec<Snapshot>,
    redo_stack: Vec<Snapshot>,
    max_history: usize,
}

impl Default for MathEditor {
    fn default() -> Self {
        Self::new()
    }
}

impl MathEditor {
    pub fn new() -> Self {
        Self {
            root: MathList::new(),
            selection: Selection::collapsed(Cursor::root(0)),
            command_input: None,
            known_aliases: Vec::new(),
            formula_completions: Vec::new(),
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            max_history: 200,
        }
    }

    pub fn from_latex(latex: &str) -> Self {
        let mut ed = Self::new();
        ed.set_latex(latex);
        ed.clear_history();
        ed
    }

    pub fn from_nodes(root: MathList) -> Self {
        let mut editor = Self::new();
        editor.selection = Selection::collapsed(Cursor::root(root.len()));
        editor.root = root;
        editor
    }

    pub fn from_auto(text: &str) -> Self {
        let mut ed = Self::new();
        ed.set_value_auto(text);
        ed.clear_history();
        ed
    }

    pub fn clear_history(&mut self) {
        self.undo_stack.clear();
        self.redo_stack.clear();
    }

    pub fn set_known_aliases(&mut self, aliases: Vec<String>) {
        self.known_aliases = aliases;
    }

    pub fn set_formula_completions(&mut self, completions: Vec<FormulaCompletion>) {
        self.formula_completions = completions;
    }

    pub fn reference_at_caret(&self) -> Option<ReferenceCompletionRange> {
        if self.command_input.is_some() || !self.selection.is_collapsed() {
            return None;
        }
        let cursor = self.cursor();
        if let Some(reference) = self.subscript_reference_at_caret(cursor) {
            return Some(reference);
        }
        let list = resolve_list(&self.root, &cursor.path)?;
        let left = list.nodes.get(..cursor.offset)?;
        let right = list.nodes.get(cursor.offset..)?;
        let start = left.iter().rposition(|node| reference_fragment(node).is_none()).map_or(0, |i| i + 1);
        let end = cursor.offset + right.iter().take_while(|node| reference_fragment(node).is_some()).count();
        let prefix: String = left[start..].iter().filter_map(reference_fragment).collect();
        let text: String = list.nodes[start..end].iter().filter_map(reference_fragment).collect();
        reference_range(cursor, cursor.path.clone(), start, end, &prefix, text)
    }

    fn subscript_reference_at_caret(&self, cursor: &Cursor) -> Option<ReferenceCompletionRange> {
        let (path, step) = cursor.path.parent()?;
        if step.slot != SlotId::Sub {
            return None;
        }
        let parent = resolve_list(&self.root, &path)?;
        let Node::Script { base, sub: Some(sub), sup: None } = parent.nodes.get(step.node_index)? else {
            return None;
        };
        let before = &parent.nodes[..step.node_index];
        let start = before.iter().rposition(|node| reference_fragment(node).is_none()).map_or(0, |i| i + 1);
        let stem: String = before[start..].iter().chain(&base.nodes)
            .map(reference_fragment).collect::<Option<String>>()?;
        let prefix_sub: String = sub.nodes.get(..cursor.offset)?.iter()
            .map(reference_fragment).collect::<Option<String>>()?;
        let full_sub: String = sub.nodes.iter().map(reference_fragment).collect::<Option<String>>()?;
        reference_range(cursor, path, start, step.node_index + 1, &format!("{stem}_{prefix_sub}"),
                        format!("{stem}_{full_sub}"))
    }

    pub fn complete_reference(&mut self, expected: &ReferenceCompletionRange, value: &str) -> bool {
        if self.reference_at_caret().as_ref() != Some(expected) {
            return false;
        }
        let parsed = parse_auto(value);
        if parsed.is_empty() {
            return false;
        }
        let path = expected.path.clone();
        let end = expected.start + parsed.nodes.len();
        self.push_undo();
        let Some(list) = resolve_list_mut(&mut self.root, &path) else {
            return false;
        };
        list.nodes.splice(expected.start..expected.end, parsed.nodes);
        self.selection = Selection::collapsed(Cursor::new(path, end));
        true
    }

    /// Set editor content from either LaTeX or Datenburg FormulaEngine syntax automatically.
    pub fn set_value_auto(&mut self, text: &str) {
        self.push_undo();
        self.root = parse_auto(text);
        let end = self.root.len();
        self.selection = Selection::collapsed(Cursor::root(end));
        self.command_input = None;
    }

    pub fn to_datenburg(&self) -> String {
        let normalized = rustmath_core::cas::coalesce_known_aliases(&self.root, &self.known_aliases);
        generate_code(&normalized, TargetLang::Datenburg)
    }

    /// Strictly validate the current formula in the editor.
    pub fn validate(&self) -> Result<(), String> {
        let normalized = rustmath_core::cas::coalesce_known_aliases(&self.root, &self.known_aliases);
        if normalized.is_empty() {
            return Err("Boş formül".into());
        }
        if normalized.nodes.len() == 1 && matches!(normalized.nodes[0], Node::Matrix { .. }) {
            return Ok(());
        }
        rustmath_core::cas::mathlist_to_expr(&normalized).map(|_| ())
    }

    /// Merged suggestions for active `\command` popup: external Datenburg completions + built-in LaTeX commands.
    pub fn active_suggestions(&self, limit: usize) -> Vec<SuggestionItem> {
        let Some(cmd) = &self.command_input else {
            return Vec::new();
        };
        let q = cmd.buffer.trim().to_lowercase();
        let mut out: Vec<SuggestionItem> = Vec::new();

        // First match custom formula completions (e.g. Datenburg definitions & columns)
        for fc in &self.formula_completions {
            let lbl_l = fc.label.to_lowercase();
            let det_l = fc.detail.to_lowercase();
            if q.is_empty() || lbl_l.starts_with(&q) || lbl_l.contains(&q) || det_l.contains(&q) {
                out.push(SuggestionItem {
                    display: fc.label.clone(),
                    name: fc.label.clone(),
                    description: if fc.detail.is_empty() {
                        fc.category.clone()
                    } else {
                        fc.detail.clone()
                    },
                    insert_value: Some(fc.insert.clone()),
                });
            }
            if out.len() >= limit / 2 && !q.is_empty() {
                break;
            }
        }

        // Fill remainder with built-in LaTeX commands
        let remaining = limit.saturating_sub(out.len());
        for c in search_commands(&cmd.buffer, remaining) {
            out.push(SuggestionItem {
                display: c.display.to_string(),
                name: c.name.to_string(),
                description: c.description.to_string(),
                insert_value: None,
            });
        }
        out
    }

    pub fn cursor(&self) -> &Cursor {
        &self.selection.focus
    }

    pub fn set_cursor(&mut self, cursor: Cursor) {
        let clamped = clamp_cursor(&self.root, &cursor);
        self.selection = Selection::collapsed(clamped);
        self.command_input = None;
    }

    pub fn extend_selection_to(&mut self, cursor: Cursor) {
        let clamped = clamp_cursor(&self.root, &cursor);
        let anchor = &self.selection.anchor;
        if clamped.path == anchor.path {
            self.selection.focus = clamped;
        } else {
            // Across slots, select complete structures in their nearest common list.
            let depth = anchor.path.steps.iter().zip(&clamped.path.steps)
                .take_while(|(a, b)| a == b).count();
            let mut path = anchor.path.clone();
            path.steps.truncate(depth);
            let a = anchor.path.steps.get(depth).map(|s| s.node_index);
            let b = clamped.path.steps.get(depth).map(|s| s.node_index);
            let start = a.unwrap_or(anchor.offset);
            let end = b.unwrap_or(clamped.offset);
            let forward = start < end || (start == end && b.is_some());
            self.selection = Selection {
                anchor: Cursor::new(path.clone(), start + usize::from(!forward && a.is_some())),
                focus: Cursor::new(path, end + usize::from(forward && b.is_some())),
            };
        }
        self.command_input = None;
    }

    pub fn select_all(&mut self) {
        self.selection = Selection {
            anchor: Cursor::root(0),
            focus: Cursor::root(self.root.len()),
        };
        self.command_input = None;
    }

    pub fn set_latex(&mut self, latex: &str) {
        self.push_undo();
        self.root = parse_latex(latex);
        let end = self.root.len();
        self.selection = Selection::collapsed(Cursor::root(end));
        self.command_input = None;
    }

    pub fn to_latex(&self) -> String {
        to_latex(&self.root)
    }

    pub fn clear(&mut self) {
        self.push_undo();
        self.root = MathList::new();
        self.selection = Selection::collapsed(Cursor::root(0));
        self.command_input = None;
    }

    // --- Undo / Redo ---

    fn push_undo(&mut self) {
        self.undo_stack.push(Snapshot {
            root: self.root.clone(),
            selection: self.selection.clone(),
        });
        if self.undo_stack.len() > self.max_history {
            self.undo_stack.remove(0);
        }
        self.redo_stack.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.undo_stack.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo_stack.is_empty()
    }

    pub fn undo(&mut self) -> bool {
        if let Some(prev) = self.undo_stack.pop() {
            self.redo_stack.push(Snapshot {
                root: self.root.clone(),
                selection: self.selection.clone(),
            });
            self.root = prev.root;
            self.selection = prev.selection;
            self.command_input = None;
            true
        } else {
            false
        }
    }

    pub fn redo(&mut self) -> bool {
        if let Some(next) = self.redo_stack.pop() {
            self.undo_stack.push(Snapshot {
                root: self.root.clone(),
                selection: self.selection.clone(),
            });
            self.root = next.root;
            self.selection = next.selection;
            self.command_input = None;
            true
        } else {
            false
        }
    }

    pub fn copy_nodes(&self) -> MathList {
        if let Some((path, start, end)) = self.selection.same_list_range()
            && let Some(list) = resolve_list(&self.root, path) {
                return MathList::from_nodes(list.nodes[start..end].to_vec());
            }
        self.root.clone()
    }

    pub fn cut_nodes(&mut self) -> MathList {
        let copied = self.copy_nodes();
        if self.selection.same_list_range().is_some() {
            self.push_undo();
            self.take_selected_nodes();
        }
        copied
    }

    pub fn copy_latex(&self) -> String {
        to_latex(&self.copy_nodes())
    }

    pub fn cut_latex(&mut self) -> String {
        to_latex(&self.cut_nodes())
    }

    pub fn paste_latex(&mut self, latex: &str) {
        self.paste_nodes(parse_latex(latex));
    }

    pub fn paste_nodes(&mut self, parsed: MathList) {
        if parsed.is_empty() {
            return;
        }
        self.push_undo();
        self.take_selected_nodes();
        self.consume_placeholder_at_cursor();
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        let count = parsed.nodes.len();
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            for (i, node) in parsed.nodes.into_iter().enumerate() {
                list.nodes.insert(pos + i, node);
            }
            self.selection = Selection::collapsed(Cursor::new(path, pos + count));
            if pos > 0 {
                self.match_integral_measure();
            }
        }
    }

    /// Insert a Word-style formula template (e.g. `\int_{\square}^{\square} \square \, dx`)
    /// and automatically move the cursor to the first placeholder inside the inserted template.
    pub fn insert_template_latex(&mut self, latex: &str) {
        self.insert_template_nodes(parse_latex(latex));
    }

    /// Insert an already structured template and focus its first tab stop.
    pub fn insert_template_nodes(&mut self, parsed: MathList) {
        if parsed.is_empty() {
            return;
        }
        self.push_undo();
        self.take_selected_nodes();
        self.consume_placeholder_at_cursor();
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        let count = parsed.nodes.len();
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            for (i, node) in parsed.nodes.into_iter().enumerate() {
                list.nodes.insert(pos + i, node);
            }
            // Jump to first tab stop inside newly inserted range if any
            let stops = collect_tab_stops(&self.root);
            let first_in_inserted = stops.into_iter().find(|c| {
                if c.path == path {
                    c.offset >= pos && c.offset < pos + count
                } else if c.path.steps.len() > path.steps.len()
                    && c.path.steps[..path.steps.len()] == path.steps[..]
                {
                    let step_idx = c.path.steps[path.steps.len()].node_index;
                    step_idx >= pos && step_idx < pos + count
                } else {
                    false
                }
            });
            if let Some(target) = first_in_inserted {
                self.selection = Selection::collapsed(target);
            } else {
                self.selection = Selection::collapsed(Cursor::new(path, pos + count));
            }
        }
    }

    /// Insert a matrix of arbitrary `rows x cols` dimensions and enter cell `(0, 0)`.
    pub fn insert_matrix(&mut self, kind: MatrixKind, rows: usize, cols: usize) {
        // Bound the initial allocation for native callers (MathSheet matrix picker).
        let r = rows.clamp(1, 64);
        let c = cols.clamp(1, 64);
        self.push_undo();
        self.take_selected_nodes();
        self.consume_placeholder_at_cursor();
        let grid = (0..r)
            .map(|_| (0..c).map(|_| MathList::new()).collect())
            .collect();
        let node = Node::Matrix { kind, rows: grid };
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            self.selection = Selection::collapsed(Cursor::new(
                path.with_step(pos, SlotId::Cell(0, 0)),
                0,
            ));
        }
    }

    /// If the cursor sits directly before (or right after an isolated) `Node::Placeholder`,
    /// remove it so typing seamlessly replaces the placeholder box (MS Word UX).
    fn consume_placeholder_at_cursor(&mut self) {
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            if offset < list.len() && matches!(list.nodes[offset], Node::Placeholder) {
                list.nodes.remove(offset);
            } else if offset == list.len()
                && matches!(list.nodes.first(), Some(Node::BigOp { kind, .. }) if kind.is_integral())
                && matches!(list.nodes.get(1), Some(Node::Placeholder))
                && list.nodes[2..].iter().all(is_formula_space)
            {
                // Deleting the differential can leave the caret after the empty integrand.
                list.nodes.truncate(1);
                self.selection = Selection::collapsed(Cursor::new(path, 1));
            } else if offset > 0
                && list.len() == 1
                && matches!(list.nodes[0], Node::Placeholder)
            {
                list.nodes.remove(0);
                self.selection = Selection::collapsed(Cursor::new(path, 0));
            }
        }
    }

    /// Removes and returns currently selected nodes (if any), collapsing cursor to `start`.
    fn take_selected_nodes(&mut self) -> Option<MathList> {
        let (path, start, end) = {
            let (p, s, e) = self.selection.same_list_range()?;
            (p.clone(), s, e)
        };
        let list = resolve_list_mut(&mut self.root, &path)?;
        let drained: Vec<Node> = list.nodes.drain(start..end).collect();
        self.selection = Selection::collapsed(Cursor::new(path, start));
        Some(MathList::from_nodes(drained))
    }

    // --- Command Mode (`\...`) ---

    pub fn is_in_command_mode(&self) -> bool {
        self.command_input.is_some()
    }

    pub fn cancel_command_mode(&mut self) {
        self.command_input = None;
    }

    pub fn command_move_selection(&mut self, delta: isize) {
        let count = self.active_suggestions(10).len();
        if let Some(cmd) = &mut self.command_input {
            if count == 0 {
                cmd.selected_index = 0;
            } else {
                let idx = (cmd.selected_index as isize + delta).rem_euclid(count as isize) as usize;
                cmd.selected_index = idx;
            }
        }
    }

    pub fn commit_command_mode(&mut self) -> bool {
        let suggestions = self.active_suggestions(10);
        let Some(cmd) = self.command_input.take() else {
            return false;
        };
        if let Some(exact) = suggestions.iter().find(|s| s.name == cmd.buffer) {
            if let Some(ins) = &exact.insert_value {
                self.paste_auto(ins);
                return true;
            }
            return self.insert_command(&exact.name);
        }
        if let Some(sel) = suggestions.get(cmd.selected_index) {
            if let Some(ins) = &sel.insert_value {
                self.paste_auto(ins);
                return true;
            }
            return self.insert_command(&sel.name);
        }
        if !cmd.buffer.is_empty() && build_command_template(&cmd.buffer, None).is_some() {
            return self.insert_command(&cmd.buffer);
        }
        false
    }

    /// Paste either LaTeX or Datenburg FormulaEngine expression at the cursor.
    pub fn paste_auto(&mut self, text: &str) {
        self.paste_nodes(parse_auto(text));
    }

    // --- Character & Smart Typing ---

    pub fn insert_char(&mut self, c: char) {
        // The standalone editor uses Space for navigation only. Qt clients
        // opt into visible math spacing through insert_char_with_options.
        if c == ' ' && self.command_input.is_none() && !self.is_inside_text_mode() && !self.is_inside_unit() {
            if !self.selection.focus.path.is_root()
                && let Some(list) = resolve_list(&self.root, &self.selection.focus.path)
                && self.selection.focus.offset == list.len() && !list.is_empty()
            {
                self.move_right(false);
            }
            return;
        }
        self.insert_char_with_options(c, false);
    }

    pub fn insert_char_with_options(&mut self, c: char, smart_superscript: bool) {
        // Handle active `\command` mode
        if let Some(cmd) = &mut self.command_input {
            if c.is_ascii_alphanumeric() || c == '_' {
                cmd.buffer.push(c);
                cmd.selected_index = 0;
                return;
            } else if c == ' ' || c == '\n' || c == '\t' {
                self.commit_command_mode();
                return;
            } else {
                // Commit command then process the punctuation/operator char
                self.commit_command_mode();
            }
        }

        // Start `\command` mode on backslash
        if c == '\\' {
            self.command_input = Some(CommandInput::new());
            return;
        }

        if self.is_inside_unit() && self.insert_unit_char(c) {
            return;
        }
        // `300[` opens a unit box, and so does `-> [`. Elsewhere a bracket stays a bracket.
        if c == '[' && self.selection.is_collapsed() && self.unit_can_follow() {
            self.insert_command("unit");
            return;
        }

        // Smart fraction on `/`
        if c == '/' {
            self.insert_smart_fraction();
            return;
        }

        // Smart superscript on `^`
        if c == '^' {
            self.insert_script(true);
            return;
        }

        // Smart subscript on `_`
        if c == '_' {
            self.insert_script(false);
            return;
        }

        // Smart paired delimiters
        match c {
            '(' => {
                self.insert_delimiter(DelimiterKind::Paren);
                return;
            }
            '[' => {
                self.insert_delimiter(DelimiterKind::Bracket);
                return;
            }
            '{' => {
                self.insert_delimiter(DelimiterKind::Brace);
                return;
            }
            '|' => {
                if self.try_exit_delimiter(DelimiterKind::Abs) {
                    return;
                }
                self.insert_delimiter(DelimiterKind::Abs);
                return;
            }
            ')' if self.try_exit_delimiter(DelimiterKind::Paren) => return,
            ']' if self.try_exit_delimiter(DelimiterKind::Bracket) => return,
            '}' if self.try_exit_delimiter(DelimiterKind::Brace) => return,
            _ => {}
        }

        fn is_math_spacing(node: &Node) -> bool {
            matches!(node, Node::Symbol { latex, .. } if latex == "\\,")
        }
        let math_space = c == ' ' && !self.is_inside_text_mode();
        // At the end of a filled slot, keep the existing Space navigation and
        // put the visible space at the resulting caret position.
        let leave_slot = math_space
            && self.selection.is_collapsed()
            && !self.selection.focus.path.is_root()
            && resolve_list(&self.root, &self.selection.focus.path).is_some_and(|list| {
                self.selection.focus.offset == list.len()
                    && list.nodes.iter().any(|node| !is_math_spacing(node))
            });

        self.push_undo();
        if leave_slot {
            self.move_right(false);
            let path = &self.selection.focus.path;
            let offset = self.selection.focus.offset;
            if let Some(list) = resolve_list(&self.root, path) {
                self.selection.focus.offset += list.nodes[offset..]
                    .iter()
                    .take_while(|node| is_math_spacing(node))
                    .count();
                self.selection.anchor = self.selection.focus.clone();
            }
        }
        self.take_selected_nodes();
        self.consume_placeholder_at_cursor();
        let node = if math_space {
            Node::symbol(" ", "\\,", SymbolClass::Ordinary)
        } else {
            Node::char_symbol(c)
        };
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        let exit_superscript = smart_superscript
            && c.is_ascii_digit()
            && !self.is_inside_text_mode()
            && matches!(path.steps.last().map(|step| step.slot), Some(SlotId::Sup))
            && resolve_list(&self.root, &path)
                .is_some_and(|list| list.nodes.iter().all(is_math_spacing));
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            self.selection = Selection::collapsed(Cursor::new(path, pos + 1));
        }

        if exit_superscript {
            self.move_right(false);
        } else if !self.is_inside_text_mode() {
            self.try_apply_auto_shortcut();
            if c.is_alphabetic() {
                self.match_integral_measure();
            }
        }
    }

    // Only a live edit of a complete unbounded integral changes its visible sign.
    // Parsing a saved expression must still reject a mismatched differential count.
    fn match_integral_measure(&mut self) {
        let cursor = &self.selection.focus;
        let Some(list) = resolve_list_mut(&mut self.root, &cursor.path) else { return };
        if cursor.offset != list.len() { return; }
        let Some((Node::BigOp { kind, lower: None, upper: None }, body)) = list.nodes.split_first_mut() else { return };
        if !matches!(kind, BigOpKind::Integral | BigOpKind::DoubleIntegral | BigOpKind::TripleIntegral) {
            return;
        }
        let mut tail = body.iter().rev().filter(|n| !is_formula_space(n)).peekable();
        let mut order = 0;
        while let Some(Node::Symbol { display, .. }) = tail.next() {
            if display.chars().count()!=1 || !display.chars().all(char::is_alphabetic)
                || !matches!(tail.peek(), Some(Node::Symbol { display, .. }) if display=="d") { break; }
            tail.next();
            if display == "A" || display == "V" {
                if order == 0 && !matches!(kind, BigOpKind::Integral) {
                    *kind = if display == "A" { BigOpKind::DoubleIntegral } else { BigOpKind::TripleIntegral };
                }
                return;
            }
            order += 1;
        }
        *kind = match order {
            1 => BigOpKind::Integral,
            2 => BigOpKind::DoubleIntegral,
            3 => BigOpKind::TripleIntegral,
            _ => return,
        };
    }

    fn is_inside_text_mode(&self) -> bool {
        self.is_inside_style(&rustmath_core::ast::StyleKind::Text)
    }

    /// The caret is in a unit box, where letters are units.
    pub fn is_inside_unit(&self) -> bool {
        self.is_inside_style(&rustmath_core::ast::StyleKind::Unit)
    }

    fn is_inside_style(&self, wanted: &rustmath_core::ast::StyleKind) -> bool {
        let mut p = self.selection.focus.path.clone();
        while !p.is_root() {
            if matches!(resolve_parent_node(&self.root, &p), Some((Node::Styled { style, .. }, _)) if style == wanted) {
                return true;
            }
            p.steps.pop();
        }
        false
    }

    /// The caret follows a number (`300`, `10^3`) or the arrow before a result unit.
    fn unit_can_follow(&self) -> bool {
        fn number(nodes: &[Node]) -> bool {
            match nodes.last() {
                Some(Node::Symbol { class: SymbolClass::Number, .. }) => true,
                Some(Node::Script { base, sub: None, .. }) => number(&base.nodes),
                _ => false,
            }
        }
        let cursor = &self.selection.focus;
        let Some(list) = resolve_list(&self.root, &cursor.path) else { return false };
        let mut before = &list.nodes[..cursor.offset.min(list.len())];
        while let Some((last, rest)) = before.split_last() && is_formula_space(last) {
            before = rest;
        }
        number(before) || matches!(before.last(), Some(Node::Symbol { latex, .. }) if matches!(latex.as_str(), "\\to" | "\\rightarrow"))
    }

    /// Leave the unit box and put the caret after it.
    fn leave_unit(&mut self) {
        while self.is_inside_unit() {
            let Some((parent, last)) = self.selection.focus.path.parent() else { return };
            self.selection = Selection::collapsed(Cursor::new(parent, last.node_index + 1));
        }
    }

    /// A character typed in a unit box. No shortcuts here: `min` and `in` are plain units.
    /// `]` and the space bar close the box; `*` or `.` multiplies two units.
    fn insert_unit_char(&mut self, c: char) -> bool {
        let node = match c {
            ']' | ' ' => {
                self.leave_unit();
                return true;
            }
            '^' => return false,
            '*' | '.' | '·' => Node::symbol("·", "\\cdot", SymbolClass::Binary),
            c if c.is_alphanumeric() || matches!(c, '/' | '-' | '(' | ')' | '%' | '°') => {
                Node::Symbol { display: c.to_string(), latex: c.to_string(), class: SymbolClass::Ordinary }
            }
            // Nothing else can be part of a unit.
            _ => return true,
        };
        // After `m^2` the next unit or operator continues beside the power, not in it.
        let in_power = matches!(self.selection.focus.path.steps.last().map(|step| step.slot), Some(SlotId::Sup));
        if in_power && !c.is_ascii_digit() && c != '-' {
            self.move_right(false);
        }
        self.push_undo();
        self.take_selected_nodes();
        self.consume_placeholder_at_cursor();
        let (path, offset) = (self.selection.focus.path.clone(), self.selection.focus.offset);
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            self.selection = Selection::collapsed(Cursor::new(path, pos + 1));
        }
        true
    }

    fn try_exit_delimiter(&mut self, kind: DelimiterKind) -> bool {
        let path = self.selection.focus.path.clone();
        if let Some((Node::Delimiter { kind: k, body }, SlotId::Body)) =
            resolve_parent_node(&self.root, &path)
            && *k == kind && self.selection.focus.offset == body.len()
                && let Some((parent_path, last)) = path.parent() {
                    self.selection =
                        Selection::collapsed(Cursor::new(parent_path, last.node_index + 1));
                    return true;
                }
        false
    }

    fn try_apply_auto_shortcut(&mut self) {
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        let Some(list) = resolve_list(&self.root, &path) else {
            return;
        };
        if offset == 0 || offset > list.len() {
            return;
        }

        // Collect recent plain ASCII symbol characters ending at cursor
        let mut suffix_chars: Vec<char> = Vec::new();
        let mut i = offset;
        while i > 0 && suffix_chars.len() < 8 {
            i -= 1;
            match &list.nodes[i] {
                Node::Symbol { display, latex, .. } => {
                    let ch = if latex == "-" {
                        Some('-')
                    } else if display.chars().count() == 1 {
                        display.chars().next()
                    } else {
                        None
                    };
                    if let Some(c) = ch
                        && (c.is_ascii_alphabetic() || matches!(c, '<' | '>' | '=' | '!' | '-' | '+' | '~')) {
                            suffix_chars.push(c);
                            continue;
                        }
                    break;
                }
                _ => break,
            }
        }
        suffix_chars.reverse();
        let suffix: String = suffix_chars.into_iter().collect();

        for (trigger, cmd_name) in auto_shortcuts() {
            if suffix.ends_with(trigger) {
                let trigger_len = trigger.chars().count();
                let start = offset - trigger_len;
                // Avoid replacing e.g. `asin` -> `a\sin` if preceded by an alphabetic char when trigger is alphabetic
                if trigger.chars().all(|c| c.is_ascii_alphabetic()) && start > 0
                    && let Some(Node::Symbol { display, .. }) = list.nodes.get(start - 1)
                        && display.len() == 1 && display.chars().all(|c| c.is_ascii_alphabetic()) {
                            // Allow `arcsin` etc. which are listed earlier in `auto_shortcuts`, skip shorter matches
                            continue;
                        }
                // Remove trigger characters and insert command
                if let Some(list_mut) = resolve_list_mut(&mut self.root, &path) {
                    list_mut.nodes.drain(start..offset);
                    self.selection = Selection::collapsed(Cursor::new(path.clone(), start));
                }
                self.insert_command_inner(cmd_name, false);
                return;
            }
        }
    }

    // --- Smart Structural Insertions ---

    pub fn insert_smart_fraction(&mut self) {
        self.push_undo();
        let selected = self.take_selected_nodes();
        let path = self.selection.focus.path.clone();
        let mut offset = self.selection.focus.offset;

        let num_list = if let Some(sel) = selected {
            sel
        } else {
            // Grab preceding term (contiguous digits/letters/scripts/delimiters/radicals)
            let mut grabbed = Vec::new();
            if let Some(list) = resolve_list_mut(&mut self.root, &path) {
                let mut start = offset;
                while start > 0 {
                    let prev = &list.nodes[start - 1];
                    let stop = match prev {
                        Node::Symbol { class, .. } => matches!(
                            class,
                            SymbolClass::Binary
                                | SymbolClass::Relation
                                | SymbolClass::Punct
                                | SymbolClass::Open
                        ),
                        Node::BigOp { .. } => true,
                        _ => false,
                    };
                    if stop {
                        break;
                    }
                    start -= 1;
                }
                if start < offset {
                    grabbed = list.nodes.drain(start..offset).collect();
                    offset = start;
                }
            }
            MathList::from_nodes(grabbed)
        };

        let enter_slot = if num_list.is_empty() {
            SlotId::Num
        } else {
            SlotId::Den
        };

        let frac = Node::Fraction {
            num: num_list,
            den: MathList::new(),
            kind: FractionKind::Standard,
        };

        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, frac);
            let child_path = path.with_step(pos, enter_slot);
            self.selection = Selection::collapsed(Cursor::new(child_path, 0));
        }
    }

    pub fn insert_script(&mut self, is_sup: bool) {
        self.push_undo();
        let selected = self.take_selected_nodes();
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;

        // If user selected nodes, wrap them as base
        if let Some(sel) = selected {
            let script = Node::Script {
                base: sel,
                sup: if is_sup { Some(MathList::new()) } else { None },
                sub: if !is_sup { Some(MathList::new()) } else { None },
            };
            if let Some(list) = resolve_list_mut(&mut self.root, &path) {
                let pos = offset.min(list.len());
                list.nodes.insert(pos, script);
                let slot = if is_sup { SlotId::Sup } else { SlotId::Sub };
                self.selection = Selection::collapsed(Cursor::new(path.with_step(pos, slot), 0));
            }
            return;
        }

        // Check if preceding node is already a Script or BigOp we can attach to!
        if offset > 0
            && let Some(list) = resolve_list_mut(&mut self.root, &path) {
                match &mut list.nodes[offset - 1] {
                    Node::Script { sup, sub, .. } => {
                        let slot = if is_sup {
                            if sup.is_none() {
                                *sup = Some(MathList::new());
                            }
                            SlotId::Sup
                        } else {
                            if sub.is_none() {
                                *sub = Some(MathList::new());
                            }
                            SlotId::Sub
                        };
                        let end = if is_sup {
                            sup.as_ref().map(|l| l.len()).unwrap_or(0)
                        } else {
                            sub.as_ref().map(|l| l.len()).unwrap_or(0)
                        };
                        self.selection = Selection::collapsed(Cursor::new(
                            path.with_step(offset - 1, slot),
                            end,
                        ));
                        return;
                    }
                    Node::BigOp { lower, upper, .. } => {
                        let slot = if is_sup {
                            if upper.is_none() {
                                *upper = Some(MathList::new());
                            }
                            SlotId::Upper
                        } else {
                            if lower.is_none() {
                                *lower = Some(MathList::new());
                            }
                            SlotId::Lower
                        };
                        let end = if is_sup {
                            upper.as_ref().map(|l| l.len()).unwrap_or(0)
                        } else {
                            lower.as_ref().map(|l| l.len()).unwrap_or(0)
                        };
                        self.selection = Selection::collapsed(Cursor::new(
                            path.with_step(offset - 1, slot),
                            end,
                        ));
                        return;
                    }
                    _ => {
                        // Wrap single preceding node as the base if it is an atom (not binary/rel op)
                        let should_wrap = match &list.nodes[offset - 1] {
                            Node::Symbol { class, .. } => {
                                matches!(class, SymbolClass::Ordinary | SymbolClass::Number | SymbolClass::Close)
                            }
                            Node::Function { .. }
                            | Node::Delimiter { .. }
                            | Node::Radical { .. }
                            | Node::Fraction { .. }
                            | Node::Accent { .. }
                            | Node::Styled { .. }
                            | Node::Matrix { .. } => true,
                            _ => false,
                        };
                        if should_wrap {
                            let prev_node = list.nodes.remove(offset - 1);
                            let script = Node::Script {
                                base: MathList::single(prev_node),
                                sup: if is_sup { Some(MathList::new()) } else { None },
                                sub: if !is_sup { Some(MathList::new()) } else { None },
                            };
                            list.nodes.insert(offset - 1, script);
                            let slot = if is_sup { SlotId::Sup } else { SlotId::Sub };
                            self.selection = Selection::collapsed(Cursor::new(
                                path.with_step(offset - 1, slot),
                                0,
                            ));
                            return;
                        }
                    }
                }
            }

        // Otherwise insert a standalone script with empty base
        let script = Node::Script {
            base: MathList::new(),
            sup: if is_sup { Some(MathList::new()) } else { None },
            sub: if !is_sup { Some(MathList::new()) } else { None },
        };
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, script);
            let slot = if is_sup { SlotId::Sup } else { SlotId::Sub };
            self.selection = Selection::collapsed(Cursor::new(path.with_step(pos, slot), 0));
        }
    }

    pub fn insert_delimiter(&mut self, kind: DelimiterKind) {
        self.push_undo();
        let selected = self.take_selected_nodes();
        let had_selection = selected.is_some();
        let body = selected.unwrap_or_default();
        let body_len = body.len();

        let node = Node::Delimiter { kind, body };
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            if had_selection {
                self.selection = Selection::collapsed(Cursor::new(path, pos + 1));
            } else {
                self.selection = Selection::collapsed(Cursor::new(
                    path.with_step(pos, SlotId::Body),
                    body_len,
                ));
            }
        }
    }

    pub fn insert_command(&mut self, name: &str) -> bool {
        self.insert_command_inner(name, true)
    }

    fn insert_command_inner(&mut self, name: &str, record_undo: bool) -> bool {
        let selected = self.selection.same_list_range().is_some();
        if record_undo {
            self.push_undo();
        }
        let wrapped = if selected {
            self.take_selected_nodes()
        } else {
            self.consume_placeholder_at_cursor();
            None
        };
        let had_wrapped = wrapped.as_ref().map(|w| !w.is_empty()).unwrap_or(false);

        let Some(node) = build_command_template(name, wrapped) else {
            return false;
        };

        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;

        // Determine where cursor should land after insertion
        let target_slot: Option<SlotId> = match &node {
            Node::Fraction { .. } => {
                if had_wrapped {
                    Some(SlotId::Den)
                } else {
                    Some(SlotId::Num)
                }
            }
            Node::Radical { index, .. } => {
                if index.is_some() {
                    Some(SlotId::Index)
                } else if !had_wrapped {
                    Some(SlotId::Radicand)
                } else {
                    None
                }
            }
            Node::BigOp { lower, upper, .. } => {
                if lower.is_some() {
                    Some(SlotId::Lower)
                } else if upper.is_some() {
                    Some(SlotId::Upper)
                } else {
                    None
                }
            }
            Node::Delimiter { .. } | Node::Accent { .. } | Node::Styled { .. } => {
                if had_wrapped {
                    None
                } else {
                    Some(SlotId::Body)
                }
            }
            Node::Matrix { rows, .. } if !rows.is_empty() && !rows[0].is_empty() => {
                Some(SlotId::Cell(0, 0))
            }
            _ => None,
        };

        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            if let Some(slot) = target_slot {
                self.selection = Selection::collapsed(Cursor::new(path.with_step(pos, slot), 0));
            } else {
                self.selection = Selection::collapsed(Cursor::new(path, pos + 1));
            }
            true
        } else {
            false
        }
    }

    pub fn insert_node(&mut self, node: Node) {
        self.push_undo();
        self.take_selected_nodes();
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        if let Some(list) = resolve_list_mut(&mut self.root, &path) {
            let pos = offset.min(list.len());
            list.nodes.insert(pos, node);
            self.selection = Selection::collapsed(Cursor::new(path, pos + 1));
        }
    }

    // --- Matrix Editing Operations ---

    pub fn is_inside_matrix(&self) -> bool {
        self.find_enclosing_matrix().is_some()
    }

    fn find_enclosing_matrix(&self) -> Option<(Path, usize, usize)> {
        let mut p = self.selection.focus.path.clone();
        while !p.is_root() {
            if let Some((Node::Matrix { .. }, SlotId::Cell(r, c))) =
                resolve_parent_node(&self.root, &p)
            {
                return Some((p, r, c));
            }
            p.steps.pop();
        }
        None
    }

    pub fn matrix_add_row(&mut self) -> bool {
        let Some((cell_path, r, c)) = self.find_enclosing_matrix() else {
            return false;
        };
        self.push_undo();
        if let Some((Node::Matrix { rows, .. }, _)) =
            resolve_parent_node_mut(&mut self.root, &cell_path)
        {
            let cols = rows.first().map(|row| row.len()).unwrap_or(1).max(1);
            let new_row = (0..cols).map(|_| MathList::new()).collect();
            let insert_at = (r + 1).min(rows.len());
            rows.insert(insert_at, new_row);
            if let Some((parent_path, last)) = cell_path.parent() {
                self.selection = Selection::collapsed(Cursor::new(
                    parent_path.with_step(last.node_index, SlotId::Cell(insert_at, c.min(cols - 1))),
                    0,
                ));
            }
            return true;
        }
        false
    }

    pub fn matrix_remove_row(&mut self) -> bool {
        let Some((cell_path, r, c)) = self.find_enclosing_matrix() else {
            return false;
        };
        self.push_undo();
        if let Some((Node::Matrix { rows, .. }, _)) =
            resolve_parent_node_mut(&mut self.root, &cell_path)
        {
            if rows.len() <= 1 {
                return false;
            }
            rows.remove(r);
            let new_r = r.min(rows.len() - 1);
            if let Some((parent_path, last)) = cell_path.parent() {
                self.selection = Selection::collapsed(Cursor::new(
                    parent_path.with_step(last.node_index, SlotId::Cell(new_r, c)),
                    0,
                ));
            }
            return true;
        }
        false
    }

    pub fn matrix_add_col(&mut self) -> bool {
        let Some((cell_path, r, c)) = self.find_enclosing_matrix() else {
            return false;
        };
        self.push_undo();
        if let Some((Node::Matrix { rows, .. }, _)) =
            resolve_parent_node_mut(&mut self.root, &cell_path)
        {
            let insert_at = c + 1;
            for row in rows.iter_mut() {
                let idx = insert_at.min(row.len());
                row.insert(idx, MathList::new());
            }
            if let Some((parent_path, last)) = cell_path.parent() {
                self.selection = Selection::collapsed(Cursor::new(
                    parent_path.with_step(last.node_index, SlotId::Cell(r, insert_at)),
                    0,
                ));
            }
            return true;
        }
        false
    }

    pub fn matrix_remove_col(&mut self) -> bool {
        let Some((cell_path, r, c)) = self.find_enclosing_matrix() else {
            return false;
        };
        self.push_undo();
        if let Some((Node::Matrix { rows, .. }, _)) =
            resolve_parent_node_mut(&mut self.root, &cell_path)
        {
            if rows.first().map(|row| row.len()).unwrap_or(0) <= 1 {
                return false;
            }
            for row in rows.iter_mut() {
                if c < row.len() {
                    row.remove(c);
                }
            }
            let new_c = c.min(rows[0].len() - 1);
            if let Some((parent_path, last)) = cell_path.parent() {
                self.selection = Selection::collapsed(Cursor::new(
                    parent_path.with_step(last.node_index, SlotId::Cell(r, new_c)),
                    0,
                ));
            }
            return true;
        }
        false
    }

    // --- Backspace & Delete ---

    pub fn backspace(&mut self) {
        if let Some(cmd) = &mut self.command_input {
            if cmd.buffer.pop().is_none() {
                self.command_input = None;
            } else {
                cmd.selected_index = 0;
            }
            return;
        }

        if self.selection.same_list_range().is_some() {
            self.push_undo();
            self.take_selected_nodes();
            return;
        }

        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;

        if offset > 0 {
            // Look at node right before cursor
            let is_structural = resolve_list(&self.root, &path)
                .and_then(|l| l.nodes.get(offset - 1))
                .map(|n| n.has_children())
                .unwrap_or(false);

            if is_structural {
                // Step into the end of the structural node's last slot if non-empty; delete if empty!
                let is_all_empty = resolve_list(&self.root, &path)
                    .and_then(|l| l.nodes.get(offset - 1))
                    .map(|n| {
                        n.slots()
                            .iter()
                            .all(|s| n.slot(*s).map(|sl| sl.is_empty()).unwrap_or(true))
                    })
                    .unwrap_or(true);

                if !is_all_empty
                    && let Some(node) = resolve_list(&self.root, &path)
                        .and_then(|l| l.nodes.get(offset - 1))
                        && let Some(&last_slot) = node.slots().last() {
                            let len = node.slot(last_slot).map(|s| s.len()).unwrap_or(0);
                            self.selection = Selection::collapsed(Cursor::new(
                                path.with_step(offset - 1, last_slot),
                                len,
                            ));
                            return;
                        }
            }

            self.push_undo();
            if let Some(list) = resolve_list_mut(&mut self.root, &path) {
                list.nodes.remove(offset - 1);
                self.selection = Selection::collapsed(Cursor::new(path, offset - 1));
            }
            return;
        }

        // offset == 0 inside a child slot: unwrap container cleanly!
        if let Some((parent_path, last)) = path.parent() {
            self.push_undo();
            self.unwrap_or_exit_slot(&parent_path, last.node_index, last.slot);
        }
    }

    fn unwrap_or_exit_slot(&mut self, parent_path: &Path, node_index: usize, slot: SlotId) {
        let Some(parent_list) = resolve_list_mut(&mut self.root, parent_path) else {
            return;
        };
        let Some(node) = parent_list.nodes.get(node_index).cloned() else {
            return;
        };

        match node {
            Node::Fraction { num, den, .. } => {
                if slot == SlotId::Den {
                    // Merge numerator and denominator back into parent list
                    parent_list.nodes.remove(node_index);
                    let num_len = num.nodes.len();
                    let mut combined = num.nodes;
                    combined.extend(den.nodes);
                    for (i, n) in combined.into_iter().enumerate() {
                        parent_list.nodes.insert(node_index + i, n);
                    }
                    self.selection =
                        Selection::collapsed(Cursor::new(parent_path.clone(), node_index + num_len));
                } else {
                    // At start of numerator: unwrap if denominator is empty, else step before fraction
                    if den.is_empty() {
                        parent_list.nodes.remove(node_index);
                        for (i, n) in num.nodes.into_iter().enumerate() {
                            parent_list.nodes.insert(node_index + i, n);
                        }
                        self.selection =
                            Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
                    } else {
                        self.selection =
                            Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
                    }
                }
            }
            Node::Radical { radicand, index } => {
                if slot == SlotId::Index
                    && let Some(Node::Radical { index: idx, .. }) =
                        parent_list.nodes.get_mut(node_index)
                        && idx.as_ref().map(|l| l.is_empty()).unwrap_or(true) {
                            *idx = None;
                            self.selection = Selection::collapsed(Cursor::new(
                                parent_path.with_step(node_index, SlotId::Radicand),
                                0,
                            ));
                            return;
                        }
                parent_list.nodes.remove(node_index);
                for (i, n) in radicand.nodes.into_iter().enumerate() {
                    parent_list.nodes.insert(node_index + i, n);
                }
                let _ = index;
                self.selection = Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
            }
            Node::Delimiter { body, .. }
            | Node::Accent { body, .. }
            | Node::Styled { body, .. } => {
                parent_list.nodes.remove(node_index);
                for (i, n) in body.nodes.into_iter().enumerate() {
                    parent_list.nodes.insert(node_index + i, n);
                }
                self.selection = Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
            }
            Node::Script { mut base, mut sup, mut sub } => {
                if slot == SlotId::Sup && sup.as_ref().map(|l| l.is_empty()).unwrap_or(true) {
                    sup = None;
                } else if slot == SlotId::Sub && sub.as_ref().map(|l| l.is_empty()).unwrap_or(true) {
                    sub = None;
                }
                if sup.is_none() && sub.is_none() {
                    parent_list.nodes.remove(node_index);
                    let base_len = base.nodes.len();
                    for (i, n) in base.nodes.drain(..).enumerate() {
                        parent_list.nodes.insert(node_index + i, n);
                    }
                    self.selection = Selection::collapsed(Cursor::new(
                        parent_path.clone(),
                        node_index + base_len,
                    ));
                } else {
                    parent_list.nodes[node_index] = Node::Script { base, sup, sub };
                    self.selection =
                        Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
                }
            }
            Node::BigOp { .. } => {
                // Step before the big operator
                self.selection = Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
            }
            Node::Matrix { .. } => {
                // Move to previous cell or before matrix
                let slots = node.slots();
                if let Some(pos) = slots.iter().position(|&s| s == slot) {
                    if pos > 0 {
                        let prev_slot = slots[pos - 1];
                        let len = node.slot(prev_slot).map(|l| l.len()).unwrap_or(0);
                        self.selection = Selection::collapsed(Cursor::new(
                            parent_path.with_step(node_index, prev_slot),
                            len,
                        ));
                    } else {
                        self.selection =
                            Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
                    }
                }
            }
            _ => {
                self.selection = Selection::collapsed(Cursor::new(parent_path.clone(), node_index));
            }
        }
    }

    pub fn delete_forward(&mut self) {
        if self.command_input.is_some() {
            self.command_input = None;
            return;
        }
        if self.selection.same_list_range().is_some() {
            self.push_undo();
            self.take_selected_nodes();
            return;
        }
        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        if let Some(list) = resolve_list_mut(&mut self.root, &path)
            && offset < list.len() {
                self.push_undo();
                if let Some(list_m) = resolve_list_mut(&mut self.root, &path) {
                    list_m.nodes.remove(offset);
                }
            }
    }

    // --- Inline CAS & Live Evaluation ---

    fn transform_selection_or_all<F>(&mut self, f: F) -> bool
    where
        F: FnOnce(&rustmath_core::Expr) -> Option<rustmath_core::Expr>,
    {
        if let Some((path, start, end)) = self.selection.same_list_range() {
            let path = path.clone();
            let slice = match resolve_list(&self.root, &path) {
                Some(list) if start < end && end <= list.len() => {
                    MathList::from_nodes(list.nodes[start..end].to_vec())
                }
                _ => return false,
            };
            let Some(expr) = rustmath_core::mathlist_to_expr(&slice).ok() else {
                return false;
            };
            let Some(transformed) = f(&expr) else {
                return false;
            };
            let replacement = rustmath_core::expr_to_mathlist(&transformed);
            if replacement.is_empty() {
                return false;
            }
            self.push_undo();
            if let Some(list) = resolve_list_mut(&mut self.root, &path) {
                let count = replacement.nodes.len();
                list.nodes.splice(start..end, replacement.nodes);
                self.selection = Selection::collapsed(Cursor::new(path, start + count));
                return true;
            }
            return false;
        }

        let Some(expr) = rustmath_core::mathlist_to_expr(&self.root).ok() else {
            return false;
        };
        let Some(transformed) = f(&expr) else {
            return false;
        };
        let replacement = rustmath_core::expr_to_mathlist(&transformed);
        if replacement.is_empty() {
            return false;
        }
        self.push_undo();
        let len = replacement.len();
        self.root = replacement;
        self.selection = Selection::collapsed(Cursor::root(len));
        true
    }

    /// Simplify the selected sub-expression (or entire formula) in-place using symbolic & exact radical/trig rules.
    pub fn simplify_selection_or_all(&mut self) -> bool {
        let ctx = rustmath_core::AssumptionContext::new();
        self.transform_selection_or_all(|e| Some(rustmath_core::simplify_with_assumptions(e, &ctx)))
    }

    /// Expand the selected sub-expression (or entire formula) in-place.
    pub fn expand_selection_or_all(&mut self) -> bool {
        self.transform_selection_or_all(|e| Some(rustmath_core::expand(e)))
    }

    /// Factor the selected univariate polynomial (or entire formula) over `ℚ` in-place.
    pub fn factor_selection_or_all(&mut self) -> bool {
        self.transform_selection_or_all(|e| Some(rustmath_core::factor_expr(e)))
    }

    /// Differentiate the selected sub-expression (or entire formula) with respect to `var` in-place.
    pub fn differentiate_selection_or_all(&mut self, var: &str) -> bool {
        self.transform_selection_or_all(|e| {
            let d = rustmath_core::differentiate(e, var).ok()?;
            Some(rustmath_core::simplify(&d))
        })
    }

    /// Evaluate the current formula and append `= <exact>` or `\approx <approx>` inline.
    /// A selected part is replaced by its value, provided the whole formula keeps its value.
    pub fn evaluate_inline(&mut self) -> Option<rustmath_core::Number> {
        let part = self.selection.same_list_range()
            .map(|(path, start, end)| (path.clone(), start, end))
            .filter(|(path, start, end)| {
                !(path.steps.is_empty() && *start == 0 && *end == self.root.len())
            });
        let target = if let Some((path, start, end)) = &part {
            MathList::from_nodes(resolve_list(&self.root, path)?.nodes[*start..*end].to_vec())
        } else {
            self.root.clone()
        };
        let expr = rustmath_core::mathlist_to_expr(&target).ok()?;
        if matches!(expr, rustmath_core::Expr::Equation(..) | rustmath_core::Expr::Compare(..)) {
            return None;
        }
        let val = rustmath_core::evaluate(&expr, &std::collections::HashMap::new()).ok()?;
        let (value, relation) = number_nodes(&val)?;
        if let Some((path, start, end)) = part {
            let mut root = self.root.clone();
            let end_offset = start + value.len();
            resolve_list_mut(&mut root, &path)?.nodes.splice(start..end, value);
            // `1+2` inside `1+2\cdot 4` is no operand: replacing it would change the formula.
            if !same_value(&self.root, &root) {
                return None;
            }
            self.push_undo();
            self.root = root;
            self.selection = Selection::collapsed(Cursor { path, offset: end_offset });
        } else {
            self.push_undo();
            self.root.push(relation);
            self.root.nodes.extend(value);
            self.selection = Selection::collapsed(Cursor::root(self.root.len()));
        }
        Some(val)
    }
}

/// Editor nodes of a number and the relation that links a formula to it.
fn number_nodes(value: &rustmath_core::Number) -> Option<(Vec<Node>, Node)> {
    let digits = |s: &str| MathList::from_nodes(s.chars().map(Node::char_symbol).collect());
    match value {
        rustmath_core::Number::Exact(r) => {
            let num = digits(&r.num.to_string());
            let nodes = if r.den == 1 {
                num.nodes
            } else {
                vec![Node::Fraction { num, den: digits(&r.den.to_string()), kind: FractionKind::Standard }]
            };
            Some((nodes, Node::char_symbol('=')))
        }
        rustmath_core::Number::Approx(v) => {
            if !v.is_finite() {
                return None;
            }
            let short = |v: f64| {
                let s = format!("{v:.6}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            };
            let text = if *v != 0.0 && !(1e-3..1e15).contains(&v.abs()) {
                let exponent = v.abs().log10().floor() as i32;
                format!("{}\\cdot 10^{{{exponent}}}", short(v / 10f64.powi(exponent)))
            } else {
                short(*v)
            };
            let nodes = rustmath_core::parse_latex(&text).nodes;
            Some((nodes, Node::symbol("≈", r"\approx", SymbolClass::Relation)))
        }
    }
}

/// Compare two formulas at a few points. Formulas that cannot be evaluated count as different.
fn same_value(before: &MathList, after: &MathList) -> bool {
    let (Ok(a), Ok(b)) = (rustmath_core::mathlist_to_expr(before), rustmath_core::mathlist_to_expr(after)) else {
        return false;
    };
    let mut names = std::collections::BTreeSet::new();
    rustmath_core::cas::collect_vars(&a, &mut names);
    let mut compared = 0;
    for shift in [0.37, 1.61, 2.83] {
        let vars = names.iter().enumerate()
            .map(|(i, name)| (name.clone(), shift + 0.71 * i as f64))
            .collect();
        match (rustmath_core::eval(&a, &vars), rustmath_core::eval(&b, &vars)) {
            (Ok(x), Ok(y)) if x.is_finite() && y.is_finite() => {
                if (x - y).abs() > 1e-5 * (1.0 + x.abs()) {
                    return false;
                }
                compared += 1;
            }
            (Err(_), Err(_)) => {}
            _ => return false,
        }
    }
    compared > 0
}

mod navigation;
