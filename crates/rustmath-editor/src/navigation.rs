use super::*;

impl MathEditor {
    // --- Structural Navigation ---

    pub fn move_left(&mut self, extend_selection: bool) {
        if self.command_input.is_some() {
            self.command_input = None;
            return;
        }
        if !extend_selection
            && let Some((path, start, _)) = self.selection.same_list_range() {
                let p = path.clone();
                self.selection = Selection::collapsed(Cursor::new(p, start));
                return;
            }

        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;

        if extend_selection {
            if offset > 0 {
                self.selection.focus.offset = offset - 1;
            }
            return;
        }

        if offset > 0 {
            if let Some(list) = resolve_list(&self.root, &path) {
                let prev = &list.nodes[offset - 1];
                let slots = prev.slots();
                if let Some(&last_slot) = slots.last() {
                    let len = prev.slot(last_slot).map(|l| l.len()).unwrap_or(0);
                    self.selection = Selection::collapsed(Cursor::new(
                        path.with_step(offset - 1, last_slot),
                        len,
                    ));
                    return;
                }
            }
            self.selection = Selection::collapsed(Cursor::new(path, offset - 1));
            return;
        }

        // At offset 0: move to previous sibling slot of parent node, or exit left of parent node
        if let Some((parent_path, last)) = path.parent() {
            if let Some(parent_list) = resolve_list(&self.root, &parent_path)
                && let Some(parent_node) = parent_list.nodes.get(last.node_index) {
                    let slots = parent_node.slots();
                    if let Some(idx) = slots.iter().position(|&s| s == last.slot)
                        && idx > 0 {
                            let prev_slot = slots[idx - 1];
                            let len = parent_node.slot(prev_slot).map(|l| l.len()).unwrap_or(0);
                            self.selection = Selection::collapsed(Cursor::new(
                                parent_path.with_step(last.node_index, prev_slot),
                                len,
                            ));
                            return;
                        }
                }
            self.selection = Selection::collapsed(Cursor::new(parent_path, last.node_index));
        }
    }

    pub fn move_right(&mut self, extend_selection: bool) {
        if self.command_input.is_some() {
            self.commit_command_mode();
            return;
        }
        if !extend_selection
            && let Some((path, _, end)) = self.selection.same_list_range() {
                let p = path.clone();
                self.selection = Selection::collapsed(Cursor::new(p, end));
                return;
            }

        let path = self.selection.focus.path.clone();
        let offset = self.selection.focus.offset;
        let list_len = resolve_list(&self.root, &path).map(|l| l.len()).unwrap_or(0);

        if extend_selection {
            if offset < list_len {
                self.selection.focus.offset = offset + 1;
            }
            return;
        }

        if offset < list_len {
            if let Some(list) = resolve_list(&self.root, &path) {
                let next = &list.nodes[offset];
                let slots = next.slots();
                if let Some(&first_slot) = slots.first() {
                    self.selection = Selection::collapsed(Cursor::new(
                        path.with_step(offset, first_slot),
                        0,
                    ));
                    return;
                }
            }
            self.selection = Selection::collapsed(Cursor::new(path, offset + 1));
            return;
        }

        // At end of list: move to next sibling slot of parent node, or exit right of parent node
        if let Some((parent_path, last)) = path.parent() {
            if let Some(parent_list) = resolve_list(&self.root, &parent_path)
                && let Some(parent_node) = parent_list.nodes.get(last.node_index) {
                    let slots = parent_node.slots();
                    if let Some(idx) = slots.iter().position(|&s| s == last.slot)
                        && idx + 1 < slots.len() {
                            let next_slot = slots[idx + 1];
                            self.selection = Selection::collapsed(Cursor::new(
                                parent_path.with_step(last.node_index, next_slot),
                                0,
                            ));
                            return;
                        }
                }
            self.selection = Selection::collapsed(Cursor::new(parent_path, last.node_index + 1));
        }
    }

    pub fn move_up(&mut self) {
        if self.command_input.is_some() {
            self.command_move_selection(-1);
            return;
        }
        let mut p = self.selection.focus.path.clone();
        while let Some((parent_path, last)) = p.parent() {
            if let Some(parent_list) = resolve_list(&self.root, &parent_path)
                && let Some(node) = parent_list.nodes.get(last.node_index) {
                    let target = match (node, last.slot) {
                        (Node::Fraction { .. }, SlotId::Den) => Some(SlotId::Num),
                        (Node::Script { sup: Some(_), .. }, SlotId::Sub | SlotId::Base) => {
                            Some(SlotId::Sup)
                        }
                        (Node::BigOp { upper: Some(_), .. }, SlotId::Lower) => Some(SlotId::Upper),
                        (Node::Matrix { .. }, SlotId::Cell(r, c)) if r > 0 => {
                            Some(SlotId::Cell(r - 1, c))
                        }
                        _ => None,
                    };
                    if let Some(t) = target {
                        let len = node.slot(t).map(|l| l.len()).unwrap_or(0);
                        self.selection = Selection::collapsed(Cursor::new(
                            parent_path.with_step(last.node_index, t),
                            len,
                        ));
                        return;
                    }
                }
            p = parent_path;
        }
    }

    pub fn move_down(&mut self) {
        if self.command_input.is_some() {
            self.command_move_selection(1);
            return;
        }
        let mut p = self.selection.focus.path.clone();
        while let Some((parent_path, last)) = p.parent() {
            if let Some(parent_list) = resolve_list(&self.root, &parent_path)
                && let Some(node) = parent_list.nodes.get(last.node_index) {
                    let target = match (node, last.slot) {
                        (Node::Fraction { .. }, SlotId::Num) => Some(SlotId::Den),
                        (Node::Script { sub: Some(_), .. }, SlotId::Sup | SlotId::Base) => {
                            Some(SlotId::Sub)
                        }
                        (Node::BigOp { lower: Some(_), .. }, SlotId::Upper) => Some(SlotId::Lower),
                        (Node::Matrix { rows, .. }, SlotId::Cell(r, c)) if r + 1 < rows.len() => {
                            Some(SlotId::Cell(r + 1, c))
                        }
                        _ => None,
                    };
                    if let Some(t) = target {
                        let len = node.slot(t).map(|l| l.len()).unwrap_or(0);
                        self.selection = Selection::collapsed(Cursor::new(
                            parent_path.with_step(last.node_index, t),
                            len,
                        ));
                        return;
                    }
                }
            p = parent_path;
        }
    }

    pub fn move_home(&mut self, extend_selection: bool) {
        let path = self.selection.focus.path.clone();
        if extend_selection {
            self.selection.focus = Cursor::new(path, 0);
        } else {
            self.selection = Selection::collapsed(Cursor::new(path, 0));
        }
    }

    pub fn move_end(&mut self, extend_selection: bool) {
        let path = self.selection.focus.path.clone();
        let len = resolve_list(&self.root, &path).map(|l| l.len()).unwrap_or(0);
        if extend_selection {
            self.selection.focus = Cursor::new(path, len);
        } else {
            self.selection = Selection::collapsed(Cursor::new(path, len));
        }
    }

    /// Tab / Shift+Tab: inside a matrix, move cell-by-cell; otherwise jump to next/previous
    /// empty placeholder or step out of current slot cleanly.
    pub fn tab_next(&mut self, backwards: bool) {
        if self.command_input.is_some() {
            self.commit_command_mode();
            return;
        }
        // Inside a matrix: effortless Excel/Word-style cell-by-cell Tab navigation!
        if let Some((cell_path, r, c)) = self.find_enclosing_matrix()
            && let Some((Node::Matrix { rows, .. }, _)) = resolve_parent_node(&self.root, &cell_path)
            {
                let nrows = rows.len();
                let ncols = rows.first().map(|row| row.len()).unwrap_or(1);
                let flat = r * ncols + c;
                let total = nrows * ncols;
                if let Some((parent_path, last)) = cell_path.parent() {
                    if !backwards {
                        if flat + 1 < total {
                            let next = flat + 1;
                            let nr = next / ncols;
                            let nc = next % ncols;
                            let len = rows[nr][nc].len();
                            self.selection = Selection::collapsed(Cursor::new(
                                parent_path.with_step(last.node_index, SlotId::Cell(nr, nc)),
                                len,
                            ));
                        } else {
                            // Step out right of matrix
                            self.selection = Selection::collapsed(Cursor::new(
                                parent_path,
                                last.node_index + 1,
                            ));
                        }
                    } else if flat > 0 {
                        let prev = flat - 1;
                        let pr = prev / ncols;
                        let pc = prev % ncols;
                        let len = rows[pr][pc].len();
                        self.selection = Selection::collapsed(Cursor::new(
                            parent_path.with_step(last.node_index, SlotId::Cell(pr, pc)),
                            len,
                        ));
                    } else {
                        self.selection =
                            Selection::collapsed(Cursor::new(parent_path, last.node_index));
                    }
                    return;
                }
            }
        let stops = collect_tab_stops(&self.root);
        if !stops.is_empty() {
            if let Some(idx) = stops.iter().position(|c| c == &self.selection.focus) {
                let next_idx = if backwards {
                    (idx + stops.len() - 1) % stops.len()
                } else {
                    (idx + 1) % stops.len()
                };
                self.selection = Selection::collapsed(stops[next_idx].clone());
                return;
            } else {
                let chosen = if backwards {
                    stops.last().unwrap().clone()
                } else {
                    stops[0].clone()
                };
                self.selection = Selection::collapsed(chosen);
                return;
            }
        }
        if backwards {
            self.move_left(false);
        } else {
            self.move_right(false);
        }
    }

}
