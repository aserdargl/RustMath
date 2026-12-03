use serde::{Deserialize, Serialize};

use crate::ast::{MathList, Node, SlotId};

/// A single step descending from a `MathList` into one of its child nodes' slots.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct PathStep {
    /// Index of the node inside the current `MathList`.
    pub node_index: usize,
    /// Which child slot of that node we descend into.
    pub slot: SlotId,
}

/// Full hierarchical path to a `MathList` inside the root document.
/// An empty `steps` vector refers to the root `MathList`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub struct Path {
    pub steps: Vec<PathStep>,
}

impl Path {
    pub fn root() -> Self {
        Self { steps: Vec::new() }
    }

    pub fn push(&mut self, node_index: usize, slot: SlotId) {
        self.steps.push(PathStep { node_index, slot });
    }

    pub fn with_step(&self, node_index: usize, slot: SlotId) -> Self {
        let mut next = self.clone();
        next.push(node_index, slot);
        next
    }

    pub fn parent(&self) -> Option<(Path, PathStep)> {
        if self.steps.is_empty() {
            return None;
        }
        let mut p = self.clone();
        let last = p.steps.pop()?;
        Some((p, last))
    }

    pub fn is_root(&self) -> bool {
        self.steps.is_empty()
    }
}

/// Caret position inside the editable AST: a `Path` to a `MathList` and an insertion `offset` (0..=len).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub struct Cursor {
    pub path: Path,
    pub offset: usize,
}

impl Cursor {
    pub fn new(path: Path, offset: usize) -> Self {
        Self { path, offset }
    }

    pub fn root(offset: usize) -> Self {
        Self {
            path: Path::root(),
            offset,
        }
    }
}

/// Optional selection anchored at `anchor` and extending to `focus` (current cursor).
/// Currently supports intra-list range selections cleanly (and collapses gracefully on cross-slot moves).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Selection {
    pub anchor: Cursor,
    pub focus: Cursor,
}

impl Selection {
    pub fn collapsed(cursor: Cursor) -> Self {
        Self {
            anchor: cursor.clone(),
            focus: cursor,
        }
    }

    pub fn is_collapsed(&self) -> bool {
        self.anchor == self.focus
    }

    /// If anchor and focus are in the same `MathList` and non-empty, returns `(path, start, end)`.
    pub fn same_list_range(&self) -> Option<(&Path, usize, usize)> {
        if self.anchor.path == self.focus.path && self.anchor.offset != self.focus.offset {
            let start = self.anchor.offset.min(self.focus.offset);
            let end = self.anchor.offset.max(self.focus.offset);
            Some((&self.focus.path, start, end))
        } else {
            None
        }
    }
}

/// Resolve an immutable reference to the `MathList` at `path`.
pub fn resolve_list<'a>(root: &'a MathList, path: &Path) -> Option<&'a MathList> {
    let mut current = root;
    for step in &path.steps {
        let node = current.nodes.get(step.node_index)?;
        current = node.slot(step.slot)?;
    }
    Some(current)
}

/// Resolve a mutable reference to the `MathList` at `path`.
pub fn resolve_list_mut<'a>(root: &'a mut MathList, path: &Path) -> Option<&'a mut MathList> {
    let mut current = root;
    for step in &path.steps {
        let node = current.nodes.get_mut(step.node_index)?;
        current = node.slot_mut(step.slot)?;
    }
    Some(current)
}

/// Resolve the parent `Node` that owns the list at `path` (if `path` is not root).
pub fn resolve_parent_node<'a>(root: &'a MathList, path: &Path) -> Option<(&'a Node, SlotId)> {
    let (parent_path, last) = path.parent()?;
    let list = resolve_list(root, &parent_path)?;
    let node = list.nodes.get(last.node_index)?;
    Some((node, last.slot))
}

/// Resolve a mutable reference to the parent `Node` that owns the list at `path`.
pub fn resolve_parent_node_mut<'a>(
    root: &'a mut MathList,
    path: &Path,
) -> Option<(&'a mut Node, SlotId)> {
    let (parent_path, last) = path.parent()?;
    let list = resolve_list_mut(root, &parent_path)?;
    let node = list.nodes.get_mut(last.node_index)?;
    Some((node, last.slot))
}

/// Collect all empty slots (or explicit `Node::Placeholder`) in reading order for Tab navigation.
pub fn collect_tab_stops(root: &MathList) -> Vec<Cursor> {
    fn walk(list: &MathList, path: &Path, out: &mut Vec<Cursor>) {
        if list.is_empty() && !path.is_root() {
            out.push(Cursor::new(path.clone(), 0));
            return;
        }
        for (i, node) in list.nodes.iter().enumerate() {
            if matches!(node, Node::Placeholder) {
                out.push(Cursor::new(path.clone(), i));
            } else {
                for slot in node.slots() {
                    if let Some(child) = node.slot(slot) {
                        let child_path = path.with_step(i, slot);
                        walk(child, &child_path, out);
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    walk(root, &Path::root(), &mut out);
    out
}

/// Clamp a cursor so its path and offset are always valid inside `root`.
pub fn clamp_cursor(root: &MathList, cursor: &Cursor) -> Cursor {
    let mut path = cursor.path.clone();
    while !path.is_root() {
        if let Some(list) = resolve_list(root, &path) {
            return Cursor::new(path, cursor.offset.min(list.len()));
        }
        path.steps.pop();
    }
    Cursor::root(cursor.offset.min(root.len()))
}
