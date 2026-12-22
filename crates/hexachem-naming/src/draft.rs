//! One interpretation of a name while the stages work on it.

use crate::fragment::Workshop;
use crate::reading::Doubt;
use crate::tree::arena::Tree;

/// The tree of a name and the fragments that it has given so far.
///
/// The stages change both together: a group of the tree owns a fragment, and moving a bracket
/// decides which fragments meet.
#[derive(Debug)]
pub(crate) struct Draft {
    pub(crate) tree: Tree,
    pub(crate) workshop: Workshop,
    /// What was unclear. The reader prefers an interpretation without doubts.
    pub(crate) doubts: Vec<Doubt>,
}

impl Draft {
    pub(crate) fn new(tree: Tree) -> Self {
        Self {
            tree,
            workshop: Workshop::default(),
            doubts: Vec::new(),
        }
    }
}
