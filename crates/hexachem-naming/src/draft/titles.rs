//! The names of parts in doubts and refusals.

use crate::draft::Draft;
use crate::fragment::fragments::FragmentId;
use crate::reading::Doubt;
use crate::tree::arena::NodeId;

pub(crate) use crate::reading::refused;

impl Draft {
    /// The letters of a part, as `propan`.
    pub(crate) fn title(&self, node: NodeId) -> &str {
        &self.tree.node(node).text
    }

    /// The letters of the group that a fragment belongs to.
    pub(crate) fn title_of(&self, fragment: FragmentId) -> &str {
        self.group_of(fragment)
            .map_or("a group", |group| self.title(group))
    }

    /// Notes that the name has more than one meaning, and that one of them was taken.
    /// `BuildState.addIsAmbiguous`
    pub(crate) fn doubt(&mut self, reason: String) {
        self.doubts.push(Doubt::Ambiguous(reason));
    }

    /// Notes a choice that the words of the name do not explain: another way to read them would be
    /// no better.
    pub(crate) fn doubt_structure(&mut self, reason: String) {
        self.doubt(reason);
        self.structure_doubts += 1;
    }
}
