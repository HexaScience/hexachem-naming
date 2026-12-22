//! Small questions about a node and the parts beside it.

use super::locant_text::split_positions;
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{Group, GroupTrait};
use crate::tree::part::Part;
use crate::tree::suffixes::Suffix;
use crate::tree::terms::{Multiplier, MultiplierKind};

pub(super) fn contradiction(reason: impl Into<String>) -> Refusal {
    Refusal::Contradiction(reason.into())
}

/// Pays for a loop whose length is a number of the name.
pub(super) fn pay(budget: &mut Budget, steps: usize) -> Result<(), Refusal> {
    budget.spend(u64::try_from(steps).unwrap_or(u64::MAX))
}

/// The letters that gave the part.
pub(super) fn text(tree: &Tree, node: NodeId) -> &str {
    &tree.node(node).text
}

/// Both texts in a row, for a message or for a part that takes the place of both.
pub(super) fn joined(tree: &Tree, first: NodeId, second: NodeId) -> String {
    format!("{}{}", text(tree, first), text(tree, second))
}

/// The children of one kind. A list of its own, because the steps move nodes while they walk.
pub(super) fn children_where(
    tree: &Tree,
    holder: NodeId,
    wanted: impl Fn(&Part) -> bool,
) -> Vec<NodeId> {
    let children = tree.children(holder).iter().copied();
    children.filter(|child| wanted(tree.part(*child))).collect()
}

/// The nearest part behind a node that is not one of those to pass over.
/// `OpsinTools.getNextSiblingIgnoringCertainElements`
pub(super) fn next_except(
    tree: &Tree,
    node: NodeId,
    passed: impl Fn(&Part) -> bool,
) -> Option<NodeId> {
    let mut siblings = tree.siblings_after(node);
    siblings.find(|sibling| !passed(tree.part(*sibling)))
}

/// `OpsinTools.getPreviousSiblingIgnoringCertainElements`
pub(super) fn previous_except(
    tree: &Tree,
    node: NodeId,
    passed: impl Fn(&Part) -> bool,
) -> Option<NodeId> {
    let mut siblings = tree.siblings_before(node);
    siblings.find(|sibling| !passed(tree.part(*sibling)))
}

pub(super) const fn is_group(part: &Part) -> bool {
    matches!(part, Part::Group(_))
}

pub(super) const fn is_suffix(part: &Part) -> bool {
    matches!(part, Part::Suffix(_))
}

pub(super) const fn is_multiplier(part: &Part) -> bool {
    matches!(part, Part::Multiplier(_))
}

pub(super) const fn is_locants(part: &Part) -> bool {
    matches!(part, Part::WrittenLocants(_) | Part::Locants { .. })
}

/// The group, but not one that takes the place of a suffix.
pub(super) fn group(tree: &Tree, node: NodeId) -> Option<&Group> {
    if let Part::Group(group) = tree.part(node) {
        Some(group)
    } else {
        None
    }
}

pub(super) fn suffix(tree: &Tree, node: NodeId) -> Option<&Suffix> {
    tree.part(node).suffix()
}

pub(super) fn suffix_mut(tree: &mut Tree, node: NodeId) -> Option<&mut Suffix> {
    if let Part::Suffix(suffix) = &mut tree.node_mut(node).part {
        Some(suffix)
    } else {
        None
    }
}

/// The number of a multiplier.
pub(super) fn count(tree: &Tree, node: NodeId) -> Option<u16> {
    if let Part::Multiplier(multiplier) = tree.part(node) {
        Some(multiplier.count)
    } else {
        None
    }
}

/// A multiplier that a rule adds.
pub(super) const fn multiplier(count: u16) -> Part {
    Part::Multiplier(Multiplier {
        kind: MultiplierKind::Basic,
        count,
    })
}

/// The positions that a part of the name lists, once they are read.
pub(super) fn positions(tree: &Tree, node: NodeId) -> Option<&[Locant]> {
    if let Part::Locants { at, .. } = tree.part(node) {
        Some(at)
    } else {
        None
    }
}

/// How many positions a part lists, read or not.
pub(super) fn position_count(tree: &Tree, node: NodeId) -> Option<usize> {
    if matches!(tree.part(node), Part::WrittenLocants(_)) {
        return Some(split_positions(text(tree, node)).len());
    }
    positions(tree, node).map(<[Locant]>::len)
}

/// Moves parts to the start of `parent` and keeps their order.
pub(super) fn move_to_front(
    tree: &mut Tree,
    parent: NodeId,
    nodes: &[NodeId],
) -> Result<(), Refusal> {
    for node in nodes.iter().rev() {
        tree.prepend(parent, *node)?;
    }
    Ok(())
}

pub(super) fn lose_trait(group: &mut Group, lost: GroupTrait) {
    group.traits.retain(|kept| *kept != lost);
}
