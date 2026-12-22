//! What the rules ask about the parts of a name.

use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::Group;
use crate::tree::part::{BracketOrigin, Part};

pub(in crate::components) use crate::draft::titles::refused;

/// The positions that a part of the name writes.
pub(in crate::components) fn positions(tree: &Tree, node: NodeId) -> Option<&[Locant]> {
    if let Part::Locants { at, .. } = tree.part(node) {
        Some(at)
    } else {
        None
    }
}

/// How many times a multiplier asks for the next part.
pub(in crate::components) fn multiplier(tree: &Tree, node: NodeId) -> Option<u16> {
    if let Part::Multiplier(multiplier) = tree.part(node) {
        Some(multiplier.count)
    } else {
        None
    }
}

/// The group of a node that is one, but not one that takes the place of a suffix.
pub(in crate::components) fn group(tree: &Tree, node: NodeId) -> Option<&Group> {
    if let Part::Group(group) = tree.part(node) {
        Some(group)
    } else {
        None
    }
}

pub(in crate::components) fn group_mut(
    tree: &mut Tree,
    node: NodeId,
) -> Result<&mut Group, Refusal> {
    let group = tree.node_mut(node).part.group_mut();
    group.ok_or_else(|| refused("a group was expected"))
}

/// Whether a part is a bracket, a substituent or a root. `isSubBracketOrRoot`
pub(in crate::components) fn is_unit(part: &Part) -> bool {
    matches!(part, Part::Bracket(_) | Part::Substituent | Part::Root)
}

pub(in crate::components) fn is_group(part: &Part) -> bool {
    matches!(part, Part::Group(_))
}

pub(in crate::components) fn is_suffix(part: &Part) -> bool {
    matches!(part, Part::Suffix(_))
}

pub(in crate::components) fn is_locants(part: &Part) -> bool {
    matches!(part, Part::Locants { .. })
}

/// What a part holds directly, of one kind.
pub(in crate::components) fn children(
    tree: &Tree,
    node: NodeId,
    wanted: impl Fn(&Part) -> bool,
) -> Vec<NodeId> {
    let children = tree.children(node).iter().copied();
    children.filter(|child| wanted(tree.part(*child))).collect()
}

pub(in crate::components) fn first_child(tree: &Tree, node: NodeId) -> Option<NodeId> {
    tree.children(node).first().copied()
}

/// The first group directly in a substituent or a root.
pub(in crate::components) fn group_of(tree: &Tree, node: NodeId) -> Result<NodeId, Refusal> {
    tree.group_in(node)
        .ok_or_else(|| refused("a part of the name has no group"))
}

/// The last group of a word, a bracket, a substituent or a root: the one that the other parts
/// belong to. `StructureBuildingMethods.findRightMostGroupInSubBracketOrRoot`
pub(in crate::components) fn last_group(tree: &Tree, node: NodeId) -> Result<NodeId, Refusal> {
    let group = tree.last_group(node);
    group.ok_or_else(|| refused("a bracket has no group"))
}

/// The next part of one kind with the same parent. `OpsinTools.getNextSibling(element, name)`
pub(in crate::components) fn next_of(
    tree: &Tree,
    node: NodeId,
    wanted: impl Fn(&Part) -> bool,
) -> Option<NodeId> {
    let mut after = tree.siblings_after(node);
    after.find(|other| wanted(tree.part(*other)))
}

/// `OpsinTools.getPreviousSibling(element, name)`
pub(in crate::components) fn previous_of(
    tree: &Tree,
    node: NodeId,
    wanted: impl Fn(&Part) -> bool,
) -> Option<NodeId> {
    let mut before = tree.siblings_before(node);
    before.find(|other| wanted(tree.part(*other)))
}

/// Puts neighbouring parts, in the order of the name, into a new bracket at the place of the first.
pub(in crate::components) fn enclose(
    tree: &mut Tree,
    parts: &[NodeId],
    origin: BracketOrigin,
) -> Result<NodeId, Refusal> {
    let nothing = || refused("there is nothing to put into a bracket");
    let first = parts.first().ok_or_else(nothing)?;
    let bracket = tree.add(Node::added(Part::Bracket(origin)));
    tree.put_before(*first, bracket)?;
    for part in parts {
        tree.append(bracket, *part)?;
    }
    Ok(bracket)
}

/// The brackets and substituents right before a part, in the order of the name.
pub(in crate::components) fn units_before(tree: &Tree, node: NodeId) -> Vec<NodeId> {
    let is_before = |part: &Part| matches!(part, Part::Bracket(_) | Part::Substituent);
    let before = tree.siblings_before(node);
    let mut units: Vec<_> = before
        .take_while(|other| is_before(tree.part(*other)))
        .collect();
    units.reverse();
    units
}

/// All letters of a part and of what it holds. `Element.getValue`
pub(in crate::components) fn letters(tree: &Tree, node: NodeId) -> String {
    if tree.children(node).is_empty() {
        return tree.node(node).text.to_string();
    }
    let inside = tree.descendants(node);
    let leaves = inside.filter(|part| tree.children(*part).is_empty());
    leaves.map(|leaf| tree.node(leaf).text.as_ref()).collect()
}
