//! Parts of salts, and elements that come in pairs.

use super::look::{contradiction, count, is_multiplier, multiplier, text};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Surroundings, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Notation};
use crate::tree::part::Part;

/// `hydrochloride` needs something to be the salt of, and `2HCl` has its number inside.
pub(super) fn correct_salt(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let name = text(tree, node).to_owned();
    let is_alone = tree.surroundings == Surroundings::Alone;
    if is_alone && tree.children(Tree::root()).len() <= 1 {
        return Err(contradiction(format!(
            "\"{name}\" is one part of a salt, and the name has no other"
        )));
    }
    let Some((digit, rest)) = name.split_at_checked(1) else {
        return Ok(());
    };
    let Some(times) = digit.parse::<u16>().ok().filter(|times| *times > 0) else {
        return Ok(());
    };
    let is_multiplied = tree
        .previous_sibling(node)
        .is_some_and(|before| is_multiplier(tree.part(before)));
    if is_multiplied {
        return Err(contradiction(format!(
            "\"{name}\" has two numbers in front of it"
        )));
    }
    let times = tree.add(Node::new(multiplier(times), digit));
    tree.put_before(node, times)?;
    tree.node_mut(node).text = rest.into();
    Ok(())
}

/// `dinitrogen` alone is one molecule.
pub(super) fn correct_pair(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(before) = tree.previous_sibling(node) else {
        return Ok(());
    };
    let leaves = tree.descendants(Tree::root());
    let mut leaves = leaves.filter(|id| tree.children(*id).is_empty());
    let is_whole_name = leaves.by_ref().take(3).count() == 2;
    if count(tree, before) != Some(2) || !is_whole_name {
        return Ok(());
    }
    let atom = tree
        .part(node)
        .group()
        .map(|group| group.structure.as_str());
    let molecule = match atom {
        Some("[H]") => "[H][H]",
        Some("[N]") => "N#N",
        Some("[O]") => "O=O",
        Some("[F]") => "FF",
        Some("[Cl]") => "ClCl",
        Some("[Br]") => "BrBr",
        Some("[I]") => "II",
        _ => return Ok(()),
    };
    let molecule = Notation::new(molecule);
    let molecule = Group::new(GroupKind::SimpleGroup, GroupSubkind::SimpleGroup, molecule);
    let name = text(tree, node).to_owned();
    let molecule = tree.add(Node::new(Part::Group(Box::new(molecule)), &name));
    tree.replace(node, molecule)?;
    tree.detach(before);
    Ok(())
}
