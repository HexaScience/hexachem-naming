//! Alkyl groups in a row: `ethylmethylamine` has two substituents, and `methylethyl` is one.

use super::irregular::ends_with_joiner;
use super::parts::{group, is_suffix, multiplier, next_of, positions, refused};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;

/// Whether two alkyl groups stand side by side, so that no bracket belongs around them. `unit` is
/// the substituent or the bracket of `previous`. `substituentsAreEndToEndAlkyls`
pub(super) fn are_side_by_side(
    draft: &Draft,
    current: NodeId,
    previous: NodeId,
    unit: NodeId,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    if !may_be_alkyl(tree, current)
        || !may_be_alkyl(tree, previous)
        || ends_with_joiner(draft, previous)
    {
        return Ok(false);
    }
    let is_term = |id: &NodeId| matches!(tree.part(*id), Part::Stereo(_));
    let mut inside = tree.children(unit).iter().copied();
    let first = inside.find(|id| !is_term(id));
    let Some((node, at)) = first.and_then(|id| Some((id, positions(tree, id)?))) else {
        return Ok(true);
    };
    let count = tree
        .next_sibling(node)
        .and_then(|next| multiplier(tree, next));
    // With a position, the first group binds to the second one, as in `1,1-dimethylethyl`, or
    // both make a chain, as in `formylmethyl`. Two names mean something else.
    let fragment = draft.fragment_of(current)?;
    let has = |locant: &Locant| draft.workshop.atom_at(fragment, locant).is_some();
    let is_for_other = !at.iter().all(has);
    let is_even = count.is_none_or(|count| usize::from(count) == at.len());
    if is_for_other && is_even && is_simple_alkyl(tree, current) && is_simple_alkyl(tree, previous)
    {
        // `N,N-diethylmethylphosphonamidate`
        return Ok(true);
    }
    // `3-dimethylethoxysilylpropyl`
    Ok(count == Some(2) && is_before_silicon(draft, current)?)
}

fn is_before_silicon(draft: &Draft, node: NodeId) -> Result<bool, Refusal> {
    let Some(next) = draft.tree.next_group(node) else {
        return Ok(false);
    };
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(next)?).atoms();
    let is_silicon = |atom| shop.atom(atom).element.known() == Some(Element::SILICON);
    Ok(matches!(*atoms, [only] if is_silicon(only)))
}

fn is_alkane(tree: &Tree, node: NodeId) -> bool {
    group(tree, node).is_some_and(|group| {
        group.kind == GroupKind::Chain && group.subkind == GroupSubkind::AlkaneStem
    })
}

fn may_be_alkyl(tree: &Tree, node: NodeId) -> bool {
    let is_acid = group(tree, node).is_some_and(|group| group.kind == GroupKind::AcidStem);
    is_acid || is_alkane(tree, node)
}

/// `isSimpleAlkyl`
pub(super) fn is_simple_alkyl(tree: &Tree, node: NodeId) -> bool {
    let suffix = next_of(tree, node, is_suffix);
    is_alkane(tree, node) && suffix.is_some_and(|it| tree.node(it).text.as_ref() == "yl")
}

/// Whether a root is an alkane without anything else, such as `ethane`. `isSimpleAlkane`
pub(super) fn is_simple_alkane(tree: &Tree, root: NodeId) -> bool {
    let [node, ending] = *tree.children(root) else {
        return false;
    };
    *tree.part(root) == Part::Root
        && is_alkane(tree, node)
        && *tree.part(ending) == Part::Unsaturation(BondOrder::Single)
}

/// The first part of a unit, which every unit has.
pub(super) fn first_part(tree: &Tree, unit: NodeId) -> Result<NodeId, Refusal> {
    let first = tree.children(unit).first().copied();
    first.ok_or_else(|| refused("a part of the name is empty"))
}
