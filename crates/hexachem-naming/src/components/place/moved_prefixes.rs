//! `hydro`, `deoxy` and `epoxy` that stand as substituents of their own. They belong to a ring or
//! a sugar farther on, as in `4a,8a-epoxy-2-methylnaphthalene`.

use super::parts::{group, is_locants, positions, previous_of, refused};
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Prefix {
    Hydro,
    Subtraction,
    Bridge,
}

/// Moves what a substituent without a group holds to the group that it is about, and takes the
/// substituent out of the tree. `removeAndMoveToAppropriateGroupIfHydroSubstituent`,
/// `...IfSubtractivePrefix` and `...IfRingBridge`
pub(in crate::components) fn give_to_group(
    draft: &mut Draft,
    substituent: NodeId,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let holds = |wanted: &dyn Fn(&Part) -> bool| {
        let children = tree.children(substituent);
        children.iter().copied().find(|id| wanted(tree.part(*id)))
    };
    let hydro = holds(&|part| matches!(part, Part::Hydro(_)));
    let subtraction = holds(&|part| matches!(part, Part::Subtraction(_)));
    let bridge = holds(&|part| matches!(part, Part::RingBridge(_)));
    let (kind, first) = match (hydro, subtraction, bridge) {
        (Some(first), _, _) => (Prefix::Hydro, first),
        (None, Some(first), _) => (Prefix::Subtraction, first),
        (None, None, Some(first)) => (Prefix::Bridge, first),
        (None, None, None) => return Err(refused("a substituent has no group")),
    };
    let text = &tree.node(first).text;
    let missing = || refused(format!("there is no group for {text} to apply to"));
    let adjacent = tree.next_sibling(substituent).ok_or_else(missing)?;
    let target = match kind {
        Prefix::Hydro => ring_for_hydro(draft, substituent, first, adjacent)?,
        Prefix::Subtraction => sugar_or_last(tree, substituent),
        Prefix::Bridge => ring_or_last(draft, substituent)?,
    };
    let target = target.and_then(|group| tree.parent(group));
    let target = target.ok_or_else(missing)?;
    move_children(&mut draft.tree, substituent, kind, [adjacent, target])
}

/// The nearest ring, when the prefix belongs to it for sure, otherwise the last one.
fn ring_for_hydro(
    draft: &Draft,
    substituent: NodeId,
    hydro: NodeId,
    adjacent: NodeId,
) -> Result<Option<NodeId>, Refusal> {
    let tree = &draft.tree;
    if let Some(ring) = tree.group_in(adjacent)
        && is_cyclic(draft, ring)?
        && belongs_to_ring(tree, hydro, ring)
    {
        return Ok(Some(ring));
    }
    let after: Vec<_> = tree.siblings_after(substituent).collect();
    for unit in after.into_iter().rev() {
        if let Some(ring) = tree.group_in(unit)
            && is_cyclic(draft, ring)?
        {
            return Ok(Some(ring));
        }
    }
    Ok(None)
}

fn belongs_to_ring(tree: &Tree, hydro: NodeId, ring: NodeId) -> bool {
    let before = tree.previous_sibling(hydro);
    let before = before.and_then(|before| positions(tree, before));
    if before.is_some_and(|at| at.len() == 1) {
        // The position is that of the whole, as in `4-decahydro-1-naphthalenyl`.
        return true;
    }
    let in_front = previous_of(tree, ring, is_locants);
    let Some(in_front) = in_front.and_then(|node| positions(tree, node)) else {
        return true;
    };
    let is_expected = group(tree, ring).is_some_and(|ring| {
        let is_one = |locant| matches!(in_front, [only] if only == locant);
        ring.front_locants.iter().any(is_one)
    });
    is_expected || is_benzo(tree, ring)
}

/// `benzo` of a ring such as `1,4-benzodioxin`, without letters for the shared bond.
fn is_benzo(tree: &Tree, ring: NodeId) -> bool {
    let is_part = group(tree, ring).is_some_and(|ring| ring.subkind == GroupSubkind::FusionRing);
    let next = tree.next_sibling(ring).map(|next| tree.part(next));
    let is_fused_by_name = matches!(next, Some(Part::WrittenFusion));
    let text = tree.node(ring).text.as_ref();
    is_part && matches!(text, "benzo" | "benz") && !is_fused_by_name
}

fn groups_after(tree: &Tree, substituent: NodeId) -> impl Iterator<Item = NodeId> {
    let after = tree.siblings_after(substituent);
    after.filter_map(|unit| tree.group_in(unit))
}

/// Whether nothing between the start of its part and the group is a position.
fn has_no_position(tree: &Tree, group: NodeId) -> bool {
    previous_of(tree, group, is_locants).is_none()
}

/// The first sugar, nucleoside or amino acid without a position of its own, then the last such
/// group, then the last group of any kind.
fn sugar_or_last(tree: &Tree, substituent: NodeId) -> Option<NodeId> {
    let is_biochemical = |node: &NodeId| {
        group(tree, *node).is_some_and(|group| {
            group.subkind == GroupSubkind::Biochemical
                || matches!(group.kind, GroupKind::Carbohydrate | GroupKind::AminoAcid)
        })
    };
    let mut sugars = groups_after(tree, substituent).filter(is_biochemical);
    let free = sugars.find(|group| has_no_position(tree, *group));
    let last = || {
        let groups = groups_after(tree, substituent);
        groups.filter(is_biochemical).last()
    };
    free.or_else(last)
        .or_else(|| groups_after(tree, substituent).last())
}

/// The first ring without a position of its own, then the last group.
fn ring_or_last(draft: &Draft, substituent: NodeId) -> Result<Option<NodeId>, Refusal> {
    for group in groups_after(&draft.tree, substituent) {
        if has_no_position(&draft.tree, group) && is_cyclic(draft, group)? {
            return Ok(Some(group));
        }
    }
    Ok(groups_after(&draft.tree, substituent).last())
}

/// `containsCyclicAtoms`
fn is_cyclic(draft: &Draft, group: NodeId) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(group)?).atoms();
    Ok(atoms.iter().any(|atom| shop.atom(*atom).in_ring))
}

/// Puts the parts in front of the next part or, when that is not the target, the prefixes in front
/// of the target and the stereochemistry before them in front of the next part.
fn move_children(
    tree: &mut Tree,
    substituent: NodeId,
    kind: Prefix,
    [adjacent, target]: [NodeId; 2],
) -> Result<(), Refusal> {
    let mut is_prefix = true;
    for child in tree.children(substituent).to_vec().into_iter().rev() {
        let part = tree.part(child);
        if *part == Part::Hyphen {
            continue;
        }
        if target == adjacent || is_prefix && moves_with(kind, part) {
            tree.prepend(target, child)?;
        } else if matches!(part, Part::Stereo(_)) {
            is_prefix = false;
            tree.prepend(adjacent, child)?;
        } else {
            let text = &tree.node(child).text;
            return Err(refused(format!("{text} cannot stand before a prefix")));
        }
    }
    tree.detach(substituent);
    Ok(())
}

fn moves_with(kind: Prefix, part: &Part) -> bool {
    match kind {
        Prefix::Hydro => matches!(part, Part::Hydro(_)),
        Prefix::Subtraction => matches!(part, Part::Subtraction(_)),
        Prefix::Bridge => matches!(
            part,
            Part::RingBridge(_) | Part::WrittenLocantSets | Part::Locants { .. }
        ),
    }
}
