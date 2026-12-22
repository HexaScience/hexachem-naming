//! The positions that are not about the multiplier behind them.

use super::meaning::listed;
use super::parts::{
    children, first_child, group, group_mut, is_group, multiplier, next_of, refused,
};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{AtomRank, GroupSubkind, GroupTrait};
use crate::tree::part::Part;
use crate::tree::suffixes::SuffixShape;
use crate::tree::terms::{Hydro, Subtraction};

/// Finds another part that needs exactly these positions, and gives them to it when it is near.
/// False when there is none. `checkSpecialLocantUses`
pub(super) fn use_elsewhere(
    draft: &mut Draft,
    node: NodeId,
    at: &[Locant],
    last: NodeId,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let (next, heteroatoms) = behind_heteroatoms(tree, node);
    let next_group = next.filter(|next| is_group(tree.part(*next)));
    if let Some(next) = next_group {
        let is = |kind| group(tree, next).is_some_and(|group| group.subkind == kind);
        let has_ends = group(tree, next).is_some_and(|group| !group.open_ends.is_empty());
        if is(GroupSubkind::HantzschWidman) && (heteroatoms == at.len() || heteroatoms > 1) {
            return Ok(heteroatoms == at.len());
        }
        if heteroatoms == 0 && has_ends {
            if place_open_ends(draft, next, at)? {
                draft.tree.detach(node);
                return Ok(true);
            }
        } else if matches!(tree.node(next).text.as_ref(), "benz" | "benzo")
            && next_of(tree, next, is_group).is_some()
        {
            // `1,2-benzothiazole`, but not `benzyl`
            return Ok(true);
        }
    } else if let Some(next) = next
        && let Some(is_left) = use_by_part(&mut draft.tree, next, at)?
    {
        if !is_left {
            draft.tree.detach(node);
        }
        return Ok(true);
    }
    if give_to_multiplied_root(&mut draft.tree, node, at, last)? {
        return Ok(true);
    }
    if let (Some(next), 2) = (next_group, at.len()) {
        let next = group_mut(&mut draft.tree, next)?;
        if next.subkind == GroupSubkind::EpoxyLike || next.has(GroupTrait::IminoLike) {
            next.subkind = GroupSubkind::EpoxyLike;
            return Ok(true);
        }
    }
    move_into_bracket(&mut draft.tree, node, at)
}

/// The first part behind the positions that is not a heteroatom of a ring name, and the number of
/// these heteroatoms.
fn behind_heteroatoms(tree: &Tree, node: NodeId) -> (Option<NodeId>, usize) {
    let mut count = 0_usize;
    let mut times = 1;
    for after in tree.siblings_after(node) {
        if matches!(tree.part(after), Part::Heteroatom(_)) {
            count = count.saturating_add(times);
            times = 1;
        } else if let Some(number) = multiplier(tree, after) {
            times = usize::from(number);
        } else {
            return (Some(after), count);
        }
    }
    (None, count)
}

/// Moves the open ends of a group such as `phenylene` to the positions of the name.
fn place_open_ends(draft: &mut Draft, node: NodeId, at: &[Locant]) -> Result<bool, Refusal> {
    let fragment = draft.fragment_of(node)?;
    let shop = &draft.workshop;
    let atoms = shop.fragment(fragment).atoms();
    let ends = group(&draft.tree, node).map_or(0, |group| group.open_ends.len());
    // `oxy` has one atom only, so its positions mean something else.
    if ends != at.len() || atoms.len() < 2 {
        return Ok(false);
    }
    let rank = |locant| {
        let atom = shop.atom_at(fragment, locant)?;
        let place = atoms.iter().position(|other| *other == atom)?;
        AtomRank::new(u16::try_from(place + 1).ok()?)
    };
    let Some(ranks) = at.iter().map(rank).collect::<Option<Vec<_>>>() else {
        return Ok(false);
    };
    group_mut(&mut draft.tree, node)?.open_ends = ranks;
    Ok(true)
}

/// Whether a part that is no group uses the positions. The value says whether the positions keep
/// their place in the tree.
fn use_by_part(tree: &mut Tree, next: NodeId, at: &[Locant]) -> Result<Option<bool>, Refusal> {
    let is_pair = at.len() == 2;
    let part = tree.part(next);
    let is_cycle = part
        .suffix()
        .is_some_and(|suffix| suffix.shape == SuffixShape::CycleFormer);
    if matches!(part, Part::PolySpiro(_)) || matches!(part, Part::RingBridge(_)) && is_pair {
        return Ok(Some(true));
    }
    if *part == Part::Subtraction(Subtraction::Anhydro) && !is_pair {
        let at = listed(at);
        return Err(refused(format!("anhydro needs two positions and not {at}")));
    }
    if is_cycle && is_pair || *part == Part::Subtraction(Subtraction::Anhydro) {
        tree.node_mut(next).locants = at.to_vec();
        return Ok(Some(false));
    }
    Ok(None)
}

/// Recognises names such as `4,4'-methylenedibenzoic acid`, where the positions are those of the
/// root, and puts them behind the multiplier of the root. `detectMultiplicativeNomenclature`
fn give_to_multiplied_root(
    tree: &mut Tree,
    node: NodeId,
    at: &[Locant],
    last: NodeId,
) -> Result<bool, Refusal> {
    let Some(times) = multiplier_of_root(tree, last) else {
        return Ok(false);
    };
    let scope = tree.parent(node).and_then(|unit| tree.parent(unit));
    let is_in_scope = scope.is_some_and(|scope| tree.ancestors(times).any(|above| above == scope));
    let has_primes = at.last().is_some_and(|locant| locant.primes() > 0);
    let is_placed = tree
        .next_sibling(times)
        .is_some_and(|next| matches!(tree.part(next), Part::MultiplicativeLocants(_)));
    let count = multiplier(tree, times).map(usize::from);
    if !is_in_scope || !has_primes || is_placed || count != Some(at.len()) {
        return Ok(false);
    }
    tree.node_mut(node).part = Part::MultiplicativeLocants(at.to_vec());
    tree.put_after(times, node)?;
    Ok(true)
}

/// The first part of the root, or that of the bracket around it when the root starts with
/// something else, as in `1,1'-ethynediylbis(1-cyclopentanol)`.
fn multiplier_of_root(tree: &Tree, last: NodeId) -> Option<NodeId> {
    let first = first_child(tree, last)?;
    let bracket = tree
        .parent(last)
        .filter(|parent| matches!(tree.part(*parent), Part::Bracket(_)));
    let Some(bracket) = bracket else {
        return Some(first);
    };
    let next = tree.next_sibling(first).map(|next| tree.part(next));
    let is_of_prefix = matches!(
        next,
        Some(
            Part::Heteroatom(_)
                | Part::Subtraction(_)
                | Part::Hydro(Hydro::Hydro)
                | Part::RingBridge(_)
        )
    );
    if multiplier(tree, first).is_some() && !is_of_prefix {
        Some(first)
    } else {
        first_child(tree, bracket)
    }
}

/// `3,4-(dichloromethylenedioxy)` means `(dichloro-3,4-methylenedioxy)`.
fn move_into_bracket(tree: &mut Tree, node: NodeId, at: &[Locant]) -> Result<bool, Refusal> {
    let bracket = tree
        .parent(node)
        .filter(|parent| matches!(tree.part(*parent), Part::Bracket(_)));
    let (Some(bracket), 2) = (bracket, at.len()) else {
        return Ok(false);
    };
    let substituents = children(tree, bracket, |part| matches!(part, Part::Substituent));
    let bridge = substituents.last().and_then(|sub| tree.group_in(*sub));
    let is_bridge = |id: &NodeId| {
        group(tree, *id).is_some_and(|group| group.subkind == GroupSubkind::EpoxyLike)
    };
    let Some(bridge) = bridge.filter(is_bridge) else {
        return Ok(false);
    };
    tree.put_before(bridge, node)?;
    Ok(true)
}
