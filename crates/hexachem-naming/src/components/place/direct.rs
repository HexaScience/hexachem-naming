//! Positions right in front of the part that they are about, as in `propan-2-ol`.

use super::parts::{
    children, group, is_group, is_locants, multiplier, positions, previous_of, refused,
};
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Added, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::terms::Hydro;

/// Above this size a ring such as `1-oxacyclotetradecane` only looks like a Hantzsch-Widman name.
const LARGEST_RING: usize = 10;

/// Gives the positions to the heteroatoms, double bonds, suffixes and prefixes behind them.
/// `matchLocantsToDirectFeatures`
pub(in crate::components) fn give(draft: &mut Draft, unit: NodeId) -> Result<(), Refusal> {
    let mut waiting = children(&draft.tree, unit, is_locants);
    for ring in children(&draft.tree, unit, is_group) {
        let is_named_by_atoms =
            group(&draft.tree, ring).filter(|group| group.subkind == GroupSubkind::HantzschWidman);
        let Some(data) = is_named_by_atoms else {
            continue;
        };
        let has_double_bond = data
            .additions
            .iter()
            .any(|addition| matches!(addition.what, Added::Bond(_)));
        if has_double_bond {
            place_double_bond(&mut draft.tree, unit, ring, &mut waiting)?;
        }
        if !waiting.is_empty() {
            give_to_heteroatoms(draft, ring, &mut waiting)?;
        }
    }
    give_to_next(&mut draft.tree, &waiting);
    Ok(())
}

/// Notes where the double bond of a ring name in `-oline` is: at the one position in front of the
/// name, or at a place that the valences decide.
fn place_double_bond(
    tree: &mut Tree,
    unit: NodeId,
    ring: NodeId,
    waiting: &mut Vec<NodeId>,
) -> Result<(), Refusal> {
    if !children(tree, unit, |part| *part == Part::Delta).is_empty() {
        return Ok(());
    }
    let is_between = |part: &Part| matches!(part, Part::Heteroatom(_) | Part::Multiplier(_));
    let before = previous_of(tree, ring, |part| !is_between(part));
    let at = before.and_then(|before| Some((before, positions(tree, before)?)));
    let mut delta = Node::added(Part::Delta);
    if let Some((before, [only])) = at {
        delta.locants = vec![only.clone()];
        let delta = tree.add(delta);
        tree.replace(before, delta)?;
        waiting.retain(|other| *other != before);
    } else {
        let delta = tree.add(delta);
        tree.prepend(unit, delta)?;
    }
    Ok(())
}

fn give_to_heteroatoms(
    draft: &mut Draft,
    ring: NodeId,
    waiting: &mut Vec<NodeId>,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let mut atoms = Vec::new();
    let mut in_front = None;
    for before in tree.siblings_before(ring) {
        if let Some(at) = positions(tree, before) {
            in_front = Some((before, at.to_vec()));
            break;
        }
        if !matches!(tree.part(before), Part::Heteroatom(_)) {
            break;
        }
        atoms.push(before);
        if !tree.node(before).locants.is_empty() {
            break;
        }
    }
    atoms.reverse();
    let Some((node, at)) = in_front else {
        return Ok(());
    };
    let size = draft.workshop.fragment(draft.fragment_of(ring)?).atoms();
    if at.len() == 1 && size.len() <= LARGEST_RING {
        // `1-aziridin-1-yl`: the nitrogen has position 1 by itself, so this one is about the whole.
        waiting.retain(|other| *other != node);
    } else if at.len() == atoms.len() {
        for (atom, locant) in atoms.into_iter().zip(at) {
            draft.tree.node_mut(atom).locants = vec![locant];
        }
        draft.tree.detach(node);
        waiting.retain(|other| *other != node);
    } else if atoms.len() > 1 {
        let reason = "a ring name has another number of positions than of heteroatoms";
        return Err(refused(reason));
    }
    Ok(())
}

/// Gives each single position to the part right behind it. `assignSingleLocantsToAdjacentFeatures`
fn give_to_next(tree: &mut Tree, waiting: &[NodeId]) {
    for node in waiting {
        let Some([only]) = positions(tree, *node) else {
            continue;
        };
        let only = only.clone();
        let Some(mut next) = tree.next_sibling(*node) else {
            continue;
        };
        if matches!(tree.part(next), Part::WrittenIsotopes(_)) {
            let Some(behind) = tree.next_sibling(next) else {
                return;
            };
            next = behind;
        }
        let data = tree.node_mut(next);
        if data.locants.is_empty() && !data.multiplied && takes_position(&data.part) {
            data.locants = vec![only];
            tree.detach(*node);
        }
    }
}

fn takes_position(part: &Part) -> bool {
    matches!(
        part,
        Part::Unsaturation(_)
            | Part::Suffix(_)
            | Part::Heteroatom(_)
            | Part::ConjunctiveGroup(_)
            | Part::Subtraction(_)
            | Part::Hydro(Hydro::Hydro)
    )
}

/// Whether the positions belong to a multiplier and not to one part. `findLocantsThatCouldBe...`
pub(super) fn is_before_multiplier(tree: &Tree, node: NodeId) -> bool {
    let next = tree.next_sibling(node);
    next.is_some_and(|next| multiplier(tree, next).is_some())
}
