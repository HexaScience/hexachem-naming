//! What stands before or behind a chain and turns it into something else.

use super::look::{contradiction, count, group, next_except, pay, text};
use super::skeleton::{Skeleton, chain_atoms, turn_into_ring};
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupSubkind, Labels, Notation};
use crate::tree::part::Part;

/// `ethano` in front of a fused ring system is a bridge of two atoms.
/// `ComponentGenerator.detectAlkaneFusedRingBridges`
pub(super) fn find_bridges(tree: &mut Tree, node: NodeId) {
    let is_unsaturation = |part: &Part| matches!(part, Part::Unsaturation(_));
    let Some(chain) = group(tree, node).filter(|chain| chain.subkind == GroupSubkind::AlkaneStem)
    else {
        return;
    };
    let bridge = Notation::new(&format!("-{}-", chain.structure.as_str()));
    let Some(ending) = tree
        .next_sibling(node)
        .filter(|next| is_unsaturation(tree.part(*next)))
    else {
        return;
    };
    let letter = next_except(tree, node, is_unsaturation)
        .filter(|next| matches!(tree.part(*next), Part::BridgeEnding));
    if let Some(letter) = letter {
        tree.node_mut(node).part = Part::RingBridge(bridge);
        tree.detach(letter);
        tree.detach(ending);
    }
}

/// `heptaphan` has seven nodes, which are atoms or whole rings.
/// `ComponentGenerator.processPhaneSkeleton`
pub(super) fn size_phane(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    if group(tree, node).is_none_or(|group| group.subkind != GroupSubkind::Phane) {
        return Ok(());
    }
    let counted = tree.previous_sibling(node);
    let counted = counted.and_then(|before| Some((before, usize::from(count(tree, before)?))));
    let Some((multiplier, nodes)) = counted else {
        return Err(contradiction("\"phane\" needs the number of its nodes"));
    };
    let is_ring = tree
        .previous_sibling(multiplier)
        .is_some_and(|before| matches!(tree.part(before), Part::Cyclo));
    if nodes < 2 || is_ring && nodes < 3 {
        let name = text(tree, multiplier);
        return Err(contradiction(format!("\"{name}phane\" has too few nodes")));
    }
    pay(budget, nodes)?;
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.structure = Notation::new(&"C".repeat(nodes));
    }
    tree.detach(multiplier);
    Ok(())
}

/// Joins the ends of the chain behind `cyclo`. `ComponentGenerator.processCyclisedChain`
pub(super) fn join_ends(
    tree: &mut Tree,
    node: NodeId,
    cyclo: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let atoms = unbranched(tree, node)?;
    let length = atoms.len();
    if length < 3 {
        let name = text(tree, node);
        return Err(contradiction(format!("\"{name}\" is too short for a ring")));
    }
    let mut ring = Skeleton::new(atoms);
    for atom in 1..length {
        ring.bond(atom - 1, atom);
    }
    ring.bond(0, length - 1);
    let structure = ring.write(budget)?;
    turn_into_ring(tree, node, structure);
    if length == 6
        && let Some(group) = tree.node_mut(node).part.group_mut()
    {
        let labels = [
            &["1"] as &[_],
            &["2", "ortho"],
            &["3", "meta"],
            &["4", "para"],
            &["5"],
            &["6"],
        ];
        let labels = labels.map(|texts| texts.iter().copied().map(Locant::from_normal).collect());
        group.labels = Labels::Listed(labels.into());
    }
    tree.detach(cyclo);
    Ok(())
}

/// The atoms of the chain that a ring term is about. OPSIN also closes branched chains, and counts
/// their side chains into the ring.
pub(super) fn unbranched(tree: &Tree, node: NodeId) -> Result<Vec<Box<str>>, Refusal> {
    let atoms = group(tree, node).and_then(|group| chain_atoms(&group.structure));
    atoms.ok_or_else(|| {
        let name = text(tree, node);
        Refusal::NotCovered(format!(
            "a ring made from \"{name}\", which is no plain chain"
        ))
    })
}
