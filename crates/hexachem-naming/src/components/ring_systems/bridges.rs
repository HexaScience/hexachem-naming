//! Bridges over a ring system, as in `1,4-epoxynaphthalene`.

use super::positions::read_pairs;
use crate::budget::Budget;
use crate::components::place::parts::{
    children, is_group, multiplier, next_of, positions, refused,
};
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::rings::bridges::{Bridge, add_bridge, bridgeheads, number_bridges};
use crate::tree::arena::NodeId;
use crate::tree::groups::Labels;
use crate::tree::part::Part;

/// Adds the bridges in front of each group, and numbers them after the last one.
/// `processFusedRingBridges`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let nodes = children(&draft.tree, unit, |part| {
        matches!(part, Part::RingBridge(_))
    });
    let mut rings: Vec<(NodeId, Vec<Bridge>)> = Vec::new();
    for node in nodes {
        budget.spend(1)?;
        let ring = next_of(&draft.tree, node, is_group);
        let ring = ring.ok_or_else(|| refused("a bridge has no ring"))?;
        let bridges = add(draft, node, ring, budget)?;
        match rings.iter_mut().find(|(other, _)| *other == ring) {
            Some((_, all)) => all.extend(bridges),
            None => rings.push((ring, bridges)),
        }
    }
    for (ring, bridges) in rings {
        let ring = draft.fragment_of(ring)?;
        number_bridges(&mut draft.workshop, ring, &bridges, budget)?;
        draft.workshop.find_ring_atoms(ring, budget)?;
    }
    Ok(())
}

fn add(
    draft: &mut Draft,
    node: NodeId,
    ring: NodeId,
    budget: &mut Budget,
) -> Result<Vec<Bridge>, Refusal> {
    let Part::RingBridge(structure) = draft.tree.part(node) else {
        return Ok(Vec::new());
    };
    let structure = structure.clone();
    let ring = draft.fragment_of(ring)?;
    let heads = if let Some(pairs) = take_positions(draft, node)? {
        let pairs = pairs.iter();
        pairs
            .map(|pair| bridgeheads(&draft.workshop, ring, pair))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        vec![choose_bridgeheads(draft, ring, budget)?]
    };
    let kind = FragmentKind::Other;
    let mut bridges = Vec::new();
    for ends in heads {
        let shop = &mut draft.workshop;
        let bridge = draw::fragment(shop, kind, &structure, &Labels::None, budget)?;
        bridges.push(add_bridge(shop, bridge, ends)?);
    }
    draft.tree.detach(node);
    Ok(bridges)
}

/// Two atoms side by side, for a bridge without positions as in `epoxybenzene`.
fn choose_bridgeheads(
    draft: &mut Draft,
    ring: FragmentId,
    budget: &mut Budget,
) -> Result<[AtomId; 2], Refusal> {
    let atoms = draft
        .workshop
        .atoms_for_one(ring, BondOrder::Single, budget)?;
    let first = atoms.first().copied();
    let first = first.ok_or_else(|| refused("a ring has no place for its bridge"))?;
    if draft.workshop.is_ambiguous(&atoms, 1, budget)? {
        let title = draft.title_of(ring);
        draft.doubt(format!("the place of the bridge on {title}"));
    }
    Ok([first, draft.place_beside(first, budget)?])
}

/// The two positions of each bridge. `None` when the name does not give them.
fn take_positions(draft: &mut Draft, node: NodeId) -> Result<Option<Vec<[Locant; 2]>>, Refusal> {
    let tree = &mut draft.tree;
    let Some(before) = tree.previous_sibling(node) else {
        return Ok(None);
    };
    let Some(count) = multiplier(tree, before) else {
        let Some([first, second]) = positions(tree, before) else {
            return Ok(None);
        };
        let pair = [first.clone(), second.clone()];
        tree.detach(before);
        return Ok(Some(vec![pair]));
    };
    let sets = tree.previous_sibling(before);
    let sets = sets.filter(|sets| *tree.part(*sets) == Part::WrittenLocantSets);
    let Some(sets) = sets else {
        return Ok(None);
    };
    let pairs = read_pairs(&tree.node(sets).text)?;
    if pairs.len() != usize::from(count) {
        return Err(refused("the bridges and their positions differ in number"));
    }
    tree.detach(sets);
    tree.detach(before);
    Ok(Some(pairs))
}
