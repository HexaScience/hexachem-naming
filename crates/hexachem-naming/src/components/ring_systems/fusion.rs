//! Fusion names such as `thieno[2,3-b]pyridine`: which groups make one ring system.

use std::collections::BTreeSet;

use super::hantzsch_widman::is_benzo;
use super::other_numbers;
use crate::budget::Budget;
use crate::components::place::parts::{
    children, group, is_group, is_locants, is_suffix, multiplier, positions, refused,
};
use crate::components::place::reach::is_ahead;
use crate::draft::Draft;
use crate::draft::unsaturation::Neighbouring;
use crate::fragment::atoms::Conjugation;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::rings::fusion::benzo::{HeteroatomNumbers, conjugate, fuse_benzo, move_heteroatoms};
use crate::rings::fusion::builder::{AtomOrder, FusedPart, FusionName, Prefix, fuse};
use crate::rings::numbering::choice::Numbering;
use crate::rings::positions::Positions;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{Added, GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::terms::MultiplierKind;

/// Fuses the groups that stand next to each other. A spiro name can have several ring systems.
/// `FusedRingBuilder.processFusedRings`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let groups = children(&draft.tree, unit, is_group);
    let mut system: Vec<NodeId> = Vec::new();
    for node in groups.into_iter().rev() {
        budget.spend(1)?;
        if let Some(next) = system.last()
            && !belongs_to(&draft.tree, node, *next)
        {
            build_one(draft, unit, std::mem::take(&mut system), budget)?;
        }
        system.push(node);
    }
    build_one(draft, unit, system, budget)
}

/// Whether nothing but numbers and fusion brackets stands between two groups.
fn belongs_to(tree: &Tree, node: NodeId, next: NodeId) -> bool {
    let is_phane = group(tree, next).is_some_and(|it| it.subkind == GroupSubkind::Phane);
    let start = if is_benzo(tree, next)
        && let Some(before) = tree.previous_sibling(next)
        && is_locants(tree.part(before))
    {
        before
    } else {
        next
    };
    let is_between =
        |id: &NodeId| matches!(tree.part(*id), Part::Multiplier(_) | Part::WrittenFusion);
    let before = tree.siblings_before(start).find(|id| !is_between(id));
    before == Some(node) && !is_phane
}

/// `groups` stand from right to left.
fn build_one(
    draft: &mut Draft,
    unit: NodeId,
    mut groups: Vec<NodeId>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    groups.reverse();
    if groups.len() < 2 {
        return Ok(());
    }
    for node in &groups {
        settle_double_bonds(draft, *node)?;
    }
    let mut orders: Vec<_> = groups
        .iter()
        .map(|node| order_of(&draft.tree, *node))
        .collect();
    fuse_benzo_rings(draft, unit, &mut groups, &mut orders, budget)?;
    let Some(((&parent, prefixes), (&order, prefix_orders))) =
        groups.split_last().zip(orders.split_last())
    else {
        return Ok(());
    };
    if prefixes.is_empty() {
        return Ok(());
    }

    // Read all of the name first, and change the tree when the rings are joined.
    let tree = &draft.tree;
    let mut used = Vec::new();
    let mut parts = Vec::new();
    let mut outer = None;
    for (node, order) in prefixes.iter().zip(prefix_orders) {
        let times = tree.previous_sibling(*node);
        let times = times.filter(|times| multiplier(tree, *times).is_some());
        if parts.is_empty() {
            outer = times;
        } else {
            used.extend(times);
        }
        let bracket = tree.next_sibling(*node);
        let bracket = bracket.filter(|next| *tree.part(*next) == Part::WrittenFusion);
        used.push(*node);
        used.extend(bracket);
        parts.push(Prefix {
            part: FusedPart {
                ring: draft.fragment_of(*node)?,
                order: *order,
            },
            count: usize::from(times.and_then(|it| multiplier(tree, it)).unwrap_or(1)),
            bracket: bracket.map(|bracket| tree.node(bracket).text.as_ref()),
        });
    }
    let times = tree.previous_sibling(parent);
    let parents = times.and_then(|times| multiplier(tree, times));
    used.extend(times.filter(|_| parents.is_some()));
    let name = FusionName {
        prefixes: &parts,
        parent: FusedPart {
            ring: draft.fragment_of(parent)?,
            order,
        },
        parents: usize::from(parents.unwrap_or(1)),
    };
    let system = fuse(&mut draft.workshop, &name, budget)?;
    if system.copies == 1 {
        used.extend(outer);
    }
    finish(draft, parent, &used);
    other_numbers::doubt(draft, parent)?;
    if system.positions == Positions::Assumed {
        let doubt = format!(
            "the fusion of the rings in {}",
            draft.tree.node(parent).text
        );
        draft.doubt(doubt);
    }
    Ok(())
}

fn order_of(tree: &Tree, node: NodeId) -> AtomOrder {
    if group(tree, node).is_some_and(|group| !group.fused_labels.is_empty()) {
        AtomOrder::AsDrawn
    } else {
        AtomOrder::ByNumber
    }
}

/// The last group stands for the whole system from now on, with all letters of its name.
fn finish(draft: &mut Draft, parent: NodeId, used: &[NodeId]) {
    let tree = &mut draft.tree;
    let mut parts: Vec<_> = tree.siblings_before(parent).collect();
    parts.reverse();
    parts.retain(|part| used.contains(part));
    let mut name = String::new();
    for part in parts {
        if !matches!(tree.part(part), Part::Multiplier(_)) {
            name.push_str(&tree.node(part).text);
        }
        tree.detach(part);
    }
    let data = tree.node_mut(parent);
    name.push_str(&data.text);
    data.text = name.into();
    if let Some(group) = data.part.group_mut() {
        group.kind = GroupKind::Ring;
    }
}

/// What the parts behind a ring say about its double bonds. `cyclopenta` has as many as it can,
/// and `cyclopentane` has none. `aromatiseCyclicAlkane` and `processPartiallyUnsaturatedHWSystems`
fn settle_double_bonds(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let Some(data) = group(tree, node) else {
        return Ok(());
    };
    let is_ending = |id: &NodeId| matches!(tree.part(*id), Part::Unsaturation(_));
    let endings: Vec<_> = tree.siblings_after(node).take_while(is_ending).collect();
    let is_order = |id: &NodeId, order| *tree.part(*id) == Part::Unsaturation(order);
    let is_free_ene =
        |id: &NodeId| is_order(id, BondOrder::Double) && tree.node(*id).locants.is_empty();
    if data.subkind == GroupSubkind::AlkaneStem {
        let is_conjugated = match endings.as_slice() {
            [] => true,
            [ene] => is_free_ene(ene),
            [ane, ene] => is_order(ane, BondOrder::Single) && is_free_ene(ene),
            _ => false,
        };
        if is_conjugated {
            let ring = draft.fragment_of(node)?;
            conjugate(&mut draft.workshop, ring);
            for ending in endings {
                draft.tree.detach(ending);
            }
        }
    } else if data.subkind == GroupSubkind::HantzschWidman {
        let adds_bond = data
            .additions
            .iter()
            .any(|addition| matches!(addition.what, Added::Bond(_)));
        if adds_bond && endings.first().is_some_and(is_free_ene) {
            let ring = draft.fragment_of(node)?;
            let left_out = BTreeSet::new();
            let shop = &mut draft.workshop;
            let order = BondOrder::Double;
            let bonds = shop.raisable_bonds(ring, order, Neighbouring::Allowed, &left_out);
            let missing = || refused("a ring has no place for its double bond");
            let ends = shop.bond(*bonds.first().ok_or_else(missing)?).ends();
            for atom in ends {
                shop.atom_mut(atom).conjugation = Conjugation::Pending;
            }
            if let Some(ene) = endings.first() {
                draft.tree.detach(*ene);
            }
        }
    }
    Ok(())
}

/// Makes one component of `benzo` and the ring behind it, as in `2-benzofuran`.
/// `processBenzoFusions`
fn fuse_benzo_rings(
    draft: &mut Draft,
    unit: NodeId,
    groups: &mut Vec<NodeId>,
    orders: &mut Vec<AtomOrder>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for place in (0..groups.len().saturating_sub(1)).rev() {
        let (Some(&benzo), Some(&ring), Some(&order)) = (
            groups.get(place),
            groups.get(place + 1),
            orders.get(place + 1),
        ) else {
            continue;
        };
        let tree = &draft.tree;
        let is_followed = tree.next_sibling(benzo);
        let has_bracket = is_followed.is_some_and(|it| *tree.part(it) == Part::WrittenFusion);
        let times = tree.previous_sibling(benzo);
        let is_multiplied = times.is_some_and(|times| {
            matches!(tree.part(times), Part::Multiplier(it) if it.kind != MultiplierKind::Group)
        });
        if !is_benzo(tree, benzo) || has_bracket || is_multiplied {
            continue;
        }
        let part = FusedPart {
            ring: draft.fragment_of(ring)?,
            order,
        };
        let benzene = draft.fragment_of(benzo)?;
        let system = fuse_benzo(&mut draft.workshop, benzene, part, budget)?;
        let numbers = place_heteroatoms(draft, unit, [benzo, ring], system.numbering, budget)?;
        finish(draft, ring, &[benzo]);
        if numbers == HeteroatomNumbers::NotMeant && draft.open_benzo_rings.contains(&ring) {
            draft.doubt_structure("the positions of the heteroatoms beside benzo".to_owned());
        }
        groups.remove(place);
        orders.remove(place);
        if let Some(order) = orders.get_mut(place) {
            *order = AtomOrder::ByNumber;
        }
    }
    Ok(())
}

/// Uses the numbers in front of `benzo` when they are for the heteroatoms.
/// `setBenzoHeteroatomPositioning`
///
/// Says whether they were.
fn place_heteroatoms(
    draft: &mut Draft,
    unit: NodeId,
    [benzo, ring]: [NodeId; 2],
    numbering: Numbering,
    budget: &mut Budget,
) -> Result<HeteroatomNumbers, Refusal> {
    let tree = &draft.tree;
    let Some(node) = tree.previous_sibling(benzo) else {
        return Ok(HeteroatomNumbers::NotMeant);
    };
    let Some(at) = positions(tree, node) else {
        return Ok(HeteroatomNumbers::NotMeant);
    };
    let suffixes = children(tree, unit, is_suffix);
    let free = suffixes
        .iter()
        .filter(|suffix| tree.node(**suffix).locants.is_empty());
    // The suffixes take the numbers first.
    if !at.iter().all(Locant::is_numeric) || free.count() == at.len() {
        return Ok(HeteroatomNumbers::NotMeant);
    }
    if let ([only], None) = (at, tree.previous_sibling(node))
        && is_ahead(draft, unit, only, budget)?
    {
        // `4-benzofuran-2-yl`
        return Ok(HeteroatomNumbers::NotMeant);
    }
    if let Numbering::Unsure(reason) = numbering {
        return Err(refused(format!("no numbers for a benzo ring: {reason}")));
    }
    let at = at.to_vec();
    let system = draft.fragment_of(ring)?;
    let numbers = move_heteroatoms(&mut draft.workshop, system, &at)?;
    if numbers == HeteroatomNumbers::Used {
        other_numbers::doubt_benzo(draft, node, ring)?;
        draft.tree.detach(node);
    }
    Ok(numbers)
}
