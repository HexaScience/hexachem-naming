//! Names such as `benzenemethanol`, where a whole compound takes the place of a suffix.

use super::parts::{children, group, is_group, multiplier, positions, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::replacement::preparation::prepare_suffixes;
use crate::suffixes::attach::attach_suffixes;
use crate::suffixes::parts::suffixes_after;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

const NAMES: [&str; 7] = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta"];

/// Turns the last group behind a ring into a part that acts as a suffix, with its own suffixes
/// joined to it, and writes out its multiplier. Gives the group that is none any more.
/// `detectConjunctiveSuffixGroups`
pub(in crate::components) fn detect(
    draft: &mut Draft,
    unit: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<Option<NodeId>, Refusal> {
    let groups = children(&draft.tree, unit, is_group);
    let is_ring = |node: &NodeId| {
        group(&draft.tree, *node).is_some_and(|group| group.kind == GroupKind::Ring)
    };
    let mut behind = groups.iter().rev().take_while(|node| !is_ring(node));
    let (Some(&node), None) = (behind.next(), behind.next()) else {
        let is_wrong = groups.len() > 1 && !groups.last().is_some_and(is_ring);
        let reason = "only one compound can take the place of a suffix";
        return if is_wrong {
            Err(refused(reason))
        } else {
            Ok(None)
        };
    };
    if groups.len() < 2 {
        return Ok(None);
    }
    let fragment = draft.fragment_of(node)?;
    let atoms = draft.workshop.fragment(fragment).atoms().to_vec();
    for atom in &atoms {
        draft.workshop.remove_locants(*atom, |_| true);
    }
    join_suffixes(draft, node, vocabulary, budget)?;
    label(draft, &atoms);

    let data = group(&draft.tree, node).cloned();
    let data = data.ok_or_else(|| refused("a group was expected"))?;
    draft.tree.node_mut(node).part = Part::ConjunctiveGroup(Box::new(data));
    write_out(draft, node, budget)?;
    Ok(Some(node))
}

fn join_suffixes(
    draft: &mut Draft,
    node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    prepare_suffixes(draft, node, vocabulary, budget)?;
    let suffixes: Vec<_> = suffixes_after(draft, node).collect();
    attach_suffixes(draft, node, &suffixes, vocabulary, budget)?;
    for suffix in suffixes {
        draft.tree.detach(suffix);
    }
    Ok(())
}

/// Alpha is the atom that binds to the ring, unless this atom is the carbon of an acid.
fn label(draft: &mut Draft, atoms: &[AtomId]) {
    let shop = &mut draft.workshop;
    let starts_with_acid = atoms
        .first()
        .is_some_and(|first| shop.bond_sum(*first) >= 3);
    let labelled = atoms.iter().skip(usize::from(starts_with_acid));
    for (atom, name) in labelled.zip(NAMES) {
        shop.add_locant(*atom, Locant::from_normal(name));
    }
}

/// `benzene-1,3-dimethanol`: the second one has the labels alpha' and so on.
fn write_out(draft: &mut Draft, node: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let times = tree.previous_sibling(node);
    let Some((times, count)) = times.and_then(|id| Some((id, multiplier(tree, id)?))) else {
        return Ok(());
    };
    let before = tree.previous_sibling(times);
    let at = before.and_then(|before| Some((before, positions(tree, before)?.to_vec())));
    let mut parts = vec![node];
    let mut last = node;
    for primes in 1..count {
        let copy = draft.copy(node, usize::from(primes), budget)?;
        draft.tree.put_after(last, copy)?;
        parts.push(copy);
        last = copy;
    }
    draft.tree.detach(times);
    if let Some((before, at)) = at {
        if at.len() != parts.len() {
            return Err(refused("a compound behind a ring needs one position each"));
        }
        for (part, locant) in parts.into_iter().zip(at) {
            draft.tree.node_mut(part).locants = vec![locant];
        }
        draft.tree.detach(before);
    }
    Ok(())
}

/// Joins these compounds to the ring. `processConjunctiveNomenclature`
pub(in crate::components) fn join(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_joined = |part: &Part| matches!(part, Part::ConjunctiveGroup(_));
    let compounds = children(&draft.tree, unit, is_joined);
    let Some(ring) = draft.tree.group_in(unit).filter(|_| !compounds.is_empty()) else {
        return Ok(());
    };
    let ring_atoms = draft.fragment_of(ring)?;
    if !draft.workshop.fragment(ring_atoms).open_ends.is_empty() {
        return Err(refused("the ring before a compound has an open end"));
    }
    for node in compounds {
        budget.spend(1)?;
        let compound = draft.fragment_of(node)?;
        let shop = &draft.workshop;
        let from = shop.last_free_carbon(compound);
        let from = from.ok_or_else(|| refused("no carbon of a compound can bind to the ring"))?;
        let to = if let Some(locant) = draft.tree.node(node).locants.first() {
            shop.atom_at(ring_atoms, locant)
                .ok_or_else(|| refused(format!("the ring has no position {locant}")))?
        } else {
            let atoms = shop.atoms_for_one(ring_atoms, BondOrder::Single, budget)?;
            let none = || refused("the ring has no place for a compound");
            let first = *atoms.first().ok_or_else(none)?;
            if shop.is_ambiguous(&atoms, 1, budget)? {
                let title = &draft.tree.node(ring).text;
                let reason = format!("Connection of conjunctive group to: {title}");
                draft.doubt(reason);
            }
            first
        };
        draft
            .workshop
            .absorb_with_bond(from, to, BondOrder::Single)?;
        draft.set_fragment(node, ring_atoms);
    }
    Ok(())
}
