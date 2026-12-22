//! Positions between rings, and what is left beside a ring that is joined to others.

use crate::budget::Budget;
use crate::components::place::indirect::give_to_features;
use crate::components::place::parts::{is_group, is_locants, is_suffix, positions, refused};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::suffixes::attach::attach_suffixes;
use crate::tree::arena::{Node, NodeId};
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

/// Reads pairs such as `1,1':4',1''-`.
pub(super) fn read_pairs(text: &str) -> Result<Vec<[Locant; 2]>, Refusal> {
    let text = text.trim_end_matches('-');
    let pairs = text.split([':', ';']);
    pairs.map(read_pair).collect()
}

fn read_pair(text: &str) -> Result<[Locant; 2], Refusal> {
    let mut one = text.split(',');
    let (Some(first), Some(second), None) = (one.next(), one.next(), one.next()) else {
        return Err(refused(format!("{text} is not a pair of positions")));
    };
    if first.is_empty() || second.is_empty() || text.contains(['(', ')']) {
        return Err(refused(format!("cannot read the positions {text}")));
    }
    Ok([first, second].map(Locant::from_normal))
}

/// Uses everything beside a ring that is joined to others, before it is joined or copied.
/// `resolveFeaturesOntoGroup`
pub(super) fn settle_component(
    draft: &mut Draft,
    parts: &[NodeId],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    // The positions in front are those of a part behind them, as in `2-azaspiro`.
    let is_front = |id: &&NodeId| !is_group(draft.tree.part(**id));
    let front = parts.iter().take_while(is_front);
    let last = front
        .filter(|id| positions(&draft.tree, **id).is_some())
        .last();
    if let Some(at) = last.copied() {
        give_to_features(&mut draft.tree, at, parts);
    }
    use_suffixes(draft, parts, vocabulary, budget)?;
    use_features(draft, parts, budget)
}

/// Joins the suffixes of the ring, and takes them out of the tree.
pub(super) fn use_suffixes(
    draft: &mut Draft,
    parts: &[NodeId],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let ring = parts.iter().copied().find(|id| is_group(tree.part(*id)));
    let suffixes = parts.iter().copied().filter(|id| is_suffix(tree.part(*id)));
    let suffixes: Vec<_> = suffixes.collect();
    let Some(ring) = ring.filter(|_| !suffixes.is_empty()) else {
        return Ok(());
    };
    attach_suffixes(draft, ring, &suffixes, vocabulary, budget)?;
    for suffix in suffixes {
        draft.tree.detach(suffix);
    }
    Ok(())
}

/// Uses the hydrogens, double bonds and heteroatoms of the ring. They get a part of their own for
/// this, because what stands around them belongs to other rings.
pub(super) fn use_features(
    draft: &mut Draft,
    parts: &[NodeId],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_left = |id: &NodeId| draft.tree.parent(*id).is_some();
    let left: Vec<_> = parts.iter().copied().filter(is_left).collect();
    let has_features = left.iter().any(|id| {
        let part = draft.tree.part(*id);
        !is_group(part) && *part != Part::Hyphen && !is_locants(part)
    });
    let Some(first) = left.first().filter(|_| has_features) else {
        return Ok(());
    };
    let holder = draft.tree.add(Node::added(Part::Substituent));
    draft.tree.put_before(*first, holder)?;
    for part in &left {
        draft.tree.append(holder, *part)?;
    }
    draft.apply_placed_features(holder, budget)?;
    draft.apply_unplaced_features(holder, budget)?;
    for part in draft.tree.children(holder).to_vec() {
        draft.tree.put_before(holder, part)?;
    }
    draft.tree.detach(holder);
    Ok(())
}
