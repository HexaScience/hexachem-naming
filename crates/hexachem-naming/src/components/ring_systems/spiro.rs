//! Rings that share one atom, as in `spiro[cyclopentane-1,1'-indene]`.

use super::positions::{read_pairs, settle_component};
use crate::budget::Budget;
use crate::components::place::parts::{
    children, is_group, multiplier, next_of, positions, previous_of, refused,
};
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::rings::spiro::components::{
    join_at, join_copies, join_different_rings, join_three_in_a_row, prime_ring,
};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::PolySpiro;
use crate::vocabulary::Vocabulary;

/// Joins the rings of a spiro name. `processPolyCyclicSpiroNomenclature`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let nodes = children(&draft.tree, unit, |part| matches!(part, Part::PolySpiro(_)));
    let Some(&first) = nodes.first() else {
        return Ok(());
    };
    let Part::PolySpiro(kind) = *draft.tree.part(first) else {
        return Ok(());
    };
    if nodes.len() > 1 && kind != PolySpiro::SpiroOldMethod {
        return Err(refused("a spiro system inside another one cannot be read"));
    }
    match kind {
        PolySpiro::Spiro => join_different(draft, first, vocabulary, budget)?,
        PolySpiro::SpiroOldMethod => {
            for (place, node) in nodes.iter().enumerate() {
                join_neighbours(draft, *node, place + 1, vocabulary, budget)?;
            }
        }
        PolySpiro::Spirobi => join_same(draft, first, 2, vocabulary, budget)?,
        PolySpiro::Spiroter => join_same(draft, first, 3, vocabulary, budget)?,
        PolySpiro::Dispiroter => join_three(draft, first, vocabulary, budget)?,
    }
    Ok(())
}

/// The parts in the bracket behind a term, without the bracket.
fn take_bracket(tree: &mut Tree, node: NodeId) -> Result<Vec<NodeId>, Refusal> {
    let open = tree.next_sibling(node);
    let open = open.filter(|open| *tree.part(*open) == Part::StructuralOpenBracket);
    let open = open.ok_or_else(|| refused("a spiro system needs a bracket"))?;
    let close = next_of(tree, open, |part| *part == Part::StructuralCloseBracket);
    let close = close.ok_or_else(|| refused("the bracket of a spiro system is open"))?;
    let inside: Vec<_> = tree
        .siblings_after(open)
        .take_while(|id| *id != close)
        .collect();
    tree.detach(open);
    tree.detach(close);
    Ok(inside)
}

/// `processNonIdenticalPolyCyclicSpiro`
fn join_different(
    draft: &mut Draft,
    node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let inside = take_bracket(&mut draft.tree, node)?;
    let is_locants = |id: &NodeId| *draft.tree.part(*id) == Part::WrittenSpiroLocants;
    let mut components = vec![Vec::new()];
    let mut joints = Vec::new();
    for part in inside {
        if is_locants(&part) {
            joints.push(part);
            components.push(Vec::new());
        } else if let Some(last) = components.last_mut() {
            last.push(part);
        }
    }
    let mut pairs = Vec::new();
    for (place, joint) in joints.iter().enumerate() {
        let text = draft.tree.node(*joint).text.to_string();
        let (text, hydrogens) = take_hydrogens(&text, place)?;
        pairs.extend(read_pairs(&text)?);
        for (component, locant) in hydrogens {
            let mut node = Node::added(Part::AddedHydrogen);
            node.locants = vec![locant];
            let node = draft.tree.add(node);
            // It stands in the ring, beside the joint.
            if component == place {
                draft.tree.put_before(*joint, node)?;
            } else {
                draft.tree.put_after(*joint, node)?;
            }
            if let Some(parts) = components.get_mut(component) {
                parts.push(node);
            }
        }
    }
    let mut groups = Vec::new();
    for component in &components {
        settle_component(draft, component, vocabulary, budget)?;
        let is_ring = |id: &NodeId| is_group(draft.tree.part(*id));
        let mut rings = component.iter().copied().filter(is_ring);
        let (Some(ring), None) = (rings.next(), rings.next()) else {
            return Err(refused("each part of a spiro system is one ring"));
        };
        groups.push(ring);
    }
    let rings = groups
        .iter()
        .map(|group| draft.fragment_of(*group))
        .collect::<Result<Vec<_>, _>>()?;
    join_different_rings(&mut draft.workshop, &rings, &pairs, budget)?;

    // `dispiro[...]` counts the shared atoms.
    let tree = &mut draft.tree;
    let times = tree.previous_sibling(node);
    let count = times.and_then(|times| multiplier(tree, times));
    if let Some(times) = times.filter(|_| count.map(usize::from) == Some(joints.len())) {
        tree.detach(times);
    }
    for joint in joints {
        tree.detach(joint);
    }
    keep_last(tree, node, &groups);
    Ok(())
}

/// Takes the hydrogens out of `2(1H),2'`, each with the number of its ring. The rings have no
/// primes yet. `place` is the number of the ring before the joint.
fn take_hydrogens(text: &str, place: usize) -> Result<(String, Vec<(usize, Locant)>), Refusal> {
    let mut left = Vec::new();
    let mut hydrogens = Vec::new();
    for (side, one) in text.split(',').enumerate() {
        let Some((position, inside)) = one.split_once('(') else {
            left.push(one.to_owned());
            continue;
        };
        let broken = || refused(format!("cannot read the positions {text}"));
        let (hydrogen, rest) = inside.split_once("H)").ok_or_else(broken)?;
        left.push(format!("{position}{rest}"));
        let hydrogen = Locant::from_normal(hydrogen);
        let ring = place + side;
        let hydrogen = if hydrogen.primes() == ring {
            hydrogen.with_primes(0)
        } else {
            hydrogen
        };
        hydrogens.push((ring, hydrogen));
    }
    Ok((left.join(","), hydrogens))
}

/// The last ring stands for the whole system, with all letters of its name.
fn keep_last(tree: &mut Tree, node: NodeId, groups: &[NodeId]) {
    let Some((last, others)) = groups.split_last() else {
        return;
    };
    let mut name = tree.node(node).text.to_string();
    for other in others {
        name.push_str(&tree.node(*other).text);
        tree.detach(*other);
    }
    name.push_str(&tree.node(*last).text);
    tree.node_mut(*last).text = name.into();
    tree.detach(node);
}

/// `cyclohexane-1-spiro-1'-cyclopentane`. `processOldMethodPolyCyclicSpiro`
fn join_neighbours(
    draft: &mut Draft,
    node: NodeId,
    place: usize,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let before = previous_of(tree, node, is_group);
    let after = next_of(tree, node, is_group);
    let (Some(before), Some(after)) = (before, after) else {
        return Err(refused("a spiro name needs a ring on each side"));
    };
    let is_spiro = |id: &NodeId| matches!(tree.part(*id), Part::PolySpiro(_));
    let behind = tree.siblings_after(node).take_while(|id| !is_spiro(id));
    let behind: Vec<_> = behind.collect();
    if place == 1 {
        // A later term finds this side settled.
        let mut front: Vec<_> = tree.siblings_before(node).collect();
        front.reverse();
        settle_component(draft, &front, vocabulary, budget)?;
    }
    let ring = draft.fragment_of(after)?;
    prime_ring(&mut draft.workshop, ring, place);
    // The position in `cyclohexanespiro-3'-cyclohexene` is that of the double bond.
    settle_component(draft, &behind, vocabulary, budget)?;
    let tree = &draft.tree;
    let at_front = tree.previous_sibling(node);
    let at_front = at_front.filter(|id| positions(tree, *id).is_some());
    let at_back = tree.next_sibling(node);
    let at_back = at_back.filter(|id| positions(tree, *id).is_some());
    let old = draft.fragment_of(before)?;
    let old = shared_atom(draft, old, at_front, before, budget)?;
    let new = shared_atom(draft, ring, at_back, after, budget)?;
    join_at(&mut draft.workshop, old, new)?;
    for part in at_front.into_iter().chain(at_back) {
        draft.tree.detach(part);
    }
    let tree = &mut draft.tree;
    let texts = [before, node, after].map(|id| tree.node(id).text.to_string());
    tree.node_mut(after).text = texts.concat().into();
    tree.detach(before);
    tree.detach(node);
    Ok(())
}

/// The atom at the only position, or the first one with room for two bonds.
fn shared_atom(
    draft: &mut Draft,
    ring: FragmentId,
    at: Option<NodeId>,
    group: NodeId,
    budget: &mut Budget,
) -> Result<AtomId, Refusal> {
    let shop = &draft.workshop;
    if let Some(at) = at.and_then(|at| positions(&draft.tree, at)) {
        let [only] = at else {
            return Err(refused("rings share one atom, so one position is needed"));
        };
        let missing = || refused(format!("a ring has no position {only}"));
        return shop.atom_at(ring, only).ok_or_else(missing);
    }
    let atoms = shop.atoms_for_one(ring, BondOrder::Double, budget)?;
    let first = atoms.first().copied();
    let first = first.ok_or_else(|| refused("a ring has no atom to share"))?;
    if shop.is_ambiguous(&atoms, 1, budget)? {
        let doubt = format!("the shared atom of {}", draft.tree.node(group).text);
        draft.doubt(doubt);
    }
    Ok(first)
}

/// The ring behind a term for equal rings, with what belongs to it settled.
/// `determineFeaturesToResolveInSingleComponentSpiro`
fn take_ring(
    draft: &mut Draft,
    node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<NodeId, Refusal> {
    let tree = &mut draft.tree;
    let ring = next_of(tree, node, is_group);
    let ring = ring.ok_or_else(|| refused("a spiro name has no ring"))?;
    let open = tree.next_sibling(node);
    let parts = if open.is_some_and(|open| *tree.part(open) == Part::StructuralOpenBracket) {
        take_bracket(tree, node)?
    } else {
        let after = tree.siblings_after(node);
        after.take_while(|id| *id != ring).collect()
    };
    settle_component(draft, &parts, vocabulary, budget)?;
    Ok(ring)
}

/// `1,1'-spirobi[indene]`. `processSpiroBiOrTer`
fn join_same(
    draft: &mut Draft,
    node: NodeId,
    count: usize,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let before = tree.previous_sibling(node);
    let at = before.and_then(|before| Some((before, positions(tree, before)?.to_vec())));
    let positions = match &at {
        Some((_, at)) => at.clone(),
        None if count == 2 => vec![Locant::from_normal("1"), Locant::from_normal("1'")],
        None => return Err(refused("three rings that share an atom need positions")),
    };
    if positions.len() != count {
        return Err(refused("the rings and their positions differ in number"));
    }
    let ring = take_ring(draft, node, vocabulary, budget)?;
    let fragment = draft.fragment_of(ring)?;
    join_copies(&mut draft.workshop, fragment, &positions, budget)?;
    if let Some((before, _)) = at {
        draft.tree.detach(before);
    }
    keep_last(&mut draft.tree, node, &[ring]);
    Ok(())
}

/// `3,3':6',6''-dispiroter[...]`: the positions are letters of the term. `processDispiroter`
fn join_three(
    draft: &mut Draft,
    node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let text = draft.tree.node(node).text.to_ascii_lowercase();
    let (at, _) = text
        .rsplit_once("dispiroter")
        .ok_or_else(|| refused("cannot read the positions of dispiroter"))?;
    let pairs: [[Locant; 2]; 2] = read_pairs(at)?
        .try_into()
        .map_err(|pairs: Vec<_>| refused(format!("three rings share {} atoms", pairs.len())))?;
    let ring = take_ring(draft, node, vocabulary, budget)?;
    let fragment = draft.fragment_of(ring)?;
    join_three_in_a_row(&mut draft.workshop, fragment, &pairs, budget)?;
    keep_last(&mut draft.tree, node, &[ring]);
    Ok(())
}
