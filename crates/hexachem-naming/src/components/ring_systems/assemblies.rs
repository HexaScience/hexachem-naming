//! The same ring several times in a row, as in `2,2'-bipyridine`.

use super::positions::{read_pairs, use_features, use_suffixes};
use crate::budget::Budget;
use crate::components::place::parts::{children, is_group, next_of, refused};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::rings::assemblies::{from_superscript, join_copies, join_pair, row_of_rings};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::suffixes::SuffixKind;
use crate::tree::terms::LocantStyle;
use crate::vocabulary::Vocabulary;

/// Joins the copies of a ring. `processRingAssemblies`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in children(&draft.tree, unit, |part| {
        matches!(part, Part::RingAssembly(_))
    }) {
        budget.spend(1)?;
        if let Part::RingAssembly(count) = *draft.tree.part(node) {
            build_one(draft, node, usize::from(count), vocabulary, budget)?;
        }
    }
    Ok(())
}

fn build_one(
    draft: &mut Draft,
    node: NodeId,
    count: usize,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let ring_node = next_of(&draft.tree, node, is_group);
    let ring_node = ring_node.ok_or_else(|| refused("a row of rings has no ring"))?;
    let joints = take_joints(&mut draft.tree, node, count)?;
    let parts = take_component(draft, node, ring_node, joints.is_empty(), count);
    refuse_root_with_end(&draft.tree, node, &parts)?;
    use_suffixes(draft, &parts, vocabulary, budget)?;
    let ring = draft.fragment_of(ring_node)?;
    // The open end of `bicyclohexanylidene` says how the rings are joined, and also where when no
    // positions do.
    if draft.workshop.fragment(ring).open_ends.len() > 1 {
        return Err(refused("a ring in a row of rings has several open ends"));
    }
    let is_place = joints.is_empty() && count == 2;
    let take_end = |draft: &mut Draft| draft.workshop.fragment_mut(ring).open_ends.pop();
    let mut end = if is_place { None } else { take_end(draft) };
    use_features(draft, &parts, budget)?;
    if is_place {
        end = take_end(draft);
    }
    let order = end.as_ref().map_or(BondOrder::Single, |end| end.order);
    if !joints.is_empty() {
        join_copies(&mut draft.workshop, ring, &joints, order, budget)?;
    } else if let (Some(end), 2) = (end, count) {
        let atom = draft.atom_of_end(&end, budget)?;
        join_pair(&mut draft.workshop, atom, order, budget)?;
    } else if count == 2 {
        let atoms = draft.workshop.atoms_for_one(ring, order, budget)?;
        let first = atoms.first().copied();
        let first = first.ok_or_else(|| refused("a ring has no place for another ring"))?;
        if draft.workshop.is_ambiguous(&atoms, 1, budget)? {
            let doubt = format!("the bond between two {}", draft.tree.node(ring_node).text);
            draft.doubt(doubt);
        }
        join_pair(&mut draft.workshop, first, order, budget)?;
    } else {
        return Err(refused("a row of three or more rings needs positions"));
    }

    let tree = &mut draft.tree;
    let name = format!("{}{}", tree.node(node).text, tree.node(ring_node).text);
    tree.node_mut(ring_node).text = name.into();
    drop_outer_brackets(tree, node);
    tree.detach(node);
    Ok(())
}

/// The positions of the bonds between the rings, when the name has them.
fn take_joints(tree: &mut Tree, node: NodeId, count: usize) -> Result<Vec<[Locant; 2]>, Refusal> {
    let Some(before) = tree.previous_sibling(node) else {
        return Ok(Vec::new());
    };
    let pairs = if *tree.part(before) == Part::WrittenLocantSets {
        read_pairs(&tree.node(before).text)?
    } else if let Part::Locants { style, at } = tree.part(before) {
        if *style == LocantStyle::OrthoMetaPara {
            let last = at.last();
            let last = last.ok_or_else(|| refused("a row of rings has no position"))?;
            row_of_rings(last, count)
        } else {
            match (at.as_slice(), count) {
                // One position is about something else.
                ([_], 2) => return Ok(Vec::new()),
                ([first, second], 2) => vec![[first.clone(), second.clone()]],
                _ => return Err(refused("the rings and their positions differ in number")),
            }
        }
    } else {
        return Ok(Vec::new());
    };
    if pairs.len() + 1 != count {
        return Err(refused("the rings and their positions differ in number"));
    }
    tree.detach(before);
    pairs
        .into_iter()
        .map(|[first, second]| Ok([from_superscript(&first)?, from_superscript(&second)?]))
        .collect()
}

/// The parts that belong to one ring and are copied with it: those in a bracket behind the
/// multiplier, or those up to the group with its endings.
/// `determineElementsToResolveIntoRingAssembly`
fn take_component(
    draft: &mut Draft,
    node: NodeId,
    ring: NodeId,
    is_free: bool,
    count: usize,
) -> Vec<NodeId> {
    let tree = &draft.tree;
    let after: Vec<_> = tree.siblings_after(node).collect();
    let is_close = |id: &NodeId| *tree.part(*id) == Part::StructuralCloseBracket;
    if let Some((open, inside)) = after.split_first()
        && *tree.part(*open) == Part::StructuralOpenBracket
    {
        let end = inside.iter().position(is_close);
        let close = end.and_then(|end| inside.get(end).copied());
        let inside = inside.get(..end.unwrap_or(inside.len()));
        let inside = inside.unwrap_or_default().to_vec();
        let open = *open;
        draft.tree.detach(open);
        if let Some(close) = close {
            draft.tree.detach(close);
        }
        return inside;
    }
    let mut parts = Vec::new();
    let mut is_behind = false;
    // `phenyl` has an open end of its own, so in `biphenyl-4-yl` the ending is about both rings.
    let ends = draft.fragment(ring);
    let ends = ends.map(|ring| &draft.workshop.fragment(ring).open_ends);
    let mut has_suffix = ends.is_some_and(|ends| !ends.is_empty());
    for part in after {
        if is_behind {
            let is_placed = !tree.node(part).locants.is_empty();
            let belongs = if let Part::Suffix(suffix) = tree.part(part) {
                let is_inline = suffix.kind == SuffixKind::Inline
                    && !has_suffix
                    && !tree.node(part).multiplied
                    && (!is_placed || is_free && count == 2);
                has_suffix |= is_inline;
                is_inline || suffix.kind == SuffixKind::Charge && !is_placed
            } else {
                matches!(tree.part(part), Part::Unsaturation(_)) && !is_placed
            };
            if !belongs {
                break;
            }
        }
        is_behind |= part == ring;
        parts.push(part);
    }
    parts
}

/// The main part of a name has no ending such as `-yl`, except one that joins the rings. So the
/// bracket of `4-(2,2'-bithiophen-5-yl)butanoic acid` is around a substituent.
///
/// The end of `determineElementsToResolveIntoRingAssembly`. OPSIN does not look at a ring in a
/// bracket of its own, as in `bi(cyclohexyl)`.
fn refuse_root_with_end(tree: &Tree, node: NodeId, parts: &[NodeId]) -> Result<(), Refusal> {
    let unit = tree.parent(node);
    let is_root = unit.is_some_and(|unit| *tree.part(unit) == Part::Root);
    let mut others = tree.siblings_after(node).filter(|id| !parts.contains(id));
    let has_end = others.any(|id| {
        let suffix = tree.part(id).suffix();
        suffix.is_some_and(|suffix| suffix.kind == SuffixKind::Inline)
    });
    if is_root && has_end {
        let reason = "a row of rings with an ending such as -yl is no main part";
        return Err(refused(reason));
    }
    Ok(())
}

/// The bracket around `[2,2'-bipyridin]`.
fn drop_outer_brackets(tree: &mut Tree, node: NodeId) {
    let open = tree.previous_sibling(node);
    let open = open.filter(|open| *tree.part(*open) == Part::StructuralOpenBracket);
    let close = next_of(tree, node, |part| *part == Part::StructuralCloseBracket);
    if let (Some(open), Some(close)) = (open, close) {
        tree.detach(open);
        tree.detach(close);
    }
}
