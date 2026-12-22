//! Parts that stand on the wrong side of a bracket.

use super::parts::{children, enclose, is_locants, is_unit, multiplier, positions, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{InnerPositions, NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};

/// `4-aza-3-methylcholestane`: the heteroatom belongs to the last group and not to the methyl.
/// `moveSubstituentDetachableHetAtomRepl`
pub(in crate::components) fn give_heteroatoms(
    draft: &mut Draft,
    substituent: NodeId,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    let is_placed = |id: &NodeId| {
        matches!(tree.part(*id), Part::Heteroatom(_)) && !tree.node(*id).locants.is_empty()
    };
    let inside = tree.children(substituent).iter().copied();
    let atoms: Vec<_> = inside.take_while(is_placed).collect();
    let Some(last) = atoms.last() else {
        return Ok(());
    };
    let next = tree.next_sibling(*last);
    if !next.is_some_and(|next| is_locants(tree.part(next))) {
        return Ok(());
    }
    let after = tree.siblings_after(substituent);
    let target = after.filter(|unit| tree.group_in(*unit).is_some()).last();
    let target = target.ok_or_else(|| refused("a heteroatom has no group to go to"))?;
    for atom in atoms.into_iter().rev() {
        tree.prepend(target, atom)?;
    }
    Ok(())
}

/// `(trimethyl)amine` means tri(methyl)amine: inside the bracket nothing is left to substitute.
/// `moveErroneouslyPositionedLocantsAndMultipliers`
pub(in crate::components) fn move_out(
    draft: &mut Draft,
    brackets: &[NodeId],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    for bracket in brackets.iter().rev() {
        budget.spend(1)?;
        let inside = tree.children(*bracket);
        let has_hyphen = inside.iter().any(|id| *tree.part(*id) == Part::Hyphen);
        let (Some(&unit), true) = (
            inside.first(),
            inside.len() == 1 || inside.len() == 2 && has_hyphen,
        ) else {
            continue;
        };
        let mut content = tree.children(unit).iter().copied();
        let (Some(first), Some(second)) = (content.next(), content.next()) else {
            continue;
        };
        let at = positions(tree, first).map(<[_]>::len);
        let times = if at.is_some() { second } else { first };
        let count = multiplier(tree, times);
        if let (Some(at), Some(count)) = (at, count)
            && at != usize::from(count)
        {
            continue;
        }
        if at.is_some() {
            tree.put_before(unit, first)?;
        }
        if count.is_some() {
            tree.put_before(unit, times)?;
        }
    }
    Ok(())
}

/// `ditrifluoroacetic acid` means di(trifluoroacetic acid).
/// `addImplicitBracketsWhenFirstSubstituentHasTwoMultipliers`
pub(in crate::components) fn enclose_after_multiplier(
    draft: &mut Draft,
    first: NodeId,
    brackets: &mut Vec<NodeId>,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    if *tree.part(first) != Part::Substituent {
        return Ok(());
    }
    let inside = tree.children(first).iter().copied();
    let multipliers: Vec<_> = inside
        .take_while(|id| multiplier(tree, *id).is_some())
        .collect();
    let ([times, _], Some(parent)) = (multipliers.as_slice(), tree.parent(first)) else {
        return Ok(());
    };
    let all = tree.children(parent).to_vec();
    let bracket = enclose(tree, &all, BracketOrigin::Implied)?;
    tree.prepend(bracket, *times)?;
    brackets.push(bracket);
    Ok(())
}

/// `5-p-hydroxyphenyl-1,2-dithiole`: 5 is the place of the whole on the ring.
/// `addImplicitBracketsWhenSubstituentHasTwoLocants`
pub(in crate::components) fn enclose_after_position(
    draft: &mut Draft,
    substituent: NodeId,
    brackets: &mut Vec<NodeId>,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    let next = tree.next_sibling(substituent);
    let next = next.filter(|next| *tree.part(*next) == Part::Substituent);
    let Some(next) = next.filter(|next| locants_at_start(tree, *next).is_empty()) else {
        return Ok(());
    };
    let at_start = locants_at_start(tree, substituent);
    let is_single = |id: &NodeId| positions(tree, *id).is_some_and(|at| at.len() == 1);
    let [outer, _] = *at_start.as_slice() else {
        return Ok(());
    };
    if !at_start.iter().all(is_single) {
        return Ok(());
    }
    let mut moved: Vec<_> = tree.siblings_before(outer).collect();
    moved.reverse();
    moved.push(outer);
    let bracket = enclose(tree, &[substituent, next], BracketOrigin::Implied)?;
    for part in moved {
        tree.put_before(substituent, part)?;
    }
    brackets.push(bracket);
    Ok(())
}

/// `getLocantsAtStartOfSubstituent`
fn locants_at_start(tree: &Tree, unit: NodeId) -> Vec<NodeId> {
    let inside = tree.children(unit).iter().copied();
    let is_start = |id: &NodeId| is_locants(tree.part(*id)) || is_term(tree.part(*id));
    let at_start = inside.take_while(is_start);
    at_start.filter(|id| is_locants(tree.part(*id))).collect()
}

fn is_term(part: &Part) -> bool {
    matches!(part, Part::Stereo(_))
}

/// Notes where a multiplied root binds, as in `4,4'-oxydibenzene`. `last` is the last part of the
/// word that has something before it. `assignLocantsToMultipliedRootIfPresent`
pub(in crate::components) fn place_multiplied_root(
    draft: &mut Draft,
    last: NodeId,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    let mut unit = last;
    let times = loop {
        let multipliers = children(tree, unit, |part| matches!(part, Part::Multiplier(_)));
        match (multipliers.as_slice(), tree.part(unit)) {
            ([times], _) => break *times,
            (_, Part::Bracket(_)) => {
                let inside = tree.children(unit).last().copied();
                unit = inside.ok_or_else(|| refused("a bracket is empty"))?;
            }
            _ => return Ok(()),
        }
    };
    if tree.previous_leaf(times).is_none() {
        return Err(refused("a multiplied root has nothing before it"));
    }
    let is_inner = |part: &Part| matches!(part, Part::MultiplicativeLocants(_));
    let inner = match *children(tree, unit, is_inner).as_slice() {
        [] => InnerPositions::Usual,
        [node] => {
            let Part::MultiplicativeLocants(at) = tree.part(node) else {
                return Ok(());
            };
            let at = at.clone();
            if multiplier(tree, times).map(usize::from) != Some(at.len()) {
                return Err(refused("the roots and their positions differ in number"));
            }
            tree.detach(node);
            InnerPositions::Given(at)
        }
        _ => return Err(refused("a multiplied root has two lists of positions")),
    };
    tree.node_mut(unit).inner = inner;
    Ok(())
}

/// The parts of a word, going down as long as there is only one.
pub(in crate::components) fn parts_of_word(tree: &Tree, word: NodeId) -> Vec<NodeId> {
    let mut parts = children(tree, word, is_unit);
    while let [only] = *parts.as_slice() {
        parts = children(tree, only, is_unit);
    }
    parts
}

/// The last substituent or root of a word.
pub(in crate::components) fn last_unit(tree: &Tree, word: NodeId) -> Result<NodeId, Refusal> {
    let mut last = word;
    while !matches!(tree.part(last), Part::Substituent | Part::Root) {
        let inside = children(tree, last, is_unit);
        last = *inside.last().ok_or_else(|| refused("a word is empty"))?;
    }
    Ok(last)
}
