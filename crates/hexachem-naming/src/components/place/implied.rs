//! Brackets that the name leaves out, as in `dimethylaminobenzene`, which is
//! (dimethylamino)benzene.

use super::alkyls::are_side_by_side;
use super::implied_start::parts_to_move;
use super::pair::{
    Pair, find_pair, is_loose_perhalogen, is_wanted_outside, loses_joiner, would_keep_ends,
};
use super::parts::{children, enclose, is_suffix};
use super::silanes::{belongs_to_hydride, start_for};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::suffixes::capacity::capacity_after_suffixes;
use crate::tree::arena::NodeId;
use crate::tree::part::BracketOrigin;
use crate::tree::word_rules::WordRule;
use crate::vocabulary::Vocabulary;

/// Puts a substituent and the part before it into a bracket when they belong together.
/// `implicitlyBracketToPreviousSubstituentIfAppropriate`
pub(in crate::components) fn enclose_pair(
    draft: &mut Draft,
    substituent: NodeId,
    rule: WordRule,
    brackets: &mut Vec<NodeId>,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(mut pair) = find_pair(draft, substituent, rule)? else {
        return Ok(());
    };
    if belongs_to_hydride(draft, pair.before, pair.joiner, pair.after, vocabulary)?
        || are_side_by_side(draft, pair.joiner, pair.last, pair.before)?
        || would_keep_ends(draft, pair)?
        || is_wanted_outside(draft, pair)?
        || loses_joiner(draft, pair)?
        || is_loose_perhalogen(&draft.tree, pair)
    {
        return Ok(());
    }
    pair.before = start(draft, pair, vocabulary)?;
    let Some(moved) = parts_to_move(draft, pair, budget)? else {
        return Ok(());
    };
    let tree = &mut draft.tree;
    let before = tree.siblings_before(substituent);
    let mut parts: Vec<_> = before.take_while(|id| *id != pair.before).collect();
    parts.push(pair.before);
    parts.reverse();
    parts.push(substituent);
    let bracket = enclose(tree, &parts, BracketOrigin::Implied)?;
    for part in moved {
        tree.put_before(pair.before, part)?;
    }
    brackets.push(bracket);
    Ok(())
}

/// The first part of the bracket. `silyl` and `phosphoryl` take several substituents.
fn start(draft: &Draft, pair: Pair, vocabulary: &Vocabulary) -> Result<NodeId, Refusal> {
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(pair.joiner)?).atoms();
    let is_silicon = |atom| shop.atom(atom).element.known() == Some(Element::SILICON);
    let wanted = if matches!(*atoms, [only] if is_silicon(only)) {
        let suffixes = children(&draft.tree, pair.substituent, is_suffix);
        let capacity = capacity_after_suffixes(draft, pair.joiner, &suffixes, vocabulary)?;
        capacity.filter(|capacity| *capacity > 0)
    } else {
        let is_several = pair.expected > 1;
        is_several.then(|| i32::try_from(pair.expected).unwrap_or(i32::MAX))
    };
    Ok(wanted.map_or(pair.before, |wanted| {
        start_for(&draft.tree, pair.before, wanted)
    }))
}
