//! Whether a substituent and the part before it can go into one bracket.

use super::alkyls::{first_part, is_simple_alkane, is_simple_alkyl};
use super::parts::{
    group, group_mut, group_of, is_group, is_locants, is_unit, multiplier, positions, refused,
};
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{Group, GroupSubkind, GroupTrait};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::suffix_names::SuffixName;
use crate::tree::word_rules::WordRule;

/// A substituent that may need a bracket together with the part before it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Pair {
    /// The substituent or bracket in front.
    pub(super) before: NodeId,
    /// The last group in it.
    pub(super) last: NodeId,
    pub(super) substituent: NodeId,
    pub(super) joiner: NodeId,
    pub(super) after: Option<NodeId>,
    /// How many substituents a group such as `sulfonyl` or `phosphoryl` takes. 0 for the others.
    pub(super) expected: usize,
}

/// The two parts, when nothing in the shape of the name speaks against a bracket.
pub(super) fn find_pair(
    draft: &Draft,
    substituent: NodeId,
    rule: WordRule,
) -> Result<Option<Pair>, Refusal> {
    let tree = &draft.tree;
    let first = first_part(tree, substituent)?;
    let starts_something = matches!(
        tree.part(first),
        Part::Locants { .. } | Part::Multiplier(_) | Part::Stereo(_)
    );
    let joiner = group_of(tree, substituent)?;
    let is_before = |id: &NodeId| matches!(tree.part(*id), Part::Bracket(_) | Part::Substituent);
    let before = tree.previous_sibling(substituent).filter(is_before);
    let (Some(data), Some(before)) = (group(tree, joiner), before) else {
        return Ok(None);
    };
    if starts_something || !data.has(GroupTrait::Joiner) {
        return Ok(None);
    }
    let expected = if data.has(GroupTrait::AdditiveBonds) {
        let fragment = draft.workshop.fragment(draft.fragment_of(joiner)?);
        fragment.open_ends.len().saturating_sub(1)
    } else {
        0
    };
    let after = tree.next_sibling(substituent);
    let is_followed = after.is_some_and(|after| is_unit(tree.part(after)));
    let is_ester = after.is_none() && is_placed_ester(tree, substituent, before, rule);
    if !is_followed && !is_ester {
        return Ok(None);
    }
    // `dimethyl-aminomethane` and `(benzyl)methyl(phenyl)amine` say that no bracket is meant.
    // `tert-butoxy-carbonyl` needs one in any case.
    let is_apart = follows_hyphen(tree, first) || stands_between_brackets(tree, before, after);
    if expected == 0 && is_apart {
        return Ok(None);
    }
    let groups = tree.descendants(before);
    let last = groups.filter(|id| is_group(tree.part(*id))).last();
    let last = last.ok_or_else(|| refused("a bracket has no group"))?;
    Ok(Some(Pair {
        before,
        last,
        substituent,
        joiner,
        after,
        expected,
    }))
}

fn follows_hyphen(tree: &Tree, node: NodeId) -> bool {
    let before = tree.previous_leaf(node);
    before.is_some_and(|before| *tree.part(before) == Part::Hyphen)
}

fn stands_between_brackets(tree: &Tree, before: NodeId, after: Option<NodeId>) -> bool {
    let is_bracket = |id: &NodeId| matches!(tree.part(*id), Part::Bracket(_));
    let after = after.filter(is_bracket);
    let inside = after.and_then(|after| tree.children(after).first());
    inside.is_some_and(|inside| {
        *tree.part(before) == Part::Bracket(BracketOrigin::Written)
            && matches!(tree.part(*inside), Part::Substituent | Part::Bracket(_))
            && !follows_hyphen(tree, *inside)
    })
}

/// The word is the alcohol part of an ester, and its first part has a position on another word.
/// `locantedEsterImplicitBracketSpecialCase`
fn is_placed_ester(tree: &Tree, substituent: NodeId, before: NodeId, rule: WordRule) -> bool {
    let word = tree.parent(substituent);
    word.is_some_and(|word| matches!(tree.part(word), Part::Word(_)))
        && tree.previous_sibling(before).is_none()
        && matches!(
            rule,
            WordRule::Ester
                | WordRule::FunctionalClassEster
                | WordRule::MultiEster
                | WordRule::Acetal
        )
}

/// Whether one of the two groups joins several others and would still do so in the bracket.
pub(super) fn would_keep_ends(draft: &Draft, pair: Pair) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let (Some(last), Some(joiner)) = (group(tree, pair.last), group(tree, pair.joiner)) else {
        return Ok(false);
    };
    let can_lose_ends =
        |it: &Group| it.has(GroupTrait::AdditiveBonds) || it.has(GroupTrait::IminoLike);
    if last.joined_ends.is_some() && !can_lose_ends(last)
        || last.has(GroupTrait::IminoLike) && joiner.has(GroupTrait::IminoLike)
    {
        return Ok(true);
    }
    if joiner.joined_ends.is_none() {
        return Ok(false);
    }
    Ok(!can_lose_ends(joiner) || joins_multiplied_part(draft, pair)?)
}

/// `oxydibenzene`: the ends of a group without hydrogen are as many as the parts behind it.
fn joins_multiplied_part(draft: &Draft, pair: Pair) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let shop = &draft.workshop;
    let fragment = shop.fragment(draft.fragment_of(pair.joiner)?);
    let mut atoms = fragment.atoms().iter();
    let Some(after) = pair.after else {
        return Ok(false);
    };
    let first = tree.children(after).first();
    let count = first.and_then(|first| multiplier(tree, *first));
    if atoms.any(|atom| shop.substitutable_hydrogens(*atom) > 0)
        || count.map(usize::from) != Some(fragment.open_ends.len())
    {
        return Ok(false);
    }
    let part = tree.part(after);
    let mut inside = tree.descendants(after);
    let joins = |id| group(tree, id).is_some_and(|group| group.joined_ends.is_some());
    Ok(*part == Part::Root
        || *part == Part::Substituent && inside.any(joins)
        || matches!(part, Part::Bracket(_)) && inside.any(|id| *tree.part(id) == Part::Root))
}

/// Whether the first part has a position that only something behind the bracket can use.
/// `implicitBracketWouldPreventAdditiveBonding` and `...ConnectionToAmineSuffix`
pub(super) fn is_wanted_outside(draft: &Draft, pair: Pair) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let first = first_part(tree, pair.before)?;
    let Some(after) = pair.after.filter(|_| is_locants(tree.part(first))) else {
        return Ok(false);
    };
    // `N-methylmethyleneamine`: the amine acts as a suffix here.
    if let (Part::Root, [only]) = (tree.part(after), tree.children(after))
        && matches!(tree.node(*only).text.as_ref(), "amine" | "amin")
    {
        return Ok(true);
    }
    // `N-ethylmethylsulfonimidoyl`
    if *tree.part(after) != Part::Substituent {
        return Ok(false);
    }
    let acceptor = group_of(tree, after)?;
    let accepts = group(tree, acceptor).is_some_and(|it| it.has(GroupTrait::AdditiveBonds));
    let next = tree.next_sibling(after);
    if !accepts || next.is_some_and(|next| is_unit(tree.part(next))) {
        return Ok(false);
    }
    let fragment = draft.fragment_of(acceptor)?;
    let shop = &draft.workshop;
    let centre = shop.fragment(fragment).first_atom();
    for unit in std::iter::once(pair.before).chain(tree.siblings_before(pair.before)) {
        let first = tree.children(unit).first();
        if let Some([only]) = first.and_then(|first| positions(tree, *first))
            && centre.is_some()
            && shop.atom_at(fragment, only) == centre
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `sulfanylidene` has no hydrogen that a substituent could replace.
pub(super) fn loses_joiner(draft: &mut Draft, pair: Pair) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let fragment = draft.fragment_of(pair.joiner)?;
    let is_sulfur = tree.node(pair.joiner).text.as_ref() == "sulf"
        && draft.workshop.fragment(fragment).atoms().len() == 1;
    let is_ending = |id: &NodeId| matches!(tree.part(*id), Part::Unsaturation(_));
    let suffix = tree
        .siblings_after(pair.joiner)
        .find(|id| !is_ending(id))
        .and_then(|suffix| tree.part(suffix).suffix());
    if !is_sulfur || suffix.is_none_or(|suffix| suffix.name != SuffixName::Ylidene) {
        return Ok(false);
    }
    let data = group_mut(&mut draft.tree, pair.joiner)?;
    data.traits.retain(|it| *it != GroupTrait::Joiner);
    Ok(true)
}

pub(super) fn is_perhalogen(tree: &Tree, pair: Pair) -> bool {
    group(tree, pair.last).is_some_and(|group| group.subkind == GroupSubkind::Perhalogeno)
}

/// `perfluoromethylbenzene` has all its fluorine on the rest of the name.
pub(super) fn is_loose_perhalogen(tree: &Tree, pair: Pair) -> bool {
    let before = tree.previous_sibling(pair.last);
    let is_placed = before.is_some_and(|before| is_locants(tree.part(before)));
    let is_alkylalkane = is_simple_alkyl(tree, pair.joiner)
        && pair
            .after
            .is_some_and(|after| is_simple_alkane(tree, after));
    is_perhalogen(tree, pair) && !is_placed && !is_alkylalkane
}
