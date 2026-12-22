//! The positions and multipliers that are left at the end: they are about a whole substituent,
//! bracket or word.

use super::meaning::listed;
use super::parts::{children, group, is_locants, is_unit, multiplier, positions, refused};
use super::reach::is_ahead;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};

/// Notes how many times a substituent, a bracket or a root is there, and where it binds. The
/// multiplier stays in the tree: what stands before it is not multiplied.
/// `assignLocantsAndMultipliers`
pub(in crate::components) fn give(
    draft: &mut Draft,
    unit: NodeId,
    rule: WordRule,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(1)?;
    let tree = &draft.tree;
    let is_perhalogen = tree
        .group_in(unit)
        .and_then(|node| group(tree, node))
        .is_some_and(|group| group.subkind == GroupSubkind::Perhalogeno);
    let word = tree
        .parent(unit)
        .filter(|parent| matches!(tree.part(*parent), Part::Word(_)));
    let is_first = tree.previous_sibling(unit).is_none();
    let mut count = 1;
    match *children(tree, unit, |part| matches!(part, Part::Multiplier(_))).as_slice() {
        [] => {}
        // The multiplier of the whole word.
        [_] if word.is_some() && is_first && tree.next_sibling(unit).is_none() => return Ok(()),
        [_] if is_perhalogen => return Err(refused("perfluoro and the like cannot be multiplied")),
        [times] => {
            count = multiplier(tree, times).unwrap_or(1);
            draft.tree.node_mut(unit).copies = Some(count);
        }
        _ => return Err(refused("a part of the name has two multipliers")),
    }

    let mut left = children(&draft.tree, unit, is_locants);
    if let (Some(word), Some(&first), 1, true) = (word, left.first(), count, is_first)
        && are_for_word(draft, unit, &left, rule, budget)?
    {
        let at = positions(&draft.tree, first).unwrap_or_default().to_vec();
        if at.len() != 1 {
            return Err(refused(format!("{} has no multiplier", listed(&at))));
        }
        draft.tree.node_mut(word).locants = at;
        draft.tree.detach(first);
        left.remove(0);
    }
    if left.is_empty() {
        return Ok(());
    }
    let tree = &draft.tree;
    let &[node] = left.as_slice() else {
        return Err(unused(tree, &left));
    };
    let at = positions(tree, node).unwrap_or_default().to_vec();
    if at.len() != usize::from(count) {
        let at = listed(&at);
        return Err(refused(format!(
            "{at} does not fit a multiplier of {count}"
        )));
    }
    let has_target = is_carbonyl_word(tree, unit, rule)
        || tree
            .siblings_after(unit)
            .any(|after| *tree.part(after) != Part::Hyphen);
    if *tree.part(unit) == Part::Root || !has_target {
        return Err(unused(tree, &left));
    }
    if is_perhalogen {
        return Err(refused("perfluoro and the like take no position"));
    }
    draft.tree.node_mut(unit).locants = at;
    draft.tree.detach(node);
    Ok(())
}

/// `1H-2-benzopyran-1,3,4-trione 4-[N-(4-chlorophenyl)hydrazone]`: the 4 is about another word.
fn is_carbonyl_word(tree: &Tree, unit: NodeId, rule: WordRule) -> bool {
    let word = tree.parent(unit).map(|parent| tree.part(parent));
    rule == WordRule::CarbonylDerivative
        && matches!(word, Some(Part::Word(word)) if word.kind == WordKind::Full)
}

/// `locantsToDebugString`
pub(super) fn unused(tree: &Tree, nodes: &[NodeId]) -> Refusal {
    let at = nodes.iter().filter_map(|node| positions(tree, *node));
    let texts: Vec<_> = at.map(listed).collect();
    refused(format!(
        "nothing in the name uses the positions {}",
        texts.join(" and ")
    ))
}

/// Whether the first positions may say where the whole word binds to another word, as in
/// `S-ethyl ethanethioate`. `wordLevelLocantsAllowed`
pub(super) fn are_for_word(
    draft: &Draft,
    unit: NodeId,
    at: &[NodeId],
    rule: WordRule,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let Some(word) = tree.parent(unit) else {
        return Ok(false);
    };
    let Part::Word(data) = tree.part(word) else {
        return Ok(false);
    };
    let words = tree.parent(word).map_or_else(Vec::new, |words| {
        children(tree, words, |part| matches!(part, Part::Word(_)))
    });
    let is_ester = matches!(
        rule,
        WordRule::Ester | WordRule::FunctionalClassEster | WordRule::MultiEster | WordRule::Acetal
    );
    let is_spare = tree.next_sibling(unit).is_none() || at.len() >= 2;
    if data.kind == WordKind::Substituent && is_spare && is_ester {
        return Ok(true);
    }
    let is_last = words.last() == Some(&word);
    if rule == WordRule::Ester || rule == WordRule::AmineDiConjunctiveSuffix {
        return Ok(is_spare && (is_last || rule == WordRule::Ester && data.kind == WordKind::Full));
    }
    if rule == WordRule::PotentialAlcoholEster && is_last {
        // The position in `(1->4)` is the one that a linkage gives.
        return Ok(is_spare || has_linkage(tree, unit) || is_missing(draft, unit, at, budget)?);
    }
    // `diphosphoric acid 1,3-di(ethylamide)`
    let is_first = tree
        .parent(word)
        .is_some_and(|words| tree.children(words).first() == Some(&word));
    Ok(rule == WordRule::AcidReplacingGroup && is_spare && !is_first)
}

/// Whether the one position is on nothing that follows in the word.
fn is_missing(
    draft: &Draft,
    unit: NodeId,
    at: &[NodeId],
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let [node] = at else {
        return Ok(false);
    };
    let Some([only]) = positions(&draft.tree, *node) else {
        return Ok(true);
    };
    Ok(!is_ahead(draft, unit, only, budget)?)
}

/// The last part of a bracket says how the bracket binds. `hasBiochemicalLinkageDescriptor`
fn has_linkage(tree: &Tree, unit: NodeId) -> bool {
    let mut unit = unit;
    loop {
        if !children(tree, unit, |part| *part == Part::WrittenLinkage).is_empty() {
            return true;
        }
        if !matches!(tree.part(unit), Part::Bracket(_)) {
            return false;
        }
        let Some(last) = children(tree, unit, is_unit).last().copied() else {
            return false;
        };
        unit = last;
    }
}
