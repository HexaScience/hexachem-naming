//! Names without a space that they need: `ethylmethyl ketone` and `methyl-2-ethylacetate`.

use super::esters;
use super::parts::{children, last_group, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::{Word, WordKind, WordRule};

/// Splits words that only make sense as two. `WordRulesOmittedSpaceCorrector.correctOmittedSpaces`
pub(in crate::components) fn correct(
    draft: &mut Draft,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_group = |id: &NodeId| matches!(draft.tree.part(*id), Part::Words(_));
    let groups: Vec<_> = draft
        .tree
        .descendants(Tree::root())
        .filter(is_group)
        .collect();
    for words in groups {
        budget.spend(1)?;
        let Part::Words(data) = *draft.tree.part(words) else {
            continue;
        };
        if data.rule == WordRule::DivalentGroup {
            split_two(draft, words)?;
        } else if data.rule == WordRule::Simple {
            esters::split(draft, words, budget)?;
        }
    }
    Ok(())
}

pub(super) fn is_word(part: &Part) -> bool {
    matches!(part, Part::Word(_))
}

/// `ethylmethyl ketone` means ethyl methyl ketone.
/// `checkAndCorrectOmittedSpacesInDivalentFunctionalGroupRule`
fn split_two(draft: &mut Draft, words: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let is_substituent =
        |part: &Part| matches!(part, Part::Word(word) if word.kind == WordKind::Substituent);
    let [word] = *children(tree, words, is_substituent).as_slice() else {
        return Ok(());
    };
    let is_part = |part: &Part| matches!(part, Part::Substituent | Part::Bracket(_));
    let [first, second] = *children(tree, word, is_part).as_slice() else {
        return Ok(());
    };
    // `diethyl ether` and `2-methylpropyl ether` are right as they are.
    let data = tree.node(first);
    if data.copies.is_some() || !data.locants.is_empty() || !is_alkyl(draft, first)? {
        return Ok(());
    }
    let new = new_word(&mut draft.tree, &[second])?;
    draft.tree.put_after(word, new)
}

/// A word that is not in the tree yet, with parts that leave their place.
pub(super) fn new_word(tree: &mut Tree, parts: &[NodeId]) -> Result<NodeId, Refusal> {
    let word = tree.add(Node::added(Part::Word(Word {
        kind: WordKind::Substituent,
        is_salt: false,
    })));
    for part in parts {
        tree.append(word, *part)?;
    }
    Ok(word)
}

/// Whether a substituent binds with one single bond of carbon or silicon.
/// `hasSingleMonoValentCarbonOrSiliconRadical`
pub(super) fn is_alkyl(draft: &Draft, unit: NodeId) -> Result<bool, Refusal> {
    let fragment = draft.fragment_of(last_group(&draft.tree, unit)?)?;
    let shop = &draft.workshop;
    let [end] = shop.fragment(fragment).open_ends.as_slice() else {
        return Ok(false);
    };
    let element = shop.atom(end.atom).element.known();
    let binds = element.is_some_and(|it| it == Element::CARBON || it == Element::SILICON);
    Ok(end.order == BondOrder::Single && binds)
}

/// The number of bonds that the open ends of a fragment make. `getTotalOutAtomValency`
pub(super) fn bonds_of_ends(shop: &Workshop, fragment: FragmentId) -> i32 {
    let ends = shop.fragment(fragment).open_ends.iter();
    ends.map(|end| match end.order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    })
    .sum()
}

/// The word that a bracket or substituent leaves loses the hyphen at its end.
pub(super) fn drop_hyphen(tree: &mut Tree, unit: NodeId) -> Result<(), Refusal> {
    let last = tree.children(unit).last().copied();
    let last = last.ok_or_else(|| refused("a part of the name is empty"))?;
    if *tree.part(last) == Part::Hyphen {
        tree.detach(last);
    }
    Ok(())
}
