//! Trivial names that do not mean what their parts say.

use super::parts::{children, group, group_mut, is_group, is_suffix, next_of, refused};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::Conjugation;
use crate::fragment::fragments::FragmentId;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{AtomPlace, AtomRank, GroupKind, GroupSubkind, GroupTrait};
use crate::tree::part::Part;
use crate::tree::terms::Subtraction;
use crate::tree::word_rules::WordRule;

/// `handleGroupIrregularities`
pub(in crate::components) fn settle(
    draft: &mut Draft,
    groups: &[NodeId],
    rule: WordRule,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in groups {
        budget.spend(1)?;
        let text = draft.tree.node(*node).text.clone();
        match text.as_ref() {
            "porphyrin" | "porphin" => place_porphyrin_hydrogens(draft, *node)?,
            "xanthate" | "xanthat" | "xanthic acid" | "xanthicacid" => {
                expect_substituent(&draft.tree, *node, rule)?;
            }
            "adenosin" | "cytidin" | "guanosin" | "inosin" | "uridin" | "xanthosin" => {
                remove_usual_oxygen(draft, *node)?;
            }
            "imidazol" => place_ium(draft, *node)?,
            _ => {}
        }
        join_at_end(draft, *node)?;
    }
    Ok(())
}

fn at(draft: &Draft, fragment: FragmentId, label: &str) -> Option<crate::fragment::atoms::AtomId> {
    let label = Locant::from_normal(label);
    draft.workshop.atom_at(fragment, &label)
}

/// The two hydrogens are on 21 and 23, unless the name puts one on a nitrogen.
fn place_porphyrin_hydrogens(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let nitrogens = ["21", "22", "23", "24"];
    let is_hydrogen = |part: &Part| matches!(part, Part::IndicatedHydrogen | Part::Hydro(_));
    let hydrogens = tree
        .parent(node)
        .map_or_else(Vec::new, |unit| children(tree, unit, is_hydrogen));
    let is_placed = |hydrogen: &NodeId| {
        let at = tree.node(*hydrogen).locants.as_slice();
        matches!(at, [only] if nitrogens.contains(&only.as_str()))
    };
    if hydrogens.iter().any(is_placed) {
        return Ok(());
    }
    let fragment = draft.fragment_of(node)?;
    for label in ["21", "23"] {
        let atom = at(draft, fragment, label);
        let atom = atom.ok_or_else(|| refused("porphyrin has no nitrogen at its place"))?;
        draft.workshop.atom_mut(atom).conjugation = Conjugation::None;
    }
    Ok(())
}

/// `xanthate` alone is a class of compounds.
fn expect_substituent(tree: &Tree, node: NodeId, rule: WordRule) -> Result<(), Refusal> {
    let words = tree.word_group_of(node);
    let has_substituent = words.is_some_and(|words| {
        let mut inside = tree.descendants(words);
        inside.any(|id| *tree.part(id) == Part::Substituent)
    });
    if rule == WordRule::Simple && !has_substituent {
        let text = &tree.node(node).text;
        return Err(refused(format!("{text} is a class of compounds")));
    }
    Ok(())
}

/// `deoxyadenosine` without a position is 2'-deoxyadenosine.
fn remove_usual_oxygen(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let deoxy = Part::Subtraction(Subtraction::Deoxy(Element::OXYGEN));
    let prefix = tree.previous_sibling(node);
    let prefix = prefix.filter(|id| *tree.part(*id) == deoxy);
    let Some(prefix) = prefix.filter(|id| tree.node(*id).locants.is_empty()) else {
        return Ok(());
    };
    let before = tree.previous_leaf(prefix).map(|before| tree.part(before));
    if matches!(before, Some(Part::Subtraction(_))) {
        return Ok(());
    }
    let fragment = draft.fragment_of(node)?;
    let locant = Locant::from_normal("2'");
    draft.take_away(fragment, Element::OXYGEN, &locant)?;
    draft.tree.detach(prefix);
    Ok(())
}

/// `imidazolium` is imidazol-3-ium.
fn place_ium(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let next = tree.next_sibling(node);
    let is_ium = |id: &NodeId| is_suffix(tree.part(*id)) && tree.node(*id).text.as_ref() == "ium";
    if let Some(suffix) = next.filter(is_ium)
        && let Some(atom) = at(draft, draft.fragment_of(node)?, "3")
    {
        draft.set_sites(suffix, Sites::Usual(atom));
    }
    Ok(())
}

/// A chain that can join two groups binds with both ends, so a substituent goes to its end. The
/// chain of `methylethyl` does not: that is prop-2-yl.
fn join_at_end(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let Some(data) = group(tree, node) else {
        return Ok(());
    };
    if !data.has(GroupTrait::Joiner) || data.entry.is_some() {
        return Ok(());
    }
    let fragment = draft.fragment_of(node)?;
    let length = draft.workshop.chain_length(fragment);
    let is_alkane = data.kind == GroupKind::Chain && data.subkind == GroupSubkind::AlkaneStem;
    if length < 2 || is_alkane && follows_alkyl(draft, node) {
        return Ok(());
    }
    let unit = tree.parent(node);
    if unit.is_some_and(|unit| *tree.part(unit) == Part::Root) {
        return Ok(());
    }
    let end = at(draft, fragment, &length.to_string());
    let end = end.ok_or_else(|| refused("a chain has no atom at its end"))?;
    let rank = u16::try_from(length).ok().and_then(AtomRank::new);
    draft.workshop.fragment_mut(fragment).entry = Some(end);
    group_mut(&mut draft.tree, node)?.entry = rank.map(AtomPlace::Rank);
    Ok(())
}

fn follows_alkyl(draft: &Draft, node: NodeId) -> bool {
    let tree = &draft.tree;
    let unit = tree.parent(node);
    let Some(before) = unit.and_then(|unit| tree.previous_sibling(unit)) else {
        return false;
    };
    let [previous] = *children(tree, before, is_group).as_slice() else {
        return false;
    };
    let is_alkane = group(tree, previous).is_some_and(|group| {
        group.kind == GroupKind::Chain && group.subkind == GroupSubkind::AlkaneStem
    });
    is_alkane && !ends_with_joiner(draft, previous)
}

/// Whether the suffix behind a group has an open end of its own, as `oxy` and `sulfonyl` do. The
/// group is then no plain alkyl.
pub(super) fn ends_with_joiner(draft: &Draft, node: NodeId) -> bool {
    let Some(suffix) = next_of(&draft.tree, node, is_suffix) else {
        return false;
    };
    let added = draft.suffix_fragment(suffix);
    added.is_some_and(|added| !draft.workshop.fragment(added).open_ends.is_empty())
}
