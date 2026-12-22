//! Acids and what they are bound to.

use super::irregular::last_group_before;
use super::look::{
    children_where, contradiction, count, group, is_group, is_suffix, move_to_front, pay, suffix,
    suffix_mut, text,
};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Notation};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::SuffixKind;

/// `phospho` is a phosphate beside a biochemical compound, and PO2 elsewhere.
pub(super) fn correct_phospho(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(words) = tree.word_group_of(node) else {
        return Ok(());
    };
    pay(budget, tree.descendants(words).count())?;
    let is_biochemical = |id: NodeId| {
        group(tree, id).is_some_and(|group| {
            let is_alcohol = match text(tree, id) {
                "glycol" | "diglycol" => group.subkind == GroupSubkind::YlForAcyl,
                "glycer" => group.subkind == GroupSubkind::YlForYl,
                _ => false,
            };
            is_alcohol || comes_from_life(group)
        })
    };
    if tree.groups(words).any(is_biochemical)
        && let Some(group) = tree.node_mut(node).part.group_mut()
    {
        group.structure = Notation::new("-P(=O)(O)O");
        if !group.has(GroupTrait::Joiner) {
            group.traits.push(GroupTrait::Joiner);
        }
    }
    Ok(())
}

/// `OpsinTools.isBiochemical`
fn comes_from_life(group: &Group) -> bool {
    group.subkind == GroupSubkind::Biochemical
        || matches!(group.kind, GroupKind::Carbohydrate | GroupKind::AminoAcid)
}

/// `dihydrogenphosphate` keeps two of the hydrogens of the acid.
pub(super) fn correct_hydrogen(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(holder) = tree.parent(node) else {
        return Ok(());
    };
    let Some(next) = tree.next_sibling(holder) else {
        return Ok(());
    };
    let is_acid = |first: &NodeId| {
        group(tree, *first).is_some_and(|group| group.kind == GroupKind::NonCarboxylicAcid)
    };
    let Some(acid) = tree.children(next).first().copied().filter(is_acid) else {
        return Err(contradiction(
            "\"hydrogen\" is no substituent of what follows it",
        ));
    };
    let mut lost = 1;
    if let Some(before) = tree.previous_sibling(node)
        && let Some(count) = count(tree, before)
    {
        lost = count;
        tree.detach(before);
    }
    if let Some(acid) = tree.node_mut(acid).part.group_mut() {
        acid.acid_sites_lost = lost;
    }
    tree.detach(node);
    let others = tree.children(holder).to_vec();
    move_to_front(tree, next, &others)?;
    tree.detach(holder);
    Ok(())
}

/// One end of an acid with several, such as `succinyl`, is an acyl group. The others stay acids.
pub(super) fn give_acid_ends(tree: &mut Tree, acid: NodeId) {
    let has_several = group(tree, acid)
        .is_some_and(|acid| acid.kind == GroupKind::AcidStem && acid.suffix_sites.len() > 1);
    let ending = tree
        .siblings_after(acid)
        .find(|after| is_suffix(tree.part(*after)));
    if let Some(ending) = ending.filter(|_| has_several) {
        keep_other_acid(tree, ending);
    }
}

fn keep_other_acid(tree: &mut Tree, ending: NodeId) {
    if let Some(suffix) = suffix_mut(tree, ending) {
        suffix.also.get_or_insert(SuffixName::Ic);
    }
}

/// The compound in front of coenzyme A is an acyl group on its sulfur.
pub(super) fn correct_coenzyme_a(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(holder) = tree.parent(node) else {
        return Ok(());
    };
    if let Some(acid) = last_group_before(tree, node) {
        give_acid_ends(tree, acid);
        if let Some(acid) = tree.node_mut(acid).part.group_mut()
            && acid.kind == GroupKind::AcidStem
            && matches!(
                acid.subkind,
                GroupSubkind::YlForYl | GroupSubkind::YlForNothing
            )
        {
            acid.subkind = GroupSubkind::YlForAcyl;
        }
    }
    // Hardly any name puts a substituent on the coenzyme itself, so all of it goes together.
    let mut before: Vec<_> = tree.siblings_before(holder).collect();
    if before.is_empty() {
        return Ok(());
    }
    before.reverse();
    let bracket = tree.add(Node::added(Part::Bracket(BracketOrigin::Implied)));
    tree.put_before(holder, bracket)?;
    for node in before {
        tree.append(bracket, node)?;
    }
    Ok(())
}

/// `palmityl` or `hexadecyl` in front of sphinganine is an acyl group. Nomenclature of Lipids
/// 1976, appendix A, note a.
pub(super) fn correct_sphinganine(tree: &mut Tree, node: NodeId) {
    let Some(acid) = last_group_before(tree, node) else {
        return;
    };
    let is_chain = group(tree, acid).is_some_and(|chain| chain.subkind == GroupSubkind::AlkaneStem);
    let Some(holder) = tree.parent(acid).filter(|_| is_chain) else {
        return;
    };
    let is_inline = |part: &Part| {
        part.suffix()
            .is_some_and(|suffix| suffix.kind == SuffixKind::Inline)
    };
    let endings = children_where(tree, holder, is_inline);
    if let [yl] = endings.as_slice()
        && let Some(yl) = suffix_mut(tree, *yl)
        && yl.name == SuffixName::Yl
    {
        yl.name = SuffixName::Oyl;
    }
}

/// `methylselenopyruvate` has the group `CH3Se`, so a hyphen keeps `seleno` from replacing an oxygen
/// of the acid.
pub(super) fn correct_pyruvate(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let before = tree
        .parent(node)
        .and_then(|holder| tree.previous_sibling(holder));
    let Some(before) = before.filter(|before| tree.previous_sibling(*before).is_some()) else {
        return Ok(());
    };
    let mut parts = tree.children(before).iter().copied();
    let Some(first) = parts.find(|part| is_group(tree.part(*part))) else {
        return Ok(());
    };
    let is_replacement = matches!(text(tree, first), "thio" | "seleno" | "telluro");
    if is_replacement && tree.next_sibling(first).is_none() {
        let hyphen = tree.add(Node::added(Part::Hyphen));
        tree.put_after(first, hyphen)?;
    }
    Ok(())
}

/// `aspartyl` and `glutamyl` bind with one acid and keep the other. `asparaginic acid` is
/// aspartic acid.
pub(super) fn correct_amino_acid(tree: &mut Tree, node: NodeId) {
    let Some(acid) = group(tree, node) else {
        return;
    };
    let Some(next) = tree.next_sibling(node) else {
        return;
    };
    if acid.subkind == GroupSubkind::EndInIc {
        let is_yl = suffix(tree, next).is_some_and(|suffix| suffix.name == SuffixName::Yl);
        if acid.suffix_sites.len() == 2 && is_yl {
            keep_other_acid(tree, next);
        }
        return;
    }
    let after = tree.next_sibling(next);
    let is_acid = matches!(tree.part(next), Part::Ine)
        && after.is_some_and(|after| is_suffix(tree.part(after)) && text(tree, after) == "ic acid");
    if text(tree, node) == "asparag"
        && is_acid
        && let Some(acid) = tree.node_mut(node).part.group_mut()
    {
        acid.structure = Notation::new("N[C@@H](CC(O)=O)C");
    }
}
