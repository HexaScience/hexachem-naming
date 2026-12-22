//! Suffixes that mean something else than their letters say.

use super::look::{
    children_where, contradiction, count, group, is_group, is_suffix, lose_trait, multiplier,
    suffix, suffix_mut, text,
};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::{SuffixKind, SuffixShape};

/// `ComponentGenerator.handleSuffixIrregularities`
pub(super) fn correct_suffixes(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    for node in children_where(tree, holder, is_suffix) {
        match text(tree, node) {
            "ic" | "ous" => need_acid(tree, node)?,
            "quinone" | "quinon" => read_quinone(tree, node)?,
            "ylene" | "ylen" => read_ylene(tree, node)?,
            "ylium" => read_ylium(tree, node)?,
            "nitrolic acid" | "nitrolicacid" => join_nitrolic_acid(tree, holder, node)?,
            _ => {}
        }
    }
    Ok(())
}

/// `ethanoic` alone is no compound. The word `acid` is a part of the suffix, or something of the
/// salt or ester follows.
pub(super) fn need_acid(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    if tree.next_leaf(node).is_some() {
        return Ok(());
    }
    let name = text(tree, node);
    Err(contradiction(format!(
        "\"acid\" does not follow \"{name}\""
    )))
}

/// The nearest group in front of a part.
fn group_before(tree: &Tree, node: NodeId) -> Option<NodeId> {
    let mut before = tree.siblings_before(node);
    before.find(|before| is_group(tree.part(*before)))
}

fn rename(tree: &mut Tree, node: NodeId, name: &str) {
    tree.node_mut(node).text = name.into();
    if let Some(suffix) = suffix_mut(tree, node) {
        suffix.also = None;
    }
}

/// `quinone` has two ketones.
fn read_quinone(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    rename(tree, node, "one");
    let before = tree.previous_sibling(node);
    let counted = before.and_then(|before| Some((before, count(tree, before)?)));
    let Some((before, times)) = counted else {
        let two = tree.add(Node::added(multiplier(2)));
        return tree.put_before(node, two);
    };
    let twice = times.checked_mul(2).ok_or_else(|| {
        let name = text(tree, before);
        contradiction(format!("\"{name}\" is too large a number for a quinone"))
    })?;
    if let Part::Multiplier(multiplier) = &mut tree.node_mut(before).part {
        multiplier.count = twice;
    }
    Ok(())
}

/// `phenylene` binds twice.
fn read_ylene(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(before) = group_before(tree, node) else {
        let name = text(tree, node);
        return Err(contradiction(format!("no group stands before \"{name}\"")));
    };
    rename(tree, node, "yl");
    if let Some(group) = tree.node_mut(before).part.group_mut() {
        lose_trait(group, GroupTrait::Joiner);
    }
    let two = tree.add(Node::added(multiplier(2)));
    tree.put_before(node, two)
}

/// `ylium` behind an acid makes an acylium ion. Behind another group it takes a hydride away, and
/// then the grammar has a suffix of its own for it.
fn read_ylium(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let is_acylium = suffix(tree, node).is_some_and(|suffix| {
        suffix.name == SuffixName::Acylium && suffix.prefix.is_none() && suffix.infixes.is_empty()
    });
    let before = group_before(tree, node).and_then(|before| group(tree, before));
    let is_acid = before.is_some_and(|group| {
        matches!(
            group.kind,
            GroupKind::AcidStem | GroupKind::ChalcogenAcidStem | GroupKind::NonCarboxylicAcid
        )
    });
    let follows_o = tree
        .previous_sibling(node)
        .is_some_and(|before| tree.node(before).skipped.ends_with(['o', 'O']));
    if !is_acylium || is_acid || follows_o {
        return Ok(());
    }
    // `9-anthrylium` is short for `9-anthracenylium`.
    if !before.is_some_and(|group| group.subkind == GroupSubkind::ArylSubstituent) {
        return Err(contradiction(
            "\"ylium\" takes a hydride away here and does not make an acylium ion",
        ));
    }
    if let Some(suffix) = suffix_mut(tree, node) {
        suffix.name = SuffixName::Ylium;
        suffix.kind = SuffixKind::Charge;
        suffix.shape = SuffixShape::Usual;
    }
    Ok(())
}

/// In `methylnitrolic acid` the acid is the suffix of `meth`.
fn join_nitrolic_acid(tree: &mut Tree, holder: NodeId, node: NodeId) -> Result<(), Refusal> {
    if group_before(tree, node).is_some() {
        return Ok(());
    }
    let is_substituent = |before: &NodeId| matches!(tree.part(*before), Part::Substituent);
    let substituent = tree.previous_sibling(holder).filter(is_substituent);
    let is_alone = tree.children(holder).len() == 1;
    let Some(substituent) = substituent.filter(|_| is_alone) else {
        return Err(contradiction(
            "no substituent stands before \"nitrolic acid\"",
        ));
    };
    let endings = children_where(tree, substituent, is_suffix);
    let [yl] = endings.as_slice() else {
        return Err(contradiction(
            "\"nitrolic acid\" needs a substituent with one suffix, \"yl\"",
        ));
    };
    if text(tree, *yl) != "yl" {
        return Err(contradiction(
            "\"nitrolic acid\" needs a substituent with one suffix, \"yl\"",
        ));
    }
    tree.detach(*yl);
    for child in tree.children(substituent).to_vec() {
        tree.put_before(node, child)?;
    }
    tree.detach(substituent);
    Ok(())
}
