//! Groups whose meaning depends on what stands around them.

use super::acids::{
    correct_amino_acid, correct_coenzyme_a, correct_hydrogen, correct_phospho, correct_pyruvate,
    correct_sphinganine, give_acid_ends,
};
use super::glycols::{correct_ethylene, correct_methylene, correct_propylene};
use super::inorganic::correct_centre;
use super::look::{contradiction, count, group, is_multiplier, is_suffix, multiplier, text};
use super::ring_names::{correct_chromene, correct_middle_ring, refuse_thiophenol};
use super::salts::{correct_pair, correct_salt};
use super::suffixes::need_acid;
use super::sugars::open_sugar;
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Surroundings, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait};
use crate::tree::part::Part;

/// `ComponentGenerator.handleGroupIrregularities`
pub(super) fn correct_group(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(this) = group(tree, node) else {
        return Ok(());
    };
    let (kind, subkind) = (this.kind, this.subkind);
    let name = text(tree, node).to_owned();
    if !this.acid_sites.is_empty() && (name.ends_with("ic") || name.ends_with("ous")) {
        need_acid(tree, node)?;
    }
    if subkind == GroupSubkind::OusIcAtom && !is_followed(tree, node) {
        return Err(contradiction(format!(
            "\"{name}\" needs an anion behind it"
        )));
    }
    if name.starts_with("hydro") {
        refuse_cut_hydro(tree, node)?;
    }
    if !correct_by_name(tree, node, &name, budget)? {
        if kind == GroupKind::AminoAcid {
            correct_amino_acid(tree, node);
        } else if subkind == GroupSubkind::SaltComponent {
            correct_salt(tree, node)?;
        } else if kind == GroupKind::ElementaryAtom {
            correct_pair(tree, node)?;
        }
    }
    if kind == GroupKind::AminoAcid
        && let Some(acid) = last_group_before(tree, node)
    {
        give_acid_ends(tree, acid);
    }
    Ok(())
}

/// The corrections for single names. Says whether the name is one of them.
fn correct_by_name(
    tree: &mut Tree,
    node: NodeId,
    name: &str,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    match name {
        "thiophen" | "selenophen" | "tellurophen" => refuse_thiophenol(tree, node)?,
        "chromen" => correct_chromene(tree, node),
        "methylene" | "methylen" => correct_methylene(tree, node)?,
        "ethylene" | "ethylen" => correct_ethylene(tree, node, budget)?,
        "propylene" | "propylen" => correct_propylene(tree, node, budget)?,
        "anthr" | "anthran" | "phenanthr" | "acrid" | "xanth" | "thioxanth" | "selenoxanth"
        | "telluroxanth" | "xanthen" => correct_middle_ring(tree, node)?,
        "phospho" => correct_phospho(tree, node, budget)?,
        "hydrogen" => correct_hydrogen(tree, node)?,
        "acryl" => refuse_acryl_amide(tree, node)?,
        "azo" | "azoxy" | "nno-azoxy" | "non-azoxy" | "onn-azoxy" | "diazoamino" | "hydrazo" => {
            double_root(tree, node)?;
        }
        "coenzyme a" | "coa" => correct_coenzyme_a(tree, node)?,
        "sphinganine" | "icosasphinganine" | "eicosasphinganine" | "phytosphingosine"
        | "sphingosine" | "sphinganin" | "icosasphinganin" | "eicosasphinganin"
        | "phytosphingosin" | "sphingosin" => correct_sphinganine(tree, node),
        "sel" => refuse_selenium(tree, node)?,
        "hydroseleno" | "hydrotelluro" => refuse_cut_dihydro(tree, node)?,
        "oximino" => take_substituents(tree, node),
        "quinol" => refuse_hydroquinone(tree, node)?,
        // For another kind of group with this name, the kind decides.
        "keto" | "aldehydo" if is_simple_substituent(tree, node) => open_sugar(tree, node)?,
        "bor" | "antimon" | "arsen" | "phosphor" | "phosphate" | "phosphat" | "silicicacid"
        | "silicic acid" | "silicate" | "silicat" => correct_centre(tree, node),
        "pyruv" => correct_pyruvate(tree, node)?,
        _ => return Ok(false),
    }
    Ok(true)
}

/// `dihydroselenochromene` is a dihydro compound of selenochromene. It has no two `hydroseleno`
/// groups on chromene. OPSIN reads it so.
fn refuse_cut_dihydro(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let before = tree.previous_sibling(node);
    let times = before.and_then(|before| count(tree, before));
    let is_even = times.is_some_and(|times| times.is_multiple_of(2));
    let next = tree.next_leaf(node).and_then(|next| group(tree, next));
    let is_oxygen_ring = next.is_some_and(|next| {
        next.kind == GroupKind::Ring && next.structure.as_str().contains(['o', 'O'])
    });
    if is_even && is_oxygen_ring {
        let name = text(tree, node);
        return Err(contradiction(format!(
            "\"hydro\" in \"{name}\" is about the ring behind it"
        )));
    }
    Ok(())
}

/// `quinolyl` comes from quinoline. The name alone is hydroquinone.
fn refuse_hydroquinone(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let is_hydroquinone = group(tree, node).is_some_and(|it| it.structure.as_str().contains('O'));
    let has_suffix = tree
        .siblings_after(node)
        .any(|after| is_suffix(tree.part(after)));
    if is_hydroquinone && has_suffix {
        return Err(contradiction("quinol with a suffix comes from quinoline"));
    }
    Ok(())
}

/// `dihydromaleate` has both hydrogens of maleic acid. OPSIN also takes it for two ions
/// `hydromaleate`, which would be `bis(hydromaleate)`.
fn refuse_cut_hydro(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let name = text(tree, node);
    let before = tree.previous_sibling(node);
    let is_counted = before.is_some_and(|before| matches!(text(tree, before), "di" | "tri"));
    let is_ion = group(tree, node).is_some_and(|it| it.structure.as_str().contains("[O-]"));
    if is_counted && is_ion {
        return Err(contradiction(format!(
            "the number before \"{name}\" counts its hydrogens"
        )));
    }
    Ok(())
}

/// `methyloximino` is methoxyimino: the only hydrogen of `oximino` is the one on its oxygen.
fn take_substituents(tree: &mut Tree, node: NodeId) {
    if let Some(group) = tree.node_mut(node).part.group_mut()
        && !group.has(GroupTrait::Joiner)
    {
        group.traits.push(GroupTrait::Joiner);
    }
}

/// Whether anything follows in the whole name, also in another word group.
fn is_followed(tree: &Tree, node: NodeId) -> bool {
    tree.surroundings == Surroundings::InSalt
        || tree.next_sibling(node).is_some()
        || tree
            .ancestors(node)
            .any(|above| tree.next_sibling(above).is_some())
}

/// The last group of the part in front of the one that holds this group.
pub(super) fn last_group_before(tree: &Tree, node: NodeId) -> Option<NodeId> {
    let before = tree.previous_sibling(tree.parent(node)?)?;
    tree.groups(before).last()
}

fn is_simple_substituent(tree: &Tree, node: NodeId) -> bool {
    group(tree, node).is_some_and(|group| group.subkind == GroupSubkind::SimpleSubstituent)
}

/// `acrylamide` is the amide of acrylic acid. The other cut is an anion `amide` with a substituent.
fn refuse_acryl_amide(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let is_amide = tree
        .next_leaf(node)
        .is_some_and(|next| text(tree, next) == "amid");
    if is_simple_substituent(tree, node) && is_amide {
        return Err(contradiction(
            "the amide in \"acrylamide\" is a suffix, not an anion",
        ));
    }
    Ok(())
}

/// `triselenium` is an element, not a chain with a double bond and a charge.
fn refuse_selenium(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let is_chain = group(tree, node).is_some_and(|group| group.subkind == GroupSubkind::HeteroStem);
    if !is_chain || !tree.node(node).skipped.is_empty() {
        return Ok(());
    }
    let mut after = tree.siblings_after(node);
    let is_en = after
        .next()
        .is_some_and(|en| matches!(tree.part(en), Part::Unsaturation(_)) && text(tree, en) == "en");
    let is_ium = after
        .next()
        .is_some_and(|ium| is_suffix(tree.part(ium)) && text(tree, ium) == "ium");
    if is_en && is_ium {
        return Err(contradiction(
            "\"selenium\" is the element here, not a chain with a charge",
        ));
    }
    Ok(())
}

/// `azobenzene` has two benzene rings, one at each end of `azo`.
fn double_root(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(holder) = tree.parent(node) else {
        return Ok(());
    };
    let after = |from: NodeId| {
        let mut after = tree.siblings_after(from);
        after.find(|next| !matches!(tree.part(*next), Part::Hyphen))
    };
    let mut next = after(holder);
    if next.is_none() && tree.previous_sibling(holder).is_none() {
        // `[(E)-NNO-azoxy]benzene`
        next = tree.parent(holder).and_then(after);
    }
    let Some(root) = next.filter(|next| matches!(tree.part(*next), Part::Root)) else {
        return Ok(());
    };
    let parts = tree.children(root);
    // A suffix would belong to one of the two rings only.
    let is_plain = !parts
        .first()
        .is_some_and(|first| is_multiplier(tree.part(*first)))
        && !parts.iter().any(|part| is_suffix(tree.part(*part)));
    if !is_plain {
        return Ok(());
    }
    let two = tree.add(Node::added(multiplier(2)));
    tree.prepend(root, two)?;
    // A hyphen keeps the substituent in front out of the bracket that the rules would add.
    if let Some(before) = tree.previous_leaf(node)
        && !matches!(tree.part(before), Part::Hyphen)
    {
        let hyphen = tree.add(Node::added(Part::Hyphen));
        tree.put_after(before, hyphen)?;
    }
    Ok(())
}
