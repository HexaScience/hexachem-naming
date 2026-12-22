//! Positions in front of a group that are about something behind it: `2-propanol` is
//! propan-2-ol.

use std::collections::BTreeSet;

use super::direct::is_before_multiplier;
use super::parts::{
    children, group, group_of, is_group, is_locants, is_suffix, positions, previous_of,
    units_before,
};
use super::reach::{is_ahead, is_ahead_on_several};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffixes::SuffixShape;
use crate::tree::terms::LocantStyle;
use crate::tree::word_rules::{WordKind, WordRule};

/// Gives the last positions in front of a group to its suffixes and double bonds, when they are
/// not the place where the whole part binds. `matchLocantsToIndirectFeatures`
pub(in crate::components) fn give(
    draft: &mut Draft,
    unit: NodeId,
    rule: WordRule,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let inside = tree.children(unit).iter().copied();
    let in_front = inside.take_while(|id| !is_group(tree.part(*id)));
    let candidates: Vec<_> = in_front
        .filter(|id| is_locants(tree.part(*id)) && !is_before_multiplier(tree, *id))
        .collect();
    let Some(&node) = candidates.last() else {
        return Ok(());
    };
    let at = positions(tree, node).unwrap_or_default().to_vec();
    let main = group_of(tree, unit)?;
    if give_expected(&mut draft.tree, main, node, &at) {
        return Ok(());
    }
    let tree = &draft.tree;
    let fragment = draft.fragment_of(main)?;
    let size = draft.workshop.fragment(fragment).atoms().len();
    // `1-methyl` does not mean meth-1-yl.
    if is_of_other_word(tree, unit, node, rule, candidates.len()) || size < 2 {
        return Ok(());
    }
    let features = features_behind(draft, node);
    if candidates.len() == 1 && is_outer(draft, unit, node, &features, budget)? {
        return Ok(());
    }
    if repeats_joint(draft, main, &at) {
        draft.tree.detach(node);
        return Ok(());
    }
    let shop = &draft.workshop;
    let exist = at
        .iter()
        .all(|locant| shop.atom_at(fragment, locant).is_some());
    if exist && features.len() >= at.len() {
        for (feature, locant) in features.into_iter().zip(at) {
            draft.tree.node_mut(feature).locants = vec![locant];
        }
        draft.tree.detach(node);
    } else if let [only] = at.as_slice()
        && !is_element_position(only)
    {
        move_suffix(draft, main, node, only)?;
    }
    Ok(())
}

fn style(tree: &Tree, node: NodeId) -> Option<LocantStyle> {
    if let Part::Locants { style, .. } = tree.part(node) {
        Some(*style)
    } else {
        None
    }
}

/// `2-furyl` is furan-2-yl whatever comes later.
fn give_expected(tree: &mut Tree, main: NodeId, node: NodeId, at: &[Locant]) -> bool {
    let [only] = at else {
        return false;
    };
    let is_expected = group(tree, main).is_some_and(|it| it.front_locants.contains(only));
    let is_free = |id: &NodeId| is_suffix(tree.part(*id)) && tree.node(*id).locants.is_empty();
    let suffix = tree.next_sibling(main).filter(is_free);
    let Some(suffix) = suffix.filter(|_| is_expected) else {
        return false;
    };
    tree.node_mut(suffix).locants = vec![only.clone()];
    tree.detach(node);
    true
}

/// Whether the position in front of a word of an ester is about another word.
fn is_of_other_word(
    tree: &Tree,
    unit: NodeId,
    node: NodeId,
    rule: WordRule,
    candidates: usize,
) -> bool {
    let style = style(tree, node);
    let is_plain = !matches!(
        style,
        Some(LocantStyle::AddedHydrogen | LocantStyle::OrthoMetaPara)
    );
    let Some(word) = tree.parent(unit).filter(|_| is_plain) else {
        return false;
    };
    let Part::Word(data) = tree.part(word) else {
        return false;
    };
    let is_alone = tree.children(word).len() == 1;
    if rule == WordRule::MultiEster {
        // `1-benzyl 4-butyl terephthalate`
        let is_single = positions(tree, node).is_some_and(|at| at.len() == 1);
        return data.kind == WordKind::Substituent && is_alone && is_single;
    }
    // `propane-1,2,3-triyl 1,2-diacetate 3-propanoate`
    let words = tree.parent(word).map_or(0, |words| {
        children(tree, words, |part| matches!(part, Part::Word(_))).len()
    });
    rule == WordRule::Ester
        && *tree.part(unit) == Part::Root
        && data.kind == WordKind::Full
        && is_alone
        && words > 2
        && candidates == 1
}

/// `2-furfuryl` is furan-2-ylmethyl. The open end is on the atom outside of the ring, and the 2
/// only repeats where that atom is bound. OPSIN refuses the name. Phthaloyl binds at two atoms, so
/// the 1 of `1-phthaloyl` is a place on the next group.
fn repeats_joint(draft: &Draft, main: NodeId, at: &[Locant]) -> bool {
    let tree = &draft.tree;
    let suffixes = tree
        .siblings_after(main)
        .filter(|id| is_suffix(tree.part(*id)));
    if suffixes.count() != 1 {
        return false;
    }
    let next = tree.next_sibling(main);
    let ([only], Some(fragment), Some(Sites::Fixed(sites))) = (
        at,
        draft.fragment(main),
        next.and_then(|suffix| draft.sites(suffix)),
    ) else {
        return false;
    };
    let shop = &draft.workshop;
    let [outside] = sites[..] else {
        return false;
    };
    !shop.atom(outside).in_ring
        && shop.atom_at(fragment, only).is_some_and(|atom| {
            shop.atom(atom).in_ring && shop.bond_between(outside, atom).is_some()
        })
}

/// The suffixes, double bonds and joined compounds behind the positions that have none yet. The
/// atom of a suffix such as the one of `furfuryl` is known from the tables.
/// `findElementsMissingIndirectLocants`
fn features_behind(draft: &Draft, node: NodeId) -> Vec<NodeId> {
    let tree = &draft.tree;
    let behind = tree.siblings_after(node);
    let takes = |id: &NodeId| {
        let part = tree.part(*id);
        let is_feature = matches!(
            part,
            Part::Suffix(_) | Part::Unsaturation(_) | Part::ConjunctiveGroup(_)
        );
        is_feature && !(is_suffix(part) && is_fixed(tree, *id))
    };
    let is_free = |id: &NodeId| {
        let data = tree.node(*id);
        let is_settled = matches!(draft.sites(*id), Some(Sites::Fixed(_)));
        data.locants.is_empty() && !data.multiplied && !is_settled
    };
    behind.filter(takes).filter(is_free).collect()
}

/// The suffix of an acid has only one place.
fn is_fixed(tree: &Tree, suffix: NodeId) -> bool {
    let main = previous_of(tree, suffix, is_group).and_then(|id| group(tree, id));
    let is_cycle = tree
        .part(suffix)
        .suffix()
        .is_some_and(|suffix| suffix.shape == SuffixShape::CycleFormer);
    main.is_some_and(|main| match main.kind {
        GroupKind::AcidStem => !is_cycle,
        GroupKind::NonCarboxylicAcid | GroupKind::ChalcogenAcidStem => true,
        GroupKind::Chain
        | GroupKind::Ring
        | GroupKind::AminoAcid
        | GroupKind::Carbohydrate
        | GroupKind::ElementaryAtom
        | GroupKind::SimpleGroup
        | GroupKind::Substituent => false,
    })
}

/// Whether the only position says where the whole part binds.
fn is_outer(
    draft: &Draft,
    unit: NodeId,
    node: NodeId,
    features: &[NodeId],
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let main = group_of(tree, unit)?;
    let joins = group(tree, main).is_some_and(|group| group.joined_ends.is_some());
    let has_other = previous_of(tree, node, is_locants).is_some();
    let Some([only]) = positions(tree, node) else {
        return Ok(false);
    };
    if style(tree, node) == Some(LocantStyle::AddedHydrogen) || joins || has_other {
        return Ok(false);
    }
    // `1-imidazolylmethyl`: no position is needed on one carbon, so the 1 is about the ring.
    let is_of_ring = !features.is_empty()
        && group(tree, main).is_some_and(|group| group.kind == GroupKind::Ring)
        && only.as_str() == "1"
        && !is_shared(tree, unit, only);
    let is_needed = if is_of_ring {
        is_ahead_on_several(draft, unit, only, budget)?
    } else {
        is_ahead(draft, unit, only, budget)?
    };
    if !is_needed {
        return Ok(false);
    }
    let is_settled = features
        .first()
        .is_none_or(|first| matches!(draft.sites(*first), Some(Sites::Usual(_))));
    Ok(is_settled || !is_alone_on_even_parent(draft, unit, budget)?)
}

/// `1-azido-1-cyclobutyl`: two parts on the same atom, so the position is not about the ring.
fn is_shared(tree: &Tree, unit: NodeId, locant: &Locant) -> bool {
    units_before(tree, unit).into_iter().any(|other| {
        let nodes = children(tree, other, is_locants).into_iter();
        let mut lists = nodes.filter_map(|node| positions(tree, node));
        tree.node(other).locants.contains(locant) || lists.any(|at| at.contains(locant))
    })
}

/// All places of benzene are the same, so in `2-propenylbenzene` the 2 is about the propenyl.
/// `isLoneSubstituentOnUnsuffixedSymmetricParent`
fn is_alone_on_even_parent(
    draft: &Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let Some(word) = tree.parent(unit) else {
        return Ok(false);
    };
    let [first, root] = *tree.children(word) else {
        return Ok(false);
    };
    let is_multiplied =
        !children(tree, unit, |part| matches!(part, Part::Multiplier(_))).is_empty();
    let is_bare = |id: &NodeId| {
        matches!(
            tree.part(*id),
            Part::Group(_) | Part::Hyphen | Part::Unsaturation(BondOrder::Single)
        )
    };
    let is_alone = first == unit
        && *tree.part(unit) == Part::Substituent
        && matches!(tree.part(word), Part::Word(_))
        && *tree.part(root) == Part::Root
        && !is_multiplied
        && tree.children(root).iter().all(is_bare);
    if !is_alone {
        return Ok(false);
    }
    let parent = draft.fragment_of(group_of(tree, root)?)?;
    let shop = &draft.workshop;
    let atoms: BTreeSet<_> = shop.fragment(parent).atoms().iter().copied().collect();
    shop.are_equivalent(&atoms, budget)
}

/// `N`, `N'` or `N5`, and no number.
fn is_element_position(locant: &Locant) -> bool {
    let beside = locant.element_beside();
    locant.is_element() || beside.is_some_and(|beside| beside.neighbour.is_numeric())
}

/// `2'-butyronaphthone`: the chain binds to another atom of the ring that the suffix brings.
fn move_suffix(
    draft: &mut Draft,
    main: NodeId,
    node: NodeId,
    locant: &Locant,
) -> Result<(), Refusal> {
    for suffix in draft.suffixes(main).to_vec() {
        let shop = &mut draft.workshop;
        let Some(target) = shop.atom_at(suffix, locant) else {
            continue;
        };
        let Some(place) = shop.fragment(suffix).first_atom() else {
            continue;
        };
        let has_number = |atom: &AtomId| {
            let mut labels = shop.atom(*atom).locants().iter();
            labels.any(Locant::is_numeric)
        };
        let bound = shop.neighbours(place).find(has_number);
        if let Some(bond) = bound.and_then(|bound| shop.bond_between(place, bound)) {
            let order = shop.bond(bond).order;
            shop.remove_bond(bond);
            shop.add_bond(place, target, order)?;
            draft.tree.detach(node);
        }
    }
    Ok(())
}

/// The same for the ring of a spiro name, where every place is in the ring. False when there are
/// not enough parts that need one. `parts` are those of the ring.
pub(in crate::components) fn give_to_features(
    draft: &mut Draft,
    node: NodeId,
    parts: &[NodeId],
) -> bool {
    let mut features = features_behind(draft, node);
    let tree = &mut draft.tree;
    features.retain(|feature| parts.contains(feature));
    let at = positions(tree, node).unwrap_or_default().to_vec();
    if at.is_empty() || features.len() < at.len() {
        return false;
    }
    for (feature, locant) in features.into_iter().zip(at) {
        tree.node_mut(feature).locants = vec![locant];
    }
    tree.detach(node);
    true
}
