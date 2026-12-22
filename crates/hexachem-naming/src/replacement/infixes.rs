//! Infixes: `thio` in `ethanethioic acid` replaces an oxygen of the suffix.

use super::exchange::{
    copy_charge, draw_replacement, is_one_chalcogen, make_triple, move_acid_site, move_open_ends,
    put_in_place,
};
use super::oxygens::Terminal;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::reading::Refusal;
use crate::suffixes::parts::{fragment_of, refused, suffix_at};
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffixes::{Infix, InfixTarget};

/// Applies the infixes of the suffixes of a group. A suffix can turn out to be there several
/// times, as in `butanedithione`, and its copies are added to `suffixes`.
/// `processInfixFunctionalReplacementNomenclature`
pub(super) fn apply_infixes(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &mut Vec<NodeId>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut next = 0;
    while let Some(suffix) = suffixes.get(next).copied() {
        next += 1;
        budget.spend(1)?;
        let mut infixes = suffix_at(draft, suffix)?.infixes.clone();
        let Some(first) = infixes.first() else {
            continue;
        };
        let target = changed_fragment(draft, suffix)?;
        let shop = &draft.workshop;
        let mut free = Terminal::among(shop, shop.fragment(target).atoms())?;
        let available = free.count();
        // `diperoxoic` cannot mean two of them on the one hydroxy group.
        let room = if first.replaces == InfixTarget::SingleInChain {
            free.single.len()
        } else {
            available
        };
        settle_multiplier(
            draft,
            (group, suffix),
            suffixes,
            (&mut infixes, room),
            budget,
        )?;
        // `thioimidic` is `imidothioic`: what fits one oxygen only goes first.
        infixes.sort_by_key(|infix| infix.replaces == InfixTarget::Either);
        for infix in &infixes {
            replace_one(&mut draft.workshop, infix, &mut free, available, budget)?;
        }
    }
    Ok(())
}

/// The fragment with the oxygens: the acid itself for `phosphorothioic acid`, else the suffix.
fn changed_fragment(draft: &Draft, suffix: NodeId) -> Result<FragmentId, Refusal> {
    let tree = &draft.tree;
    let mut before = tree.siblings_before(suffix);
    let before = before.find(|node| {
        !matches!(
            tree.part(*node),
            Part::Multiplier(_) | Part::Infix(_) | Part::Suffix(_)
        )
    });
    if let Some(node) = before
        && let Part::Group(group) = tree.part(node)
        && matches!(
            group.kind,
            GroupKind::NonCarboxylicAcid | GroupKind::ChalcogenAcidStem
        )
    {
        return fragment_of(draft, node);
    }
    let missing = || {
        let name = &tree.node(suffix).text;
        refused(format!("-{name} has no oxygen for an infix"))
    };
    draft.suffix_fragment(suffix).ok_or_else(missing)
}

/// Decides what a multiplier without brackets means: `butanedithioic acid` has two sulfurs in one
/// suffix, and `butanedithione` has two suffixes. The one that fits on the oxygens is right.
/// `disambiguateMultipliedInfixMeaning`
fn settle_multiplier(
    draft: &mut Draft,
    (group, suffix): (NodeId, NodeId),
    suffixes: &mut Vec<NodeId>,
    (infixes, room): (&mut Vec<Infix>, usize),
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    // The infix is still in the tree only when its multiplier has two meanings.
    let infix = tree.previous_sibling(suffix);
    let Some(infix) = infix.filter(|node| matches!(tree.part(*node), Part::Infix(_))) else {
        return Ok(());
    };
    let multiplier = tree.previous_sibling(infix);
    let count = multiplier.and_then(|node| {
        if let Part::Multiplier(multiplier) = tree.part(node) {
            Some((node, multiplier.count))
        } else {
            None
        }
    });
    let (multiplier, count) = count.ok_or_else(|| refused("an infix needs a multiplier here"))?;
    let more = usize::from(count).saturating_sub(1);
    if infixes.len() + more <= room {
        if let Some(first) = infixes.first().cloned() {
            infixes.splice(0..0, std::iter::repeat_n(first, more));
        }
    } else {
        let before = tree.previous_sibling(multiplier);
        let positions = before.and_then(|node| {
            if let Part::Locants { at, .. } = tree.part(node) {
                Some((node, at.clone()))
            } else {
                None
            }
        });
        let nodes = copy_suffix(draft, (group, suffix), more, budget)?;
        if let Some((node, at)) = positions {
            if at.len() != usize::from(count) {
                let found = at.len();
                return Err(refused(format!("{found} positions for {count} suffixes")));
            }
            for (suffix, locant) in nodes.iter().zip(at) {
                draft.tree.node_mut(*suffix).locants = vec![locant];
            }
            draft.tree.detach(node);
        }
        suffixes.extend(nodes.into_iter().skip(1));
    }
    draft.tree.detach(multiplier);
    draft.tree.detach(infix);
    Ok(())
}

/// Copies a suffix with its fragment. Gives the suffix and its copies.
fn copy_suffix(
    draft: &mut Draft,
    (group, suffix): (NodeId, NodeId),
    copies: usize,
    budget: &mut Budget,
) -> Result<Vec<NodeId>, Refusal> {
    let fragment = draft.suffix_fragment(suffix);
    let fragment =
        fragment.ok_or_else(|| refused("a suffix without atoms cannot be multiplied"))?;
    draft.tree.node_mut(suffix).multiplied = true;
    let mut nodes = vec![suffix];
    for _ in 0..copies {
        let new = draft.tree.copy(suffix, budget)?;
        let Some((_, new)) = new.first().copied() else {
            continue;
        };
        let copy = draft.workshop.copy_fragment(fragment, 0, budget)?;
        draft.set_suffix_fragment(new, Some(copy));
        if let Some(sites) = draft.sites(suffix).cloned() {
            draft.set_sites(new, sites);
        }
        draft.suffixes_mut(group)?.push(copy);
        draft.tree.put_after(suffix, new)?;
        nodes.push(new);
    }
    Ok(nodes)
}

/// Replaces one oxygen. When several would do, the choice is noted, because a later part of the
/// name may say more, as in `S-methyl ethanethioate`.
fn replace_one(
    shop: &mut Workshop,
    infix: &Infix,
    free: &mut Terminal,
    available: usize,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let missing = || {
        let atoms = infix.by.as_str();
        refused(format!("no oxygen can be replaced by {atoms}"))
    };
    let choices = match infix.replaces {
        InfixTarget::Single | InfixTarget::SingleInChain => free.single.len(),
        InfixTarget::Double => free.double.len(),
        InfixTarget::Either => available,
        InfixTarget::Both => free.single.len().min(free.double.len()),
    };
    if choices == 0 {
        return Err(missing());
    }
    let is_open = match infix.replaces {
        InfixTarget::Both => free.single.len() != 1 || free.double.len() != 1,
        InfixTarget::Single
        | InfixTarget::SingleInChain
        | InfixTarget::Double
        | InfixTarget::Either => choices != 1,
    };
    let from_double = match infix.replaces {
        InfixTarget::Single | InfixTarget::SingleInChain => false,
        InfixTarget::Double | InfixTarget::Both => true,
        InfixTarget::Either => !free.double.is_empty(),
    };
    let oxygen = take_first(if from_double {
        &mut free.double
    } else {
        &mut free.single
    });
    let oxygen = oxygen.ok_or_else(missing)?;
    let (added, first) = draw_replacement(shop, FragmentKind::Suffix, &infix.by, budget)?;
    if is_one_chalcogen(shop, added) {
        copy_charge(shop, oxygen, first);
    }
    move_acid_site(shop, oxygen, added);
    move_open_ends(shop, oxygen, added);
    if infix.replaces == InfixTarget::Both {
        let hydroxy = take_first(&mut free.single).ok_or_else(missing)?;
        make_triple(shop, oxygen, hydroxy)?;
    }
    // An earlier infix may have left a choice in which the oxygen takes part.
    let mut alike = shop.alike(oxygen).to_vec();
    put_in_place(shop, oxygen, (added, first))?;
    if !alike.is_empty() {
        alike.retain(|atom| *atom != oxygen);
        alike.push(first);
        shop.set_alike(&alike);
    }
    if is_open {
        let candidates = std::iter::once(first)
            .chain(free.double.iter().copied())
            .chain(free.single.iter().copied());
        let mut set = Vec::new();
        for atom in candidates {
            for other in std::iter::once(&atom).chain(shop.alike(atom)) {
                if !set.contains(other) {
                    set.push(*other);
                }
            }
        }
        shop.set_alike(&set);
    }
    Ok(())
}

fn take_first(atoms: &mut Vec<AtomId>) -> Option<AtomId> {
    (!atoms.is_empty()).then(|| atoms.remove(0))
}
