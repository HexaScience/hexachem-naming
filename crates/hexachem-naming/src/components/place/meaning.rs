//! What several positions in a row are about, as `1,4` in `1,4-dichlorobenzene`.

use super::parts::{children, group, is_locants, is_suffix, multiplier, positions, refused};
use super::special_uses::use_elsewhere;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::SuffixKind;

/// Puts each list of positions next to the multiplier that it belongs to, or gives it to the part
/// that needs it. A single position is left for later. `last` is the last substituent or root of
/// the word. `determineLocantMeaning`
pub(in crate::components) fn settle(
    draft: &mut Draft,
    unit: NodeId,
    last: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in children(&draft.tree, unit, is_locants) {
        budget.spend(1)?;
        let at = positions(&draft.tree, node).unwrap_or_default().to_vec();
        if at.len() < 2 {
            continue;
        }
        let Some((times, count)) = multiplier_for(draft, unit, node, at.len(), budget)? else {
            let is_used = give_to_olide(&mut draft.tree, unit, node, &at)
                || use_elsewhere(draft, node, &at, last)?;
            if !is_used {
                return Err(refused(format!("{} has no multiplier", listed(&at))));
            }
            continue;
        };
        if usize::from(count) == at.len() {
            let is_used = is_for_multiplied_root(&draft.tree, unit, node, &at)
                && use_elsewhere(draft, node, &at, last)?;
            if !is_used {
                draft.tree.put_before(times, node)?;
            }
        } else if !use_elsewhere(draft, node, &at, last)? {
            return Err(refused(format!(
                "{} does not fit a multiplier of {count}",
                listed(&at)
            )));
        }
    }
    Ok(())
}

pub(super) fn listed(at: &[Locant]) -> String {
    let texts: Vec<_> = at.iter().map(Locant::as_str).collect();
    texts.join(",")
}

/// The multiplier that the positions may belong to, with its number.
fn multiplier_for(
    draft: &Draft,
    unit: NodeId,
    node: NodeId,
    count: usize,
    budget: &mut Budget,
) -> Result<Option<(NodeId, u16)>, Refusal> {
    let tree = &draft.tree;
    let next = tree.next_sibling(node);
    let is_hydrogen = |id: &NodeId| *tree.part(*id) == Part::IndicatedHydrogen;
    // `1,2,4-1H-triazole`
    let next_but_hydrogen = tree.siblings_after(node).find(|id| !is_hydrogen(id));
    let mut depth = 0_u32;
    let mut found = None;
    for after in tree.siblings_after(node) {
        budget.spend(1)?;
        let part = tree.part(after);
        if *part == Part::StructuralOpenBracket {
            depth += 1;
        } else if *part == Part::StructuralCloseBracket {
            depth = depth.saturating_sub(1);
        }
        if depth > 0 {
            continue;
        }
        if is_locants(part) {
            break;
        }
        if let Some(times) = multiplier(tree, after) {
            if usize::from(times) == count
                && (next_but_hydrogen == Some(after) || multiplies_feature(tree, after))
            {
                return Ok(Some((after, times)));
            }
            if next == Some(after) {
                found = Some((after, times));
            }
        } else if let (Part::RingAssembly(times), true) = (part, next == Some(after)) {
            found = Some((after, *times));
            // All places of benzene are the same, so the positions can be about the suffixes.
            if !looks_alike(draft, unit)? {
                break;
            }
        } else if matches!(part, Part::RingBridge(_)) && count == 2 && next == Some(after) {
            break;
        }
    }
    Ok(found)
}

fn multiplies_feature(tree: &Tree, multiplier: NodeId) -> bool {
    let next = tree.next_sibling(multiplier).map(|next| tree.part(next));
    matches!(
        next,
        Some(Part::Suffix(_) | Part::Infix(_) | Part::Unsaturation(_) | Part::Group(_))
    )
}

fn looks_alike(draft: &Draft, unit: NodeId) -> Result<bool, Refusal> {
    let missing = || refused("an assembly of rings has no ring");
    let ring = draft.tree.group_in(unit).ok_or_else(missing)?;
    Ok(draft.workshop.atoms_look_alike(draft.fragment_of(ring)?))
}

/// Whether positions such as `4,4'` before a group with several open ends may be those of a
/// multiplied root, as in `4,4'-methylenedibenzoic acid`.
fn is_for_multiplied_root(tree: &Tree, unit: NodeId, node: NodeId, at: &[Locant]) -> bool {
    let has_primes = at.last().is_some_and(|locant| locant.primes() > 0);
    let Some(joiner) = tree.group_in(unit) else {
        return false;
    };
    if !has_primes || !tree.siblings_after(node).any(|id| id == joiner) {
        return false;
    }
    if group(tree, joiner).is_some_and(|group| group.open_ends.len() > 1) {
        return true;
    }
    let mut ends = 0_u32;
    let mut times = 1;
    for after in tree.siblings_after(joiner) {
        if let Some(count) = multiplier(tree, after) {
            times = u32::from(count);
        } else if let Part::Suffix(suffix) = tree.part(after)
            && suffix.kind == SuffixKind::Inline
        {
            ends = ends.saturating_add(times);
            times = 1;
        }
    }
    ends >= 2
}

/// Gives both positions of `1,4-butanolide` to the suffix: 1 is the carbon of the acid, and the
/// oxygen of the ring binds at the other. `assignOlideLocantPair`
fn give_to_olide(tree: &mut Tree, unit: NodeId, node: NodeId, at: &[Locant]) -> bool {
    let [first, _] = at else {
        return false;
    };
    let chain = tree
        .group_in(unit)
        .filter(|chain| tree.next_sibling(node) == Some(*chain));
    let is_chain = |id: &NodeId| group(tree, *id).is_some_and(|it| it.kind == GroupKind::Chain);
    let Some(chain) = chain.filter(is_chain) else {
        return false;
    };
    let is_ending = |id: &NodeId| matches!(tree.part(*id), Part::Unsaturation(_));
    let behind: Vec<_> = tree.siblings_after(chain).skip_while(is_ending).collect();
    let is_olide = |id: &NodeId| {
        let suffix = tree.part(*id).suffix();
        suffix.is_some_and(|suffix| suffix.name == SuffixName::Olide)
            && tree.node(*id).locants.is_empty()
    };
    let next = behind.get(1);
    let is_followed = next.is_some_and(|id| is_suffix(tree.part(*id)));
    let Some(suffix) = behind.first().copied().filter(is_olide) else {
        return false;
    };
    if first.as_str() != "1" || is_followed {
        return false;
    }
    tree.node_mut(suffix).locants = at.to_vec();
    tree.detach(node);
    true
}
