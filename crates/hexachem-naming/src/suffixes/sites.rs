//! The atoms that take the suffixes of a trivial name, such as the two of `succin` in `succinic
//! acid`.

use super::parts::{fragment_of, group_at, refused, suffix_at, title, uncharged_after};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId};
use crate::tree::groups::{AtomRank, GroupKind};
use crate::tree::part::Part;
use crate::tree::suffixes::{InfixTarget, Suffix, SuffixKind, SuffixShape};

/// Chooses the atoms for the suffixes of a group when the tables name them. A suffix that has to
/// be there several times is copied, and the copies are added to `suffixes`.
pub(crate) fn choose_sites(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &mut Vec<NodeId>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let data = group_at(draft, group)?;
    let (sites, usual) = (data.suffix_sites.clone(), data.usual_suffix_sites.clone());
    if let Some((first, more)) = sites.split_first() {
        spread(draft, group, suffixes, (*first, more), budget)?;
    } else {
        for suffix in suffixes.iter() {
            if suffix_at(draft, *suffix)?.also.is_some() {
                return Err(unfit(draft, *suffix));
            }
        }
    }
    choose_usual_sites(draft, group, &usual)
}

/// Gives one suffix to each atom of the list. `processSuffixAppliesTo`
fn spread(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &mut Vec<NodeId>,
    (first, more): (AtomRank, &[AtomRank]),
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_acid = group_at(draft, group)?.kind == GroupKind::AcidStem;
    let fragment = fragment_of(draft, group)?;
    let Some(node) = uncharged_after(draft, group).next() else {
        if is_acid {
            let name = &draft.tree.node(group).text;
            return Err(refused(format!("{name} needs a suffix")));
        }
        return Ok(());
    };
    if is_acid && suffixes.len() > 1 {
        let name = &draft.tree.node(group).text;
        return Err(refused(format!("{name} has more than one suffix")));
    }
    let suffix = suffix_at(draft, node)?;
    if suffix.shape == SuffixShape::CycleFormer {
        let [second] = more else {
            return Err(unfit(draft, node));
        };
        let ends = vec![
            atom_at(draft, fragment, first)?,
            atom_at(draft, fragment, *second)?,
        ];
        draft.set_sites(node, Sites::Fixed(ends));
        return Ok(());
    }
    if suffix.also.is_some() && more.is_empty() {
        return Err(unfit(draft, node));
    }
    let copy = for_the_others(suffix);
    if draft.tree.node(node).locants.is_empty() {
        let atom = atom_at(draft, fragment, first)?;
        draft.set_sites(node, Sites::Fixed(vec![atom]));
    }
    // `tartarthioic acid` may have one sulfur atom or two. OPSIN takes two.
    let is_thio = |copy: &Suffix| matches!(copy.infixes.as_slice(), [only] if only.replaces == InfixTarget::Either);
    if is_thio(&copy) && !more.is_empty() {
        let name = draft.tree.node(group).text.clone();
        draft.doubt_structure(format!(
            "which acids of {name} have another atom for oxygen"
        ));
    }
    for rank in more {
        budget.spend(1)?;
        let atom = atom_at(draft, fragment, *rank)?;
        let part = Part::Suffix(Box::new(copy.clone()));
        let new = draft.tree.add(Node::added(part));
        draft.tree.put_after(node, new)?;
        draft.set_sites(new, Sites::Fixed(vec![atom]));
        suffixes.push(new);
    }
    Ok(())
}

/// The suffix of the other atoms: the same one, or the acid of `-amic acid`.
fn for_the_others(suffix: &Suffix) -> Suffix {
    if let Some(also) = suffix.also {
        return Suffix::new(SuffixKind::Root, SuffixShape::Usual, also);
    }
    let mut copy = Suffix::new(suffix.kind, suffix.shape, suffix.name);
    // An infix for a carbonyl is there for each suffix. One for a hydroxy group is there once:
    // `maleamidate` still has an acid oxygen.
    let for_each = |target| matches!(target, InfixTarget::Double | InfixTarget::Either);
    if suffix
        .infixes
        .first()
        .is_some_and(|infix| for_each(infix.replaces))
    {
        copy.infixes.clone_from(&suffix.infixes);
    }
    copy
}

/// Notes the atoms that the suffixes take when the name gives no position.
/// `applyDefaultLocantsToSuffixesIfApplicable`
fn choose_usual_sites(draft: &mut Draft, group: NodeId, usual: &[AtomRank]) -> Result<(), Refusal> {
    let suffixes: Vec<_> = uncharged_after(draft, group).collect();
    if usual.is_empty() || usual.len() != suffixes.len() {
        return Ok(());
    }
    let fragment = fragment_of(draft, group)?;
    for (suffix, rank) in suffixes.into_iter().zip(usual) {
        if draft.sites(suffix).is_none() {
            let atom = atom_at(draft, fragment, *rank)?;
            draft.set_sites(suffix, Sites::Usual(atom));
        }
    }
    Ok(())
}

fn atom_at(draft: &Draft, fragment: FragmentId, rank: AtomRank) -> Result<AtomId, Refusal> {
    let atom = draft.workshop.atom_of_rank(fragment, rank);
    atom.ok_or_else(|| refused("the atom that takes a suffix is gone"))
}

fn unfit(draft: &Draft, suffix: NodeId) -> Refusal {
    let name = title(draft, suffix);
    refused(format!("-{name} does not fit the group before it"))
}
