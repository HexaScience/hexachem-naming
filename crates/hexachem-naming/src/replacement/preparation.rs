//! The suffixes of a group before the rings are numbered.

use super::infixes::apply_infixes;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::fragments::FragmentKind;
use crate::reading::Refusal;
use crate::suffixes::attach::attach_suffixes;
use crate::suffixes::make::{add_prefixes, make_fragments, take_hydroxy};
use crate::suffixes::parts::{fragment_of, group_at, refused, suffixes_after};
use crate::suffixes::sites::choose_sites;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::vocabulary::lookup::Vocabulary;

/// Gives the suffixes behind a group their atoms and applies their infixes. They are joined to the
/// group later, with [`attach_suffixes`].
///
/// The suffixes of `sulfon` and `oxal` are joined at once, because `thio` and the like have to see
/// the whole acid. They leave the tree. `ComponentProcessor.preliminaryProcessSuffixes`
pub(crate) fn prepare_suffixes(
    draft: &mut Draft,
    group: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut suffixes: Vec<_> = suffixes_after(draft, group).collect();
    let is_chalcogen_acid = group_at(draft, group)?.kind == GroupKind::ChalcogenAcidStem;
    let is_oxalic_acid = &*draft.tree.node(group).text == "oxal";
    choose_sites(draft, group, &mut suffixes, budget)?;
    make_fragments(draft, group, &suffixes, vocabulary, budget)?;
    if is_chalcogen_acid {
        attach_suffixes(draft, group, &suffixes, vocabulary, budget)?;
    }
    add_prefixes(draft, &suffixes, budget)?;
    apply_infixes(draft, group, &mut suffixes, budget)?;
    take_hydroxy(draft, group, &suffixes, vocabulary, budget)?;
    if is_oxalic_acid {
        attach_suffixes(draft, group, &suffixes, vocabulary, budget)?;
        make_whole_acid(draft, group)?;
    }
    if is_chalcogen_acid || is_oxalic_acid {
        for suffix in suffixes {
            draft.tree.detach(suffix);
        }
    }
    lose_acid_sites(draft, group)
}

/// Treats oxalic acid as an acid of its own, like phosphoric acid (P-65.2.3).
fn make_whole_acid(draft: &mut Draft, group: NodeId) -> Result<(), Refusal> {
    let fragment = fragment_of(draft, group)?;
    let kind = GroupKind::NonCarboxylicAcid;
    if let Some(group) = draft.tree.node_mut(group).part.group_mut() {
        group.kind = kind;
        let whole = FragmentKind::Group(kind, group.subkind);
        draft.workshop.fragment_mut(fragment).kind = whole;
    }
    Ok(())
}

/// Takes away the acid sites that `hydrogen` in `hydrogen sulfate` has filled.
fn lose_acid_sites(draft: &mut Draft, group: NodeId) -> Result<(), Refusal> {
    let count = usize::from(group_at(draft, group)?.acid_sites_lost);
    if count == 0 {
        return Ok(());
    }
    let fragment = fragment_of(draft, group)?;
    let sites = &mut draft.workshop.fragment_mut(fragment).acid_sites;
    if count > sites.len() {
        return Err(refused("the acid has fewer places than hydrogens"));
    }
    let lost: Vec<_> = sites.drain(..count).collect();
    for site in lost {
        draft.workshop.atom_mut(site).neutralise();
    }
    Ok(())
}
