//! `D` and `L` in front of an amino acid or a sugar.

use super::parts::{children, group, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::turns::opposite;
use crate::molecule::StereoGroup;
use crate::reading::Refusal;
use crate::sugars::series;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupKind, GroupTrait};
use crate::tree::part::Part;
use crate::tree::terms::{Handed, StereoTerm};

/// Uses `D`, `L` and `DL` for the part behind them. A term that is about nothing here stays in the
/// tree. `applyDLPrefixes`
pub(in crate::components) fn apply(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_term = |part: &Part| matches!(part, Part::Stereo(StereoTerm::Handed(_)));
    for term in children(&draft.tree, unit, is_term) {
        budget.spend(1)?;
        let Part::Stereo(StereoTerm::Handed(handed)) = *draft.tree.part(term) else {
            continue;
        };
        let tree = &draft.tree;
        let mut target = tree.next_sibling(term);
        // `D-(+)-glucose`
        if let Some(rotation) = target
            && *tree.part(rotation) == Part::Stereo(StereoTerm::OpticalRotation)
        {
            target = tree.next_sibling(rotation);
        }
        let Some(target) = target else {
            continue;
        };
        let data = group(&draft.tree, target);
        let is_used = if data.is_some_and(|group| group.kind == GroupKind::AminoAcid) {
            apply_to_amino_acid(draft, target, handed)?
        } else {
            series::apply(draft, target, handed, budget)?
        };
        if is_used {
            draft.tree.detach(term);
        }
    }
    Ok(())
}

/// The tables have the L forms. False for an acid without a centre, which may get one from a
/// substituent later. `applyDlStereochemistryToAminoAcid`
pub(super) fn apply_to_amino_acid(
    draft: &mut Draft,
    acid: NodeId,
    handed: Handed,
) -> Result<bool, Refusal> {
    let fragment = draft.fragment_of(acid)?;
    let shop = &draft.workshop;
    let atoms = shop.fragment(fragment).atoms().iter().copied();
    let centres: Vec<_> = atoms
        .filter(|atom| shop.atom(*atom).configuration.is_some())
        .collect();
    if centres.is_empty() {
        return Ok(false);
    }
    let is_mirrored = match handed {
        Handed::Dl => None,
        Handed::L | Handed::LSerine => Some(false),
        Handed::D | Handed::DSerine => Some(true),
        Handed::DGlyceraldehyde | Handed::LGlyceraldehyde => {
            let reason = "an amino acid is compared with serine and not with glyceraldehyde";
            return Err(refused(reason));
        }
    };
    let is_opposite =
        group(&draft.tree, acid).is_some_and(|group| group.has(GroupTrait::NaturalIsMirrorImage));
    let group = is_mirrored.is_none().then(|| draft.new_mirror_group());
    for centre in centres {
        draft.assumed.remove(&centre);
        if let Some(configuration) = &mut draft.workshop.atom_mut(centre).configuration {
            if let Some(group) = group {
                configuration.group = StereoGroup::Racemic(group);
            } else if is_mirrored != Some(is_opposite) {
                configuration.turn = opposite(configuration.turn);
            }
        }
    }
    Ok(true)
}
