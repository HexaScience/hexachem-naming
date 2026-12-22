//! `D` and `L` in front of a sugar or of the prefix of a sugar.

use super::parts::{contradiction, sugar};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::turns::opposite;
use crate::molecule::StereoGroup;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupTrait;
use crate::tree::part::Part;
use crate::tree::terms::{Fischer, Handed, StereoTerm};

/// The mirror image that a term asks for, compared with the D sugars of the tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Series {
    D,
    L,
    /// Both in equal parts.
    Both,
}

/// Uses `D`, `L` or `DL` for the part behind it. Says whether that part is a sugar or the prefix of
/// one; the caller then takes the term out of the tree.
///
/// The sugar part of `ComponentProcessor.applyDLPrefixes`
pub(crate) fn apply(
    draft: &mut Draft,
    target: NodeId,
    handed: Handed,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    budget.spend(1)?;
    if sugar(&draft.tree, target).is_some() {
        apply_to_sugar(draft, target, series(handed)?, budget)?;
        return Ok(true);
    }
    if let Part::Stereo(StereoTerm::SugarPrefix(sides)) = &mut draft.tree.node_mut(target).part {
        apply_to_prefix(sides, series(handed)?);
        return Ok(true);
    }
    Ok(false)
}

fn series(handed: Handed) -> Result<Series, Refusal> {
    match handed {
        Handed::D | Handed::DGlyceraldehyde => Ok(Series::D),
        Handed::L | Handed::LGlyceraldehyde => Ok(Series::L),
        Handed::Dl => Ok(Series::Both),
        Handed::DSerine | Handed::LSerine => {
            let reason = "a sugar is compared with glyceraldehyde and not with serine";
            Err(contradiction(reason))
        }
    }
}

/// `ComponentProcessor.applyDlStereochemistryToCarbohydrate`
fn apply_to_sugar(
    draft: &mut Draft,
    group: NodeId,
    series: Series,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let sugar = sugar(&draft.tree, group);
    let table_has_l = sugar.is_some_and(|sugar| sugar.has(GroupTrait::NaturalIsMirrorImage));
    let missing = || contradiction("a sugar has no fragment");
    let fragment = draft.fragment(group).ok_or_else(missing)?;
    let mut centres = draft.workshop.fragment(fragment).atoms().to_vec();
    centres.retain(|atom| draft.workshop.atom(*atom).configuration.is_some());
    if centres.is_empty() {
        let name = &draft.tree.node(group).text;
        let reason = format!("D or L stands before {name}, which has no stereocentre");
        return Err(contradiction(reason));
    }
    let racemic = (series == Series::Both).then(|| draft.new_mirror_group());
    for atom in centres {
        budget.spend(1)?;
        if let Some(centre) = &mut draft.workshop.atom_mut(atom).configuration {
            if let Some(number) = racemic {
                centre.group = StereoGroup::Racemic(number);
            } else if (series == Series::L) != table_has_l {
                centre.turn = opposite(centre.turn);
            }
        }
    }
    Ok(())
}

/// The prefixes of the tables are those of the D series.
///
/// After `DL` each side is unknown, as in OPSIN. That the centres keep their relation to each other
/// is lost, and the structure says less than the name.
/// `ComponentProcessor.applyDlStereochemistryToCarbohydrateConfigurationalPrefix`
fn apply_to_prefix(sides: &mut [Fischer], series: Series) {
    for side in sides {
        *side = match (series, *side) {
            (Series::D, side) => side,
            (Series::L, Fischer::Right) => Fischer::Left,
            (Series::L, Fischer::Left) => Fischer::Right,
            (Series::L, Fischer::Unknown) | (Series::Both, _) => Fischer::Unknown,
        };
    }
}
