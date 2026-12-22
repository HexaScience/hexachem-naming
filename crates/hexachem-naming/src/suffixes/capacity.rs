//! How many substituents a group of one atom can still take, before its suffixes are joined to it.

use super::parts::{fragment_of, steps_of, suffix_at};
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::suffixes::SuffixShape;
use crate::vocabulary::lookup::Vocabulary;
use crate::vocabulary::suffix_rules::SuffixStep;

/// The hydrogens that are left on a group of one atom, such as `sil`, when its suffixes have taken
/// their part. `None` when the group has more atoms, or when a suffix changes the valence itself.
/// `SuffixApplier.calculateMononuclearParentSubstitutionCapacityAfterSuffixes`
pub(crate) fn capacity_after_suffixes(
    draft: &Draft,
    group: NodeId,
    suffixes: &[NodeId],
    vocabulary: &Vocabulary,
) -> Result<Option<i32>, Refusal> {
    let shop = &draft.workshop;
    let [atom] = *shop.fragment(fragment_of(draft, group)?).atoms() else {
        return Ok(None);
    };
    let mut taken = 0;
    for node in suffixes {
        let suffix = suffix_at(draft, *node)?;
        if suffix.shape == SuffixShape::CycleFormer {
            return Ok(None);
        }
        if suffix.prefix.is_some() {
            // The prefix binds with one single bond. All the rest happens on the prefix.
            taken += 1;
            continue;
        }
        for step in steps_of(draft, group, *node, vocabulary)? {
            match step {
                SuffixStep::AddGroup(_) => {
                    let fragment = draft.suffix_fragment(*node);
                    let place = fragment.and_then(|added| shop.fragment(added).first_atom());
                    let Some(place) = place else {
                        return Ok(None);
                    };
                    taken += shop.bond_sum(place);
                }
                SuffixStep::OpenEnd { bonds } => taken += i32::from(*bonds),
                SuffixStep::Charge { .. } | SuffixStep::AcidicElement(_) => return Ok(None),
                // These have happened when the fragments were made.
                SuffixStep::PrefixOnRing(_)
                | SuffixStep::HydroxyToAcidSites
                | SuffixStep::HydroxyToAnions
                | SuffixStep::HydroxyToOpenEnds
                | SuffixStep::HydroxyToCations
                | SuffixStep::RemoveOxygen(_) => {}
            }
        }
    }
    let free = i32::from(shop.substitutable_hydrogens(atom));
    Ok(Some((free - taken).max(0)))
}
