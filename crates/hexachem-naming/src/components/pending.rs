//! The calls to steps that are not written yet.
//!
//! Each function stands where OPSIN has the call. It does nothing when the name does not need the
//! step, and refuses the name when it does.

use super::place::parts::children;
use crate::draft::Draft;
use crate::reading::{Refusal, Stage};
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;

/// Large rings with rings in the place of atoms. `rings::phanes` has the atoms, and the skeleton
/// from its multiplier is not written. `PhaneAmplifier`
pub(super) fn build_phane(draft: &Draft, unit: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let is_phane = |part: &Part| {
        let group = part.group();
        *part == Part::WrittenPhaneLocants
            || group.is_some_and(|group| group.subkind == GroupSubkind::Phane)
    };
    if children(tree, unit, is_phane).is_empty() {
        Ok(())
    } else {
        Err(Refusal::NotBuilt(Stage::Components))
    }
}
