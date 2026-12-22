//! The calls to steps that other packages write.
//!
//! Each function stands where OPSIN has the call. It does nothing when the name does not need the
//! step, and refuses the name when it does. A package that is done puts its own call here or, when
//! the step is one call, in the place of the function.

use super::place::parts::children;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::{Refusal, Stage};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

const NOT_WRITTEN: Refusal = Refusal::NotBuilt(Stage::Components);

fn refuse_if(is_needed: bool) -> Result<(), Refusal> {
    if is_needed { Err(NOT_WRITTEN) } else { Ok(()) }
}

/// Package F: `components::clean::clean`. `ComponentGenerator.processParse`
pub(super) fn clean(
    draft: &Draft,
    _vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(1)?;
    refuse_if(!draft.tree.children(Tree::root()).is_empty())
}

/// Package J: large rings with rings in the place of atoms. `rings::phanes` has the atoms, and
/// the skeleton from its multiplier is not written. `PhaneAmplifier`
pub(super) fn build_phane(draft: &Draft, unit: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let is_phane = |part: &Part| {
        let group = part.group();
        *part == Part::WrittenPhaneLocants
            || group.is_some_and(|group| group.subkind == GroupSubkind::Phane)
    };
    refuse_if(!children(tree, unit, is_phane).is_empty())
}
