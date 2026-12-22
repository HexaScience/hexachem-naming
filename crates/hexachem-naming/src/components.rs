//! Turns the parts of a tree into fragments.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::{Refusal, Stage};
use crate::vocabulary::Vocabulary;

/// Gives each group of the tree its fragment, with suffixes, rings and positions.
pub(crate) fn resolve(
    _draft: &mut Draft,
    _vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(1)?;
    Err(Refusal::NotBuilt(Stage::Components))
}
