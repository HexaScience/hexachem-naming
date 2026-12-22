//! Joins the fragments of a tree, following its word rules.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::{Refusal, Stage};
use crate::vocabulary::Vocabulary;

/// Makes one structure of all the fragments.
pub(crate) fn join(
    _draft: &mut Draft,
    _vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(1)?;
    Err(Refusal::NotBuilt(Stage::Assembly))
}
