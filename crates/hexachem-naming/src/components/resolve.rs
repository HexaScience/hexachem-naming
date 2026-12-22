//! Turns the parts of a tree into fragments.

use super::clean::clean;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::{Refusal, Stage};
use crate::vocabulary::Vocabulary;

/// Gives each group of the tree its fragment, with suffixes, rings and positions.
pub(crate) fn resolve(
    draft: &mut Draft,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    clean(&mut draft.tree, vocabulary, budget)?;
    Err(Refusal::NotBuilt(Stage::Components))
}
