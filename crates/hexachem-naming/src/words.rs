//! Groups the tokens of a name into words, and the words into trees.

use crate::budget::Budget;
use crate::grammar::Grammar;
use crate::reading::{Refusal, Stage};
use crate::tree::arena::Tree;
use crate::vocabulary::Vocabulary;

/// Every way to understand the text, the most likely one first. The list is never empty.
pub(crate) fn interpretations(
    text: &str,
    _vocabulary: &Vocabulary,
    _grammar: &Grammar,
    budget: &mut Budget,
) -> Result<Vec<Tree>, Refusal> {
    budget.spend(text.len() as u64)?;
    Err(Refusal::NotBuilt(Stage::Words))
}
