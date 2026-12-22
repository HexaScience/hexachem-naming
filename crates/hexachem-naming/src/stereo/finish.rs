//! Finds the stereocentres and gives them the configuration that the name asks for.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::molecule::Molecule;
use crate::reading::{Refusal, Stage};

/// Places the configurations and gives the finished molecule.
pub(crate) fn finish(_draft: &mut Draft, budget: &mut Budget) -> Result<Molecule, Refusal> {
    budget.spend(1)?;
    Err(Refusal::NotBuilt(Stage::Stereo))
}
