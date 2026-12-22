//! How often each compound is there, when the name says it.

use super::charges::Ratio;
use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;

/// The compounds with `hemi` or `sesqui`.
#[derive(Debug, Default)]
pub(super) struct Fractions {
    compounds: Vec<NodeId>,
    /// Whether the others are already doubled, because the fraction belongs to an ion.
    are_done: bool,
}

impl Draft {
    /// Uses a ratio such as `(1:2)`. `StructureBuilder.applyExplicitStoichiometryIfProvided`
    pub(super) fn apply_amounts(&mut self, budget: &mut Budget) -> Result<Ratio, Refusal> {
        let mut ratio = Ratio::Open;
        for compound in self.tree.word_groups() {
            let Part::Words(words) = &mut self.tree.node_mut(compound).part else {
                continue;
            };
            if let Some(amount) = words.amount.take() {
                self.multiply_compound(compound, usize::from(amount), budget)?;
                ratio = Ratio::Written;
            }
        }
        Ok(ratio)
    }

    /// Uses `hemi` and `sesqui`: that compound is there once or three times, and each other one
    /// twice. The first half of `StructureBuilder.manipulateStoichiometry`
    pub(super) fn apply_fractions(
        &mut self,
        ratio: Ratio,
        budget: &mut Budget,
    ) -> Result<Fractions, Refusal> {
        let compounds = self.tree.word_groups();
        let mut fractions = Fractions::default();
        for compound in &compounds {
            let leaf = self.tree.first_leaf(*compound);
            let Part::Fraction(fraction) = *self.tree.part(leaf) else {
                continue;
            };
            let title = self.title(leaf);
            if ratio == Ratio::Written {
                let reason = format!("\"{title}\" does not fit a ratio of the compounds");
                return Err(refused(reason));
            }
            if fraction.denominator != 2 {
                return Err(Refusal::NotCovered(format!("the fraction \"{title}\"")));
            }
            if compounds.len() == 1 {
                let reason = format!("\"{title}\" needs another compound");
                return Err(refused(reason));
            }
            // The word stays, so that the balance of the charges does not multiply the compound.
            let count = usize::from(fraction.numerator);
            let copies = self.multiply_compound(*compound, count, budget)?;
            fractions.compounds.extend(copies);
            fractions.compounds.push(*compound);
            if Results::new(self, *compound).charge(&self.workshop) != 0 {
                fractions.are_done = true;
            }
        }
        if fractions.are_done {
            self.double_others(&fractions, budget)?;
        }
        Ok(fractions)
    }

    /// Doubles the other compounds when the fraction does not belong to an ion.
    pub(super) fn double_for_fractions(
        &mut self,
        fractions: &Fractions,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if fractions.compounds.is_empty() || fractions.are_done {
            return Ok(());
        }
        self.double_others(fractions, budget)
    }

    fn double_others(&mut self, fractions: &Fractions, budget: &mut Budget) -> Result<(), Refusal> {
        for compound in self.tree.word_groups() {
            if !fractions.compounds.contains(&compound) {
                self.multiply_compound(compound, 2, budget)?;
            }
        }
        Ok(())
    }

    /// Copies a compound until it is there this many times. Gives the copies.
    pub(super) fn multiply_compound(
        &mut self,
        compound: NodeId,
        count: usize,
        budget: &mut Budget,
    ) -> Result<Vec<NodeId>, Refusal> {
        let mut copies = Vec::new();
        for _ in 1..count {
            let copy = self.copy(compound, 0, budget)?;
            self.tree.put_after(compound, copy)?;
            copies.push(copy);
        }
        Ok(copies)
    }
}
