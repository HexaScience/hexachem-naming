//! Joins the atoms of a conjugated ring in pairs by trying every choice.

use std::collections::BTreeSet;

use super::atoms::AtomId;
use super::workshop::Workshop;
use crate::budget::Budget;
use crate::reading::Refusal;

/// A choice that can still be changed.
struct Step {
    atom: AtomId,
    partner: AtomId,
    /// The partners that were not tried.
    others: Vec<AtomId>,
}

impl Workshop {
    /// Joins every atom that waits for a double bond with a neighbour. `None` when that is not
    /// possible.
    pub(super) fn find_pairs(
        &self,
        atoms: &[AtomId],
        budget: &mut Budget,
    ) -> Result<Option<Vec<[AtomId; 2]>>, Refusal> {
        let waiting = atoms.iter().copied().filter(|atom| self.is_pending(*atom));
        let mut left: BTreeSet<_> = waiting.collect();
        let mut steps: Vec<Step> = Vec::new();
        loop {
            budget.spend(u64::try_from(left.len()).unwrap_or(u64::MAX))?;
            let partners = |atom: AtomId| {
                let inside = self.neighbours_in_system(atom);
                inside.filter(|other| left.contains(other))
            };
            // The atom with the fewest partners leaves the fewest choices to try.
            let Some(atom) = left
                .iter()
                .copied()
                .min_by_key(|atom| partners(*atom).count())
            else {
                let pairs = steps.iter().map(|step| [step.atom, step.partner]);
                return Ok(Some(pairs.collect()));
            };
            let mut others: Vec<_> = partners(atom).collect();
            let mut next = others.pop().map(|partner| Step {
                atom,
                partner,
                others,
            });
            while next.is_none() {
                let Some(mut last) = steps.pop() else {
                    return Ok(None);
                };
                left.extend([last.atom, last.partner]);
                next = last.others.pop().map(|partner| Step { partner, ..last });
            }
            if let Some(step) = next {
                left.remove(&step.atom);
                left.remove(&step.partner);
                steps.push(step);
            }
        }
    }
}
