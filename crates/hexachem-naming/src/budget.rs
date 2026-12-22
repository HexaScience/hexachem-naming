//! Counts the work and the atoms of one name, so that a hostile text cannot keep the program busy.

use crate::options::Limits;
use crate::reading::{Limit, Refusal};

/// What is left to spend. One budget serves every interpretation of a name.
#[derive(Debug)]
pub(crate) struct Budget {
    work: u64,
    atoms: usize,
}

impl Budget {
    pub(crate) const fn new(limits: &Limits) -> Self {
        Self {
            work: limits.max_work,
            atoms: limits.max_atoms,
        }
    }

    /// Pays for `units` of work before they are done.
    pub(crate) fn spend(&mut self, units: u64) -> Result<(), Refusal> {
        self.work = self
            .work
            .checked_sub(units)
            .ok_or(Refusal::LimitReached(Limit::Work))?;
        Ok(())
    }

    /// Pays for `count` new atoms before they are made. Nothing gives them back: the atoms of a
    /// fragment that is thrown away took their work too.
    pub(crate) fn spend_atoms(&mut self, count: usize) -> Result<(), Refusal> {
        self.atoms = self
            .atoms
            .checked_sub(count)
            .ok_or(Refusal::LimitReached(Limit::Atoms))?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_budget_ends_with_a_refusal() {
        let limits = Limits {
            max_work: 3,
            ..Limits::default()
        };
        let mut budget = Budget::new(&limits);
        assert_eq!(budget.spend(3), Ok(()));
        assert_eq!(budget.spend(1), Err(Refusal::LimitReached(Limit::Work)));
    }

    #[test]
    fn atoms_have_a_limit_of_their_own() {
        let limits = Limits {
            max_atoms: 2,
            ..Limits::default()
        };
        let mut budget = Budget::new(&limits);
        assert_eq!(budget.spend_atoms(2), Ok(()));
        let refused = Err(Refusal::LimitReached(Limit::Atoms));
        assert_eq!(budget.spend_atoms(1), refused);
        assert_eq!(budget.spend(1), Ok(()));
    }
}
