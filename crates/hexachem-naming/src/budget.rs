//! Counts the work of one name, so that a hostile text cannot keep the program busy.

use crate::options::Limits;
use crate::reading::{Limit, Refusal};

/// What is left to spend. One budget serves every interpretation of a name.
#[derive(Debug)]
pub(crate) struct Budget {
    work: u64,
}

impl Budget {
    pub(crate) const fn new(limits: &Limits) -> Self {
        Self {
            work: limits.max_work,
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
}
