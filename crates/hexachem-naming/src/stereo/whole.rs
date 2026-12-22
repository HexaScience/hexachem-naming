//! `rac` and `rel` in front of a whole compound.

use super::descriptors::Chirality;
use super::finish::Placing;
use super::reach;
use super::terms::written;
use crate::budget::Budget;
use crate::molecule::StereoGroup;
use crate::reading::{Doubt, Refusal};
use crate::tree::arena::NodeId;
use crate::tree::terms::ChiralSymbol;

impl Placing<'_> {
    /// Makes the known centres of a compound racemic or relative. When exactly one centre has no
    /// configuration, the term is about this one alone.
    ///
    /// With several such centres nobody knows how they stand to each other. The term is left out
    /// then, which is a doubt. `StereochemistryHandler.applyGlobalRacOrRelFlags`
    pub(super) fn whole_compound(
        &mut self,
        term: NodeId,
        group: StereoGroup,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut known = Vec::new();
        let mut open = Vec::new();
        for fragment in reach::in_whole(self.draft, term) {
            let shop = &self.draft.workshop;
            for atom in shop.fragment(fragment).atoms().iter().copied() {
                budget.spend(1)?;
                if !self.survey.centres.contains(&atom) {
                    // What the tables say about it is about to be forgotten.
                    continue;
                }
                if shop.atom(atom).configuration.is_some() {
                    known.push(atom);
                } else if self.survey.open_centres.contains(&atom) {
                    open.push(atom);
                }
            }
        }
        let is_used = match open[..] {
            [] => {
                for atom in &known {
                    let atom = self.draft.workshop.atom_mut(*atom);
                    if let Some(configuration) = &mut atom.configuration {
                        configuration.group = group;
                    }
                }
                !known.is_empty()
            }
            [only] => {
                let symbol = ChiralSymbol::R;
                let shop = &mut self.draft.workshop;
                let wanted = Chirality { symbol, group };
                match self.survey.set_chirality_at(shop, only, wanted, budget) {
                    Ok(()) => true,
                    Err(Refusal::NotCovered(_)) => false,
                    Err(refusal) => return Err(refusal),
                }
            }
            _ => false,
        };
        if !is_used {
            let term = written(self.draft, term);
            self.draft.doubts.push(Doubt::StereoLeftOut(term));
        }
        Ok(())
    }
}
