//! `cyclo(alanylglycyl)` and `glycine N,N-diacetic acid`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::word_rules::WordKind;

impl Draft {
    /// Closes the ring of a cyclic peptide. `StructureBuilder.buildCyclicPeptide`
    pub(super) fn join_cyclic_peptide(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let [_, peptide] = *words else {
            return Err(refused("a cyclic peptide is one word after cyclo"));
        };
        let results = self.join_word(peptide, budget)?;
        let ends = results.ends(&self.workshop).len();
        let is_amino_acid = |group: &NodeId| {
            let group = self.tree.part(*group).group();
            group.is_some_and(|group| group.kind == GroupKind::AminoAcid)
        };
        let mut amino_acids = self.tree.groups(peptide).filter(is_amino_acid);
        let (Some(first), Some(_), 1) = (amino_acids.next(), amino_acids.next(), ends) else {
            let letters = self.letters(peptide);
            let reason = format!("\"{letters}\" needs two amino acids and one open end for a ring");
            return Err(refused(reason));
        };
        drop(amino_acids);
        let first = self.fragment_of(first)?;
        let start = self.workshop.fragment(first).entry_or_first();
        let start = start.ok_or_else(|| refused("an amino acid has no atoms"))?;
        let (_, end) = results.end(&self.workshop, 0)?;
        let atom = self.take_end(&results, 0, budget)?;
        self.workshop.add_bond(atom, start, end.order)?;
        Ok(())
    }

    /// `StructureBuilder.buildAmineDiConjunctiveSuffix`
    pub(super) fn join_amine_diacid(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let [amine, acids @ ..] = words else {
            return Err(refused("an amine and two acids are needed"));
        };
        if acids.len() != 2 {
            return Err(refused("an amine and two acids are needed"));
        }
        for word in words {
            self.expect_kind(*word, WordKind::Full)?;
            self.join_parts(*word, budget)?;
        }
        let group = self.main_group_of(*amine)?;
        let nitrogen = self.workshop.fragment(self.fragment_of(group)?).entry;
        let nitrogen = nitrogen.ok_or_else(|| {
            let title = self.title(group);
            refused(format!("the nitrogen of \"{title}\" is not known"))
        })?;
        for acid in acids {
            let place = self.word_position(*acid)?;
            if place.is_some_and(|place| place.as_str() != "N") {
                let letters = self.letters(*acid);
                return Err(refused(format!("\"{letters}\" can only be at N")));
            }
            let acid = self.main_group_of(*acid)?;
            let carbon = self.workshop.last_free_carbon(self.fragment_of(acid)?);
            let carbon = carbon.ok_or_else(|| {
                let title = self.title(acid);
                refused(format!("\"{title}\" has no carbon that can bind"))
            })?;
            self.workshop
                .add_bond(carbon, nitrogen, BondOrder::Single)?;
        }
        Ok(())
    }
}
