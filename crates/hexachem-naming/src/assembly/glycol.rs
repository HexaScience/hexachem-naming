//! `ethylene glycol` and `ethylene glycol dimethyl ether`.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::functions::FunctionalClass;
use crate::tree::groups::{Labels, Notation};
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

impl Draft {
    /// `StructureBuilder.buildGlycol`
    pub(super) fn join_glycol(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let word = self.word_at(words, 0)?;
        self.join_parts(word, budget)?;
        let group = self.main_group_of(word)?;
        let results = Results::new(self, group);
        let ends = results.ends(&self.workshop).len();
        if ends != 2 {
            let letters = self.letters(word);
            let reason = format!("\"{letters}\" has {ends} open ends instead of 2");
            return Err(refused(reason));
        }
        let function = self.word_at(words, 1)?;
        self.expect_kind(function, WordKind::FunctionalTerm)?;
        let nodes = self.tree.descendants(function);
        let mut found = nodes.filter_map(|node| {
            if let Part::FunctionalClass(FunctionalClass::Glycol(first)) = self.tree.part(node) {
                Some(first.clone())
            } else {
                None
            }
        });
        let (Some(first), None) = (found.next(), found.next()) else {
            return Err(refused("the word glycol is missing"));
        };
        drop(found);
        for structure in [first, Notation::new("O")] {
            results.expect_single(self, 0)?;
            let hydroxy = self.draw(&structure, &Labels::None, budget)?;
            let atom = self.workshop.fragment(hydroxy).first_atom();
            let atom = atom.ok_or_else(|| refused("the word glycol has no atom"))?;
            let to = self.take_end(&results, 0, budget)?;
            self.workshop
                .absorb_with_bond(atom, to, BondOrder::Single)?;
        }
        Ok(())
    }

    /// `StructureBuilder.buildGlycolEther`
    pub(super) fn join_glycol_ether(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let glycol = self.word_at(words, 0)?;
        self.expect_kind(glycol, WordKind::Full)?;
        self.join_parts(glycol, budget)?;
        let mut others = Vec::new();
        for word in words.get(1..).unwrap_or_default() {
            if self.tree.word_kind(*word) != Some(WordKind::FunctionalTerm) {
                others.push(self.join_word(*word, budget)?);
            } else if !self.title(*word).eq_ignore_ascii_case("ether") {
                let letters = self.letters(*word);
                return Err(refused(format!("\"{letters}\" does not fit a glycol")));
            }
        }
        let group = self.main_group_of(glycol)?;
        let oxygens = self.workshop.hydroxy_groups(self.fragment_of(group)?);
        if others.is_empty() || oxygens.len() < others.len() {
            let letters = self.letters(glycol);
            let [count, wanted] = [oxygens.len(), others.len()];
            let reason =
                format!("{wanted} ethers do not fit {count} hydroxy groups of \"{letters}\"");
            return Err(refused(reason));
        }
        for (other, oxygen) in others.iter().zip(oxygens) {
            if other.ends(&self.workshop).is_empty() {
                let site = other.take_acid_site(&mut self.workshop)?;
                self.workshop.atom_mut(site).neutralise();
                self.workshop.take_place_of(site, oxygen)?;
            } else {
                let atom = self.take_end(other, 0, budget)?;
                self.workshop.add_bond(oxygen, atom, BondOrder::Single)?;
            }
        }
        Ok(())
    }
}
