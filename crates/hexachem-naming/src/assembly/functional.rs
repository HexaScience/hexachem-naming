//! `diethyl ether`, `ethylene glycol` and other words that join one or two groups.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::Labels;
use crate::tree::word_rules::WordKind;

impl Draft {
    /// `StructureBuilder.buildDiValentFunctionalGroup`
    pub(super) fn join_divalent(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let word = self.word_at(words, 0)?;
        self.expect_kind(word, WordKind::Substituent)?;
        let first = self.join_word(word, budget)?;
        first.expect_single(self, 0)?;
        let next = self.word_at(words, 1)?;
        let (second, function) = match first.ends(&self.workshop).len() {
            // `tetramethylene sulfone`
            2 => {
                first.expect_single(self, 1)?;
                (first.clone(), next)
            }
            1 if self.tree.word_kind(next) == Some(WordKind::FunctionalTerm) => {
                // `methyl sulfoxide` stands for `dimethyl sulfoxide`.
                let copy = self.copy(word, 0, budget)?;
                self.tree.put_after(word, copy)?;
                (Results::new(self, copy), next)
            }
            1 => (self.join_word(next, budget)?, self.word_at(words, 2)?),
            count => {
                let letters = self.letters(word);
                let reason = format!("\"{letters}\" has {count} open ends, which is too many");
                return Err(refused(reason));
            }
        };
        let is_ring = first.fragments() == second.fragments();
        if !is_ring && second.ends(&self.workshop).len() != 1 {
            let letters = self.letters(next);
            return Err(refused(format!("\"{letters}\" does not have one open end")));
        }
        second.expect_single(self, 0)?;
        self.expect_kind(function, WordKind::FunctionalTerm)?;
        let (_, group) = self.functional_group(function)?;
        let linker = self.draw(&group.structure, &Labels::None, budget)?;
        let atom = self.workshop.fragment(linker).first_atom();
        let atom = atom.ok_or_else(|| refused("a functional word has no atom"))?;
        let from = self.take_end(&first, 0, budget)?;
        let to = self.take_end(&second, 0, budget)?;
        let shop = &mut self.workshop;
        if let [end] = shop.fragment(linker).open_ends.as_slice() {
            // `peroxide` has an atom for each side.
            let other = end.atom;
            shop.fragment_mut(linker).open_ends.clear();
            shop.add_bond(from, other, BondOrder::Single)?;
            shop.add_bond(to, atom, BondOrder::Single)?;
        } else if from == to {
            // `carbonyl sulfide`
            shop.add_bond(from, atom, BondOrder::Double)?;
        } else {
            shop.add_bond(from, atom, BondOrder::Single)?;
            shop.add_bond(to, atom, BondOrder::Single)?;
        }
        shop.absorb(linker, shop.atom(from).fragment())
    }
}
