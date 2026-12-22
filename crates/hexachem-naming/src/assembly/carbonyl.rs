//! `acetone oxime` and other words that take the place of the oxygen of a carbonyl.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

/// What takes the place of one oxygen.
#[derive(Debug, Clone, Copy)]
struct Replacement {
    fragment: FragmentId,
    /// The word that it comes from. `None` when it was drawn for a functional word such as
    /// `oxime`.
    word: Option<NodeId>,
}

impl Draft {
    /// `StructureBuilder.buildCarbonylDerivative`
    pub(super) fn join_carbonyl_derivative(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let parent = self.word_at(words, 0)?;
        self.expect_kind(parent, WordKind::Full)?;
        let second = self.word_at(words, 1)?;
        let is_function = self.tree.word_kind(second) == Some(WordKind::FunctionalTerm);
        let (mut replacements, locants) = if is_function {
            self.draw_replacements(second, budget)?
        } else {
            self.find_replacements(words.get(1..).unwrap_or_default())?
        };
        if !locants.is_empty() && locants.len() != replacements.len() {
            let [positions, count] = [locants.len(), replacements.len()];
            let reason = format!("{positions} positions do not fit {count} carbonyl groups");
            return Err(refused(reason));
        }
        let group = self.main_group_of(parent)?;
        // A group that is still to be multiplied is changed after that.
        let above = self.tree.ancestors(group);
        let mut inside = above.take_while(|above| *above != parent);
        let is_multiplied = inside.any(|above| self.tree.node(above).copies.is_some());
        drop(inside);
        if !is_multiplied {
            let oxygens = self.carbonyl_oxygens(self.fragment_of(group)?, &locants, budget)?;
            let now = replacements.len().min(oxygens.len());
            let later = replacements.split_off(now);
            self.replace_oxygens(&replacements, &oxygens, budget)?;
            replacements = later;
        }
        let results = self.join_word(parent, budget)?;
        if replacements.is_empty() {
            return Ok(());
        }
        // `3,3'-methylenebis(benzaldehyde) dioxime`, or a carbonyl that is a prefix. The last
        // group comes first.
        let mut oxygens = Vec::new();
        for fragment in results.fragments().iter().rev() {
            oxygens.extend(self.carbonyl_oxygens(*fragment, &locants, budget)?);
        }
        if oxygens.len() < replacements.len() {
            let letters = self.letters(parent);
            return Err(refused(format!(
                "\"{letters}\" has too few carbonyl groups"
            )));
        }
        self.replace_oxygens(&replacements, &oxygens, budget)
    }

    /// The groups of the words after the first one, as in `acetone O-ethyloxime`.
    fn find_replacements(
        &mut self,
        words: &[NodeId],
    ) -> Result<(Vec<Replacement>, Vec<Locant>), Refusal> {
        let mut found = Vec::new();
        let mut locants = Vec::new();
        for word in words {
            let fragment = self.fragment_of(self.main_group_of(*word)?)?;
            found.push(Replacement {
                fragment,
                word: Some(*word),
            });
            let place = match *self.tree.children(*word) {
                [only] if self.tree.is_bracket(only) => self.tree.node(only).locants.first(),
                // `1,3-benzothiazole-2-carbaldehyde 2-phenylhydrazone`
                [first, last] if *self.tree.part(last) == Part::Root => {
                    let locant = self.tree.node(first).locants.first();
                    let locant = locant.filter(|locant| {
                        locant.is_numeric() && self.workshop.atom_at(fragment, locant).is_none()
                    });
                    let locant = locant.cloned();
                    if locant.is_some() {
                        self.tree.node_mut(first).locants.clear();
                    }
                    locants.extend(locant);
                    None
                }
                _ => None,
            };
            locants.extend(place.cloned());
        }
        Ok((found, locants))
    }

    /// Draws a functional word as often as its multiplier says, as in `2,3-dioxime`.
    fn draw_replacements(
        &mut self,
        word: NodeId,
        budget: &mut Budget,
    ) -> Result<(Vec<Replacement>, Vec<Locant>), Refusal> {
        let count = self.take_multiplier_of(word)?.unwrap_or(1);
        let (_, group) = self.functional_group(word)?;
        let mut found = Vec::new();
        for index in 0..count {
            let fragment = self.draw(&group.structure, &group.labels, budget)?;
            // No substituent of the other words may find these numbers.
            let shop = &mut self.workshop;
            for atom in shop.fragment(fragment).atoms().to_vec() {
                let labels = shop.atom(atom).locants().to_vec();
                shop.remove_locants(atom, |_| true);
                for label in labels.iter().filter(|label| label.is_element()) {
                    shop.add_locant(atom, label.with_primes(label.primes() + index));
                }
            }
            found.push(Replacement {
                fragment,
                word: None,
            });
        }
        Ok((found, self.take_locants_of(word)?))
    }

    /// `StructureBuilder.replaceCarbonylOxygenWithReplacementFragments`
    fn replace_oxygens(
        &mut self,
        replacements: &[Replacement],
        oxygens: &[AtomId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for (replacement, oxygen) in replacements.iter().zip(oxygens) {
            let fragment = replacement.fragment;
            let parent = self.workshop.atom(*oxygen).fragment();
            let atoms = self.workshop.fragment(fragment).atoms().to_vec();
            if let [_, last] = *atoms {
                self.label_oxime(last, *oxygen, budget)?;
            }
            if let Some(word) = replacement.word {
                self.join_parts(word, budget)?;
            }
            let shop = &mut self.workshop;
            for atom in atoms {
                shop.remove_locants(atom, |locant| !locant.is_element());
                let labels = shop.atom(atom).locants().to_vec();
                for label in labels {
                    if shop.atom_at(parent, &label).is_some() {
                        shop.remove_locants(atom, |locant| *locant == label);
                    }
                }
            }
            self.take_place_of_oxygen(fragment, *oxygen)?;
            if replacement.word.is_none() {
                self.workshop.absorb(fragment, parent)?;
            }
        }
        Ok(())
    }

    /// Gives the oxygen of an oxime at the atom 2 the label `O2`.
    fn label_oxime(
        &mut self,
        last: AtomId,
        oxygen: AtomId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let shop = &mut self.workshop;
        let Some(backbone) = shop.numbered_atom_near(oxygen, budget)? else {
            return Ok(());
        };
        let number = shop.atom(backbone).locants().first().cloned();
        let element = shop.atom(last).element.known();
        if let (Some(number), Some(element)) = (number, element) {
            let label = format!("{}{number}", element.symbol());
            shop.add_locant(last, Locant::from_normal(&label));
        }
        Ok(())
    }

    fn take_place_of_oxygen(
        &mut self,
        fragment: FragmentId,
        oxygen: AtomId,
    ) -> Result<(), Refusal> {
        let title = self.title_of(fragment).to_owned();
        let shop = &mut self.workshop;
        let ends = std::mem::take(&mut shop.fragment_mut(fragment).open_ends);
        let atom = match ends.as_slice() {
            [only] => only.atom,
            [first, second] => {
                // The chlorine of `chloroxime` binds to the carbon.
                let carbon = shop.neighbours(oxygen).next();
                let carbon = carbon.filter(|carbon| shop.bond_sum(*carbon) < 4);
                let carbon = carbon.ok_or_else(|| {
                    refused(format!(
                        "the carbon before \"{title}\" has no hydrogen left"
                    ))
                })?;
                shop.add_bond(carbon, second.atom, second.order)?;
                first.atom
            }
            _ => {
                let reason = format!("\"{title}\" cannot take the place of an oxygen");
                return Err(refused(reason));
            }
        };
        let role = shop.atom(oxygen).role;
        shop.take_place_of(atom, oxygen)?;
        shop.atom_mut(atom).role = role;
        Ok(())
    }

    /// The oxygens with a double bond to carbon. With positions, only those beside one of them.
    /// `StructureBuilder.findCarbonylOxygens`
    pub(super) fn carbonyl_oxygens(
        &self,
        fragment: FragmentId,
        locants: &[Locant],
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let shop = &self.workshop;
        let mut found = Vec::new();
        for atom in shop.fragment(fragment).atoms() {
            budget.spend(1)?;
            if !is_carbonyl_oxygen(shop, *atom) {
                continue;
            }
            if !locants.is_empty() {
                let backbone = shop.numbered_atom_near(*atom, budget)?;
                let has_one = |atom| locants.iter().any(|locant| shop.has_locant(atom, locant));
                if !backbone.is_some_and(has_one) {
                    continue;
                }
            }
            found.push(*atom);
        }
        Ok(found)
    }
}

fn is_carbonyl_oxygen(shop: &Workshop, oxygen: AtomId) -> bool {
    let atom = shop.atom(oxygen);
    let [bond] = *atom.bonds() else {
        return false;
    };
    let bond = shop.bond(bond);
    atom.element == Element::OXYGEN
        && atom.charge == 0
        && bond.order == BondOrder::Double
        && shop.atom(bond.other_end(oxygen)).element == Element::CARBON
}
