//! `ethanal dimethyl acetal`.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, WorkAtom, WorkElement};
use crate::fragment::fragments::FragmentKind;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::functions::FunctionalClass;
use crate::tree::part::Part;

/// The two atoms that took the place of the oxygen of a carbonyl.
#[derive(Debug, Clone, Copy)]
struct AcetalAtoms {
    atoms: [AtomId; 2],
    /// How many substituents they have.
    used: usize,
}

/// What the last word says.
#[derive(Debug)]
struct AcetalWord {
    elements: [Element; 2],
    count: usize,
    /// How many substituents each acetal has. A `hemiacetal` has one.
    substituents: usize,
}

impl Draft {
    /// `StructureBuilder.buildAcetal`
    pub(super) fn join_acetal(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let (Some((parent, others)), true) = (words.split_first(), words.len() > 1) else {
            return Err(refused("an acetal needs an aldehyde or a ketone"));
        };
        let Some((function, alcohols)) = others.split_last() else {
            return Err(refused("the word acetal is missing"));
        };
        self.join_parts(*parent, budget)?;
        let mut results = Results::default();
        for word in alcohols {
            let alcohol = self.join_word(*word, budget)?;
            let ends = alcohol.ends(&self.workshop);
            if let [only] = *ends {
                let place = self.word_position(*word)?;
                if let Some(end) = self.workshop.end_mut(only).filter(|_| place.is_some()) {
                    end.locant = place;
                }
            } else if ends.is_empty() {
                let letters = self.letters(*word);
                return Err(refused(format!(
                    "\"{letters}\" has no open end for an acetal"
                )));
            }
            results.merge(&alcohol);
        }
        let group = self.main_group_of(*parent)?;
        let oxygens = self.carbonyl_oxygens(self.fragment_of(group)?, &[], budget)?;
        let word = self.read_acetal(*function)?;
        if oxygens.len() < word.count {
            let title = self.title(group);
            let count = word.count;
            let reason = format!("\"{title}\" has too few carbonyl groups for {count} acetals");
            return Err(refused(reason));
        }
        let ends = results.ends(&self.workshop).len();
        if ends != word.count * word.substituents {
            let letters = self.letters(*function);
            let reason = format!("{ends} groups are the wrong number for \"{letters}\"");
            return Err(refused(reason));
        }
        let mut acetals = Vec::new();
        for oxygen in oxygens.into_iter().take(word.count) {
            acetals.push(self.make_acetal(oxygen, word.elements, budget)?);
        }
        self.join_to_acetals(&results, acetals, word.substituents)
    }

    /// Reads the last word. `StructureBuilder.replaceChalcogensInAcetal`
    fn read_acetal(&self, word: NodeId) -> Result<AcetalWord, Refusal> {
        let letters = || self.letters(word);
        let nodes = self.tree.descendants(word);
        let mut classes = nodes.filter_map(|node| {
            let part = self.tree.part(node);
            if let Part::FunctionalClass(FunctionalClass::Acetal(elements)) = part {
                Some((node, *elements))
            } else {
                None
            }
        });
        let (Some((class, mut elements)), None) = (classes.next(), classes.next()) else {
            return Err(refused("the word acetal is missing"));
        };
        let title = self.title(class);
        let is_hemi = title.contains("hemi");
        let mut before: Vec<_> = self.tree.siblings_before(class).collect();
        // Nearest first, so the start of the word is last.
        let nearest = before.first().and_then(|node| self.multiplier(*node));
        let count = nearest.unwrap_or(1);
        if nearest.is_none() {
            let first = before.last().and_then(|node| self.multiplier(*node));
            if first.is_some() {
                before.pop();
            }
            let mut slots = elements.iter_mut();
            for node in before.iter().rev() {
                let element = self.chalcogen(*node);
                let element = element.ok_or_else(|| {
                    refused(format!("\"{}\" has a part that does not fit", letters()))
                })?;
                for _ in 0..first.unwrap_or(1) {
                    let slot = slots.next().filter(|slot| **slot == Element::OXYGEN);
                    let slot = slot.ok_or_else(|| {
                        refused(format!("\"{}\" replaces more than two oxygens", letters()))
                    })?;
                    *slot = element;
                }
            }
        }
        Ok(AcetalWord {
            elements,
            count,
            substituents: if is_hemi { 1 } else { 2 },
        })
    }

    /// The element of `thio`, `seleno` or `telluro` before `acetal`.
    fn chalcogen(&self, node: NodeId) -> Option<Element> {
        let group = self.tree.part(node).group()?;
        let mut letters = group.structure.as_str().trim_start_matches('[').chars();
        let first = letters.next()?;
        let rest = letters.take_while(char::is_ascii_lowercase);
        let symbol: String = std::iter::once(first).chain(rest).collect();
        let element = Element::from_symbol(&symbol)?;
        let is_chalcogen = WorkElement::from(element).is_chalcogen();
        is_chalcogen.then_some(element)
    }

    /// `StructureBuilder.formAcetal`
    fn make_acetal(
        &mut self,
        oxygen: AtomId,
        elements: [Element; 2],
        budget: &mut Budget,
    ) -> Result<AcetalAtoms, Refusal> {
        let shop = &mut self.workshop;
        let parent = shop.atom(oxygen).fragment();
        let carbon = shop.neighbours(oxygen).next();
        let carbon = carbon.ok_or_else(|| refused("a carbonyl group has no carbon"))?;
        shop.remove_atom(oxygen);
        let fragment = shop.add_fragment(FragmentKind::Other);
        let [first, second] = elements;
        let mut add = |element| shop.add_atom(fragment, WorkAtom::new(element), budget);
        let atoms = [add(first)?, add(second)?];
        for (atom, element) in atoms.into_iter().zip(elements) {
            let mut labels = (0..).map(|primes| Locant::from_element(element, primes));
            if let Some(label) = labels.find(|label| shop.atom_at(fragment, label).is_none()) {
                shop.add_locant(atom, label);
            }
            shop.add_bond(carbon, atom, BondOrder::Single)?;
        }
        shop.absorb(fragment, parent)?;
        Ok(AcetalAtoms { atoms, used: 0 })
    }

    /// Joins the substituents, the last one first. A position names an atom of the acetal, or the
    /// carbon that carries it. `StructureBuilder.connectSubstituentsToAcetal`
    fn join_to_acetals(
        &mut self,
        results: &Results,
        mut acetals: Vec<AcetalAtoms>,
        limit: usize,
    ) -> Result<(), Refusal> {
        let shop = &mut self.workshop;
        for place in results.ends(shop).into_iter().rev() {
            let Some(end) = shop.end(place).cloned() else {
                continue;
            };
            shop.remove_end(place);
            let found = acetals.iter().enumerate().find_map(|(index, acetal)| {
                let atom = acetal.place(shop, end.locant.as_ref())?;
                Some((index, atom))
            });
            let (index, atom) = found.ok_or_else(|| {
                let place = end.locant.as_ref().map(ToString::to_string);
                let place = place.unwrap_or_default();
                refused(format!("the acetal has no free place {place}"))
            })?;
            shop.add_bond(end.atom, atom, end.order)?;
            if let Some(acetal) = acetals.get_mut(index) {
                acetal.used += 1;
                if acetal.used >= limit {
                    acetals.remove(index);
                }
            }
        }
        Ok(())
    }
}

impl AcetalAtoms {
    /// The atom that a substituent binds to.
    fn place(&self, shop: &Workshop, locant: Option<&Locant>) -> Option<AtomId> {
        let mut free = self.atoms.into_iter();
        let mut free = || free.find(|atom| shop.atom(*atom).bonds().len() == 1);
        let [first, _] = self.atoms;
        match locant {
            None => free(),
            Some(locant) if locant.is_numeric() => {
                shop.leads_to(first, locant).then(free).flatten()
            }
            Some(locant) => {
                let mut atoms = self.atoms.into_iter();
                atoms.find(|atom| shop.has_locant(*atom, locant))
            }
        }
    }
}
