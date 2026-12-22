//! Metals with a halide or an oxide: covalent compounds or salts.

use super::adjustments::entry;
use super::grouping::{Entry, Found, Grouping};
use crate::fragment::elements::is_covalent;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupKind, Notation};
use crate::tree::part::Part;

impl Grouping<'_> {
    /// Whether the words of an addition compound are ions, which then stay apart.
    pub(super) fn is_salt(&self, words: &[Entry], found: Found) -> Result<bool, Refusal> {
        let metal_word = entry(words, found.first)?.node;
        let Some(atom) = self.only_atom(metal_word) else {
            return Ok(false);
        };
        let metal = self.element(atom)?;
        for place in 1..found.count {
            let word = entry(words, found.first + place)?.node;
            let group = self.functional_group(word)?;
            let other = self.element(group)?;
            if is_covalent(metal, other) {
                continue;
            }
            let is_exception = match (metal.symbol(), other.symbol()) {
                // Grignard compounds, whose magnesium has a substituent
                ("Mg", "F" | "Cl" | "Br" | "I") => self.tree.children(metal_word).len() > 1,
                ("Al", "Cl" | "Br" | "I" | "H" | "C") => true,
                ("Ti", "Cl" | "Br" | "I") | ("V", "Cl") | ("Zr" | "Hf", "Br") => {
                    self.valence(atom, group) == Some(4)
                }
                ("U", "F" | "Cl") | ("Np" | "Pu", "F") => self.valence(atom, group) == Some(6),
                _ => false,
            };
            if !is_exception || found.count != 2 {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The metal of an oxide that is a salt, and `None` for another oxide.
    pub(super) fn metal_of_salt(
        &self,
        words: &[Entry],
        found: Found,
    ) -> Result<Option<NodeId>, Refusal> {
        let Some(atom) = self.only_atom(entry(words, found.first)?.node) else {
            return Ok(None);
        };
        let metal = self.element(atom)?;
        let group = self.functional_group(entry(words, found.first + 1)?.node)?;
        let is_noble = matches!(metal.symbol(), "Ag" | "Au");
        let is_salt = is_noble || !is_covalent(metal, self.element(group)?);
        Ok(is_salt.then_some(atom))
    }

    /// Turns the word `oxide` or the like into an ion. `setOxideStructureAppropriately`
    pub(super) fn make_oxide_ion(
        &mut self,
        words: &mut [Entry],
        place: usize,
        metal: NodeId,
    ) -> Result<(), Refusal> {
        let group = self.term_to_group(words, place)?;
        let element = self.element(group)?;
        if !matches!(element.symbol(), "O" | "S" | "Se" | "Te") {
            return Err(unknown_atom());
        }
        let multiplier = self.tree.previous_sibling(group);
        let count = multiplier.and_then(|id| self.multiplier(id));
        let states = self.tree.part(metal).group();
        let states = states.and_then(|group| group.oxidation.as_ref());
        let is_low = states.is_none_or(|states| states.highest <= 2);
        let structure = match (multiplier, count) {
            // `barium dioxide` holds the ion of a peroxide.
            (Some(multiplier), Some(count @ 2..)) if is_low => {
                self.budget.spend(u64::from(count))?;
                self.tree.detach(multiplier);
                let middle = format!("[{element}]").repeat(usize::from(count) - 2);
                format!("[{element}-]{middle}[{element}-]")
            }
            _ => format!("[{element}-2]"),
        };
        if let Some(group) = self.tree.node_mut(group).part.group_mut() {
            group.structure = Notation::new(&structure);
        }
        Ok(())
    }

    /// The elementary atom of a word that has exactly one.
    fn only_atom(&self, word: NodeId) -> Option<NodeId> {
        let is_atom = |id: &NodeId| {
            let group = self.tree.part(*id).group();
            group.is_some_and(|group| group.kind == GroupKind::ElementaryAtom)
        };
        let mut atoms = self.tree.descendants(word).filter(is_atom);
        let atom = atoms.next()?;
        atoms.next().is_none().then_some(atom)
    }

    /// The first element in the structure of a group or a functional group.
    fn element(&self, id: NodeId) -> Result<Element, Refusal> {
        let part = self.tree.part(id);
        let structure = if let Part::FunctionalGroup(group) = part {
            Some(&group.structure)
        } else {
            part.group().map(|group| &group.structure)
        };
        let symbol = |structure: &Notation| {
            let text = structure.as_str();
            let start = text.find(|letter: char| letter.is_ascii_uppercase())?;
            let rest = text.get(start..)?;
            let is_long = rest.as_bytes().get(1).is_some_and(u8::is_ascii_lowercase);
            Element::from_symbol(rest.get(..if is_long { 2 } else { 1 })?)
        };
        structure.and_then(symbol).ok_or_else(unknown_atom)
    }

    fn multiplier(&self, id: NodeId) -> Option<u16> {
        if let Part::Multiplier(multiplier) = self.tree.part(id) {
            Some(multiplier.count)
        } else {
            None
        }
    }

    /// The number of halogens that the name counts, or else the oxidation state of the metal.
    /// `oxidationNumberOrMultiplierIs`
    fn valence(&self, metal: NodeId, group: NodeId) -> Option<u16> {
        let before = self.tree.previous_sibling(group);
        let count = before.and_then(|id| self.multiplier(id));
        count.or_else(|| {
            let after = self.tree.next_sibling(metal)?;
            if let Part::OxidationNumber(state) = self.tree.part(after) {
                Some(u16::from(*state))
            } else {
                None
            }
        })
    }
}

fn unknown_atom() -> Refusal {
    Refusal::Contradiction("the atom that a metal binds to is not clear".to_owned())
}

#[cfg(test)]
mod tests {
    use crate::tree::arena::Tree;
    use crate::tree::part::Part;
    use crate::tree::word_rules::WordRule;
    use crate::words::samples::{Tables, rules};

    #[test]
    fn a_halide_is_covalent_or_a_salt() {
        let tables = Tables::load();
        let covalent = [
            "carbon tetrachloride",
            "aluminium chloride",
            "titanium tetrachloride",
            "titanium(IV) chloride",
            "uranium hexafluoride",
            "methylmagnesium bromide",
        ];
        for name in covalent {
            let found = rules(&tables.trees(name)[0]);
            assert_eq!(found, [WordRule::AdditionCompound], "{name}");
        }
        for name in [
            "sodium chloride",
            "magnesium bromide",
            "titanium trichloride",
            "aluminium fluoride",
        ] {
            let found = rules(&tables.trees(name)[0]);
            assert_eq!(found, [WordRule::Simple; 2], "{name}");
        }
    }

    #[test]
    fn an_oxide_of_a_metal_is_an_ion() {
        let tables = Tables::load();
        for (name, expected) in [
            ("sodium oxide", "[O-2]"),
            ("silver sulfide", "[S-2]"),
            ("barium dioxide", "[O-][O-]"),
            ("potassium trisulfide", "[S-][S][S-]"),
            ("iron dioxide", "[O-2]"),
        ] {
            let tree = &tables.trees(name)[0];
            assert_eq!(rules(tree), [WordRule::Simple; 2], "{name}");
            let group = tree.groups(Tree::root()).last().unwrap();
            let Part::Group(group) = tree.part(group) else {
                panic!("no group");
            };
            assert_eq!(group.structure.as_str(), expected, "{name}");
        }
        let found = rules(&tables.trees("pyridine oxide")[0]);
        assert_eq!(found, [WordRule::Oxide]);
    }
}
