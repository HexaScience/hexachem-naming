//! Labels, and the atoms that they name.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use super::atoms::{AtomId, AtomRole};
use super::fragments::FragmentId;
use super::workshop::{Workshop, broken};
use crate::locant::{ElementBeside, Locant};
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::groups::AtomRank;

impl Workshop {
    /// Gives an atom one more label. In its fragment the label now means this atom.
    pub(crate) fn add_locant(&mut self, atom: AtomId, locant: Locant) {
        let fragment = self.atom(atom).fragment;
        let positions = &mut self.fragment_mut(fragment).positions;
        positions.insert(locant.clone(), atom);
        self.atom_mut(atom).locants.push(locant);
    }

    /// Takes away the labels that `unwanted` accepts. In the fragment they mean no atom any more,
    /// even when another atom has the same label, as in OPSIN.
    ///
    /// Two choices have names: [`Locant::is_element`], and its opposite for a group whose numbers
    /// must no longer be found.
    pub(crate) fn remove_locants(&mut self, atom: AtomId, unwanted: impl Fn(&Locant) -> bool) {
        let old = self.atom_mut(atom);
        let fragment = old.fragment;
        let gone: Vec<_> = old
            .locants
            .extract_if(.., |locant| unwanted(locant))
            .collect();
        let positions = &mut self.fragment_mut(fragment).positions;
        for locant in &gone {
            positions.remove(locant);
        }
    }

    /// Takes away all labels and gives this one.
    pub(crate) fn set_locant(&mut self, atom: AtomId, locant: Locant) {
        self.remove_locants(atom, |_| true);
        self.add_locant(atom, locant);
    }

    /// Finds the atom with a label. `N5` is also the nitrogen beside the atom `5`.
    /// `Fragment.getAtomByLocant`
    pub(crate) fn atom_at(&self, fragment: FragmentId, locant: &Locant) -> Option<AtomId> {
        let positions = &self.fragment(fragment).positions;
        if let Some(atom) = positions.get(locant) {
            return Some(*atom);
        }
        let label = locant.element_beside()?;
        let backbone = *positions.get(&label.neighbour)?;
        self.element_beside(backbone, &label)
    }

    /// Finds an atom by its place in the SMILES text of its fragment. It works as long as the
    /// first atom is still there.
    ///
    /// Atoms are numbered when they are made, so the place is counted from the number of the first
    /// atom and not in the list, from which atoms may have been removed.
    pub(crate) fn atom_of_rank(&self, fragment: FragmentId, rank: AtomRank) -> Option<AtomId> {
        let atoms = &self.fragment(fragment).atoms;
        let atom = AtomId(atoms.first()?.0.checked_add(rank.offset())?);
        atoms.contains(&atom).then_some(atom)
    }

    /// Whether a label fits an atom, also in the form `N5` for a nitrogen that leads to the atom
    /// `5`. `Atom.hasLocant`
    pub(crate) fn has_locant(&self, atom: AtomId, locant: &Locant) -> bool {
        let locants = &self.atom(atom).locants;
        if locants.contains(locant) {
            return true;
        }
        let Some(label) = locant.element_beside() else {
            return false;
        };
        let exact = Locant::from_element(label.element, label.primes);
        self.atom(atom).element == label.element
            && (label.primes == 0 || locants.contains(&exact))
            && self.leads_to(atom, &label.neighbour)
    }

    /// The number of atoms in the chain 1, 2, 3 and so on. `Fragment.getChainLength`
    pub(crate) fn chain_length(&self, fragment: FragmentId) -> usize {
        let numbers = (1_usize..).map(|number| Locant::from_normal(&number.to_string()));
        let mut previous = None;
        let atoms = numbers.map_while(|locant| {
            let atom = self.atom_at(fragment, &locant)?;
            let joined = previous.is_none_or(|last| self.bond_between(last, atom).is_some());
            previous = Some(atom);
            joined.then_some(atom)
        });
        atoms.count()
    }

    /// Gives the atoms of a fragment a new order. `atoms` has to hold each of them once.
    pub(crate) fn reorder(
        &mut self,
        fragment: FragmentId,
        atoms: &[AtomId],
    ) -> Result<(), Refusal> {
        let old = &self.fragment(fragment).atoms;
        let same = old.len() == atoms.len()
            && old.iter().collect::<BTreeSet<_>>() == atoms.iter().collect();
        if !same {
            return Err(broken("the new order of a fragment has other atoms"));
        }
        self.fragment_mut(fragment).atoms = atoms.to_vec();
        Ok(())
    }

    /// Sorts the atoms by their numbers, with the atoms of suffixes at the end.
    ///
    /// The first label of an atom counts. Atoms whose first label is no number keep their places
    /// among the others: they are left out of the comparison. `FragmentTools.SortByLocants`
    pub(crate) fn sort_by_locant(&mut self, fragment: FragmentId) {
        let atoms = &self.fragment(fragment).atoms;
        let is_suffix = |atom: &AtomId| self.atom(*atom).role == AtomRole::Suffix;
        let (suffixes, main): (Vec<_>, Vec<_>) = atoms.iter().copied().partition(is_suffix);
        let sorted = [main, suffixes]
            .map(|part| self.sorted_numbers(part))
            .concat();
        self.fragment_mut(fragment).atoms = sorted;
    }

    /// Writes the labels of new atoms into the list of their fragment.
    pub(super) fn index_locants(&mut self, fragment: FragmentId, atoms: &[AtomId]) {
        for atom in atoms {
            for locant in self.atom(*atom).locants.clone() {
                self.fragment_mut(fragment).positions.insert(locant, *atom);
            }
        }
    }

    fn sorted_numbers(&self, mut atoms: Vec<AtomId>) -> Vec<AtomId> {
        let place = |atom: AtomId| self.atom(atom).locants.first()?.ring_place();
        let numbered = atoms.iter().enumerate();
        let numbered = numbered.filter_map(|(slot, atom)| Some((slot, place(*atom)?, *atom)));
        let slots: Vec<_> = numbered.collect();
        let mut sorted = slots.clone();
        sorted.sort_by_key(|(_, place, _)| *place);
        for ((slot, ..), (.., atom)) in slots.iter().zip(sorted) {
            if let Some(target) = atoms.get_mut(*slot) {
                *target = atom;
            }
        }
        atoms
    }

    /// Whether the atom with a label is reached without passing another labelled atom of a group.
    /// `OpsinTools.depthFirstSearchForNonSuffixAtomWithLocant`
    pub(crate) fn leads_to(&self, start: AtomId, locant: &Locant) -> bool {
        let mut seen = BTreeSet::from([start]);
        let mut waiting = vec![start];
        while let Some(atom) = waiting.pop() {
            for neighbour in self.neighbours(atom) {
                if !seen.insert(neighbour) {
                    continue;
                }
                let data = self.atom(neighbour);
                let mut positions = data.locants.iter().filter(|label| !label.is_element());
                if data.role == AtomRole::Suffix || positions.clone().next().is_none() {
                    waiting.push(neighbour);
                } else if positions.any(|label| label == locant) {
                    return true;
                }
            }
        }
        false
    }

    /// Finds `N5` from the atom `5`. The atoms beside the numbered chain are counted for each
    /// element in the order in which they would get the labels `N`, `N'` and so on.
    /// `FragmentTools.getAtomByAminoAcidStyleLocant`
    fn element_beside(&self, backbone: AtomId, label: &ElementBeside) -> Option<AtomId> {
        let mut seen: BTreeSet<_> = self.neighbours_inside(backbone).collect();
        let mut waiting = VecDeque::from(self.side_atoms(backbone, &BTreeSet::new()));
        let mut counts: BTreeMap<Option<Element>, usize> = BTreeMap::new();
        // The labels of a hydrazone skip the nitrogen that binds to carbon, against the rules for
        // the other groups. The atom after that nitrogen takes its label.
        let mut after_hydrazone = false;
        while let Some(atom) = waiting.pop_front() {
            seen.insert(atom);
            let element = self.atom(atom).element.known();
            let count = counts.entry(element).or_default();
            let primes = *count;
            *count += 1;
            let fits = element == Some(label.element);
            if after_hydrazone && fits && label.primes + 1 == primes {
                return Some(atom);
            }
            let next = self.side_atoms(atom, &seen);
            after_hydrazone = self.starts_hydrazone(atom, &next);
            if !after_hydrazone && fits && label.primes == primes {
                return Some(atom);
            }
            for neighbour in next.into_iter().rev() {
                waiting.push_front(neighbour);
            }
        }
        let is_backbone = label.primes == 0 && self.atom(backbone).element == label.element;
        is_backbone.then_some(backbone)
    }

    /// The neighbours in the fragment that are not numbered, the preferred ones first: the lower
    /// order of the bond, then the higher order of the open ends, then more hydrogen.
    fn side_atoms(&self, atom: AtomId, seen: &BTreeSet<AtomId>) -> Vec<AtomId> {
        let numbered = |id: AtomId| {
            let data = self.atom(id);
            data.role != AtomRole::Suffix && data.locants.iter().any(Locant::is_numeric)
        };
        let fragment = self.atom(atom).fragment;
        let mut found = Vec::new();
        for bond in &self.atom(atom).bonds {
            let bond = self.bond(*bond);
            let other = bond.other_end(atom);
            let inside = self.atom(other).fragment == fragment;
            if inside && !seen.contains(&other) && !numbered(other) {
                found.push((bond.order, other));
            }
        }
        self.sort_by_preference(&mut found);
        let mut atoms: Vec<_> = found.into_iter().map(|(_, other)| other).collect();
        // The labels `N` and `N'` were given before the substituents came. A substituent takes a
        // hydrogen away, and that would exchange the two.
        let labels = atoms.iter().map(|atom| self.element_primes(*atom));
        if let Some(primes) = labels.collect::<Option<Vec<_>>>() {
            let mut labelled: Vec<_> = primes.into_iter().zip(atoms).collect();
            labelled.sort_by_key(|(primes, _)| *primes);
            atoms = labelled.into_iter().map(|(_, atom)| atom).collect();
        }
        atoms
    }

    /// The primes of the label `N`, `N'` and so on of an atom.
    fn element_primes(&self, atom: AtomId) -> Option<usize> {
        let mut labels = self.atom(atom).locants.iter();
        labels.find(|label| label.is_element()).map(Locant::primes)
    }

    /// Sorts atoms, each with the order of the bond that leads to it, in the order in which they
    /// get the labels `N`, `N'` and so on. `FragmentTools.SortAtomsForElementSymbols`
    pub(super) fn sort_by_preference(&self, found: &mut [(BondOrder, AtomId)]) {
        found.sort_by_key(|(order, other)| {
            let open = Reverse(self.open_order(*other));
            let hydrogens = Reverse(self.substitutable_hydrogens(*other));
            (super::valence::pairs(*order), open, hydrogens)
        });
    }

    fn starts_hydrazone(&self, atom: AtomId, next: &[AtomId]) -> bool {
        let data = self.atom(atom);
        data.element == Element::NITROGEN
            && data.charge == 0
            && self.bond_sum(atom) == 3
            && matches!(next, [only] if self.atom(*only).element == Element::NITROGEN)
    }
}

#[cfg(test)]
mod tests {
    use super::super::fragments::EndOrigin;
    use super::super::samples::locant;
    use super::*;

    /// `FragmentTest.testGetIDFromLocant` and `testGetAtomByLocant`
    #[test]
    fn a_label_names_its_atom() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C", &[]);
        let [first, second] = [drawing.atoms[0], drawing.atoms[1]];
        shop.add_locant(first, locant("a"));
        shop.add_locant(second, locant("silly"));
        let at = |label| shop.atom_at(drawing.id, &locant(label));
        assert_eq!(at("a"), Some(first));
        assert_eq!(at("silly"), Some(second));
        assert_eq!(at("42"), None);
    }

    /// `AtomTest.testAddLocantHasLocant`
    #[test]
    fn an_atom_knows_its_labels() {
        let mut shop = Workshop::default();
        let atom = shop.draw("C", &[]).atoms[0];
        shop.add_locant(atom, locant("1"));
        assert!(shop.has_locant(atom, &locant("1")));
        assert!(!shop.has_locant(atom, &locant("C")));
        shop.add_locant(atom, locant("C"));
        assert!(shop.has_locant(atom, &locant("C")));
        shop.remove_locants(atom, Locant::is_element);
        assert_eq!(shop.atom(atom).locants(), [locant("1")]);
        shop.set_locant(atom, locant("2"));
        assert_eq!(shop.atom(atom).locants(), [locant("2")]);
    }

    #[test]
    fn the_last_atom_with_a_label_has_it() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C", &[]);
        let two = locant("2");
        for atom in &drawing.atoms {
            shop.add_locant(*atom, two.clone());
        }
        let last = drawing.atoms[1];
        assert_eq!(shop.atom_at(drawing.id, &two), Some(last));
        shop.remove_locants(last, |_| true);
        assert_eq!(shop.atom_at(drawing.id, &two), None);
    }

    /// `FragmentTest.testGetChainLength`
    #[test]
    fn a_chain_ends_where_the_numbers_are_not_joined() {
        let mut shop = Workshop::default();
        let butane = shop.draw("C C C C", &[(0, 1), (1, 2), (1, 3)]);
        assert_eq!(shop.chain_length(butane.id), 0);
        for (atom, number) in butane.atoms.iter().zip(["1", "2", "3", "4"]) {
            shop.add_locant(*atom, locant(number));
        }
        assert_eq!(shop.chain_length(butane.id), 3);
        let [_, second, third, fourth] = butane.atoms[..] else {
            panic!("four atoms");
        };
        let branch = shop.bond_between(second, fourth).unwrap();
        shop.remove_bond(branch);
        shop.add_bond(third, fourth, BondOrder::Single).unwrap();
        assert_eq!(shop.chain_length(butane.id), 4);
    }

    #[test]
    fn a_rank_counts_from_the_first_atom_that_was_made() {
        let mut shop = Workshop::default();
        shop.chain(2, &[]);
        let drawing = shop.chain(3, &[]);
        let of =
            |shop: &Workshop, rank| shop.atom_of_rank(drawing.id, AtomRank::new(rank).unwrap());
        assert_eq!(of(&shop, 1), Some(drawing.atoms[0]));
        shop.remove_atom(drawing.atoms[1]);
        assert_eq!(of(&shop, 2), None);
        assert_eq!(of(&shop, 3), Some(drawing.atoms[2]));
        assert_eq!(of(&shop, 4), None);
    }

    /// `FragmentTools.SortByLocants`
    #[test]
    fn atoms_are_sorted_by_number_with_suffixes_last() {
        let mut shop = Workshop::default();
        let drawing = shop.chain(7, &[]);
        let labels = ["1", "10", "", "4a", "4", "1'", "2"];
        for (atom, label) in drawing.atoms.iter().zip(labels) {
            if !label.is_empty() {
                shop.add_locant(*atom, locant(label));
            }
        }
        shop.make_suffix(&drawing.atoms[..1]);
        shop.sort_by_locant(drawing.id);
        let order = drawing.numbers(shop.fragment(drawing.id).atoms());
        // The atom without a label stays the second.
        assert_eq!(order, [6, 2, 4, 3, 1, 5, 0]);
    }

    #[test]
    fn a_new_order_has_the_same_atoms() {
        let mut shop = Workshop::default();
        let drawing = shop.chain(3, &[]);
        let [a, b, c] = drawing.atoms[..] else {
            panic!("three atoms");
        };
        shop.reorder(drawing.id, &[c, a, b]).unwrap();
        assert_eq!(shop.fragment(drawing.id).first_atom(), Some(c));
        shop.reorder(drawing.id, &[c, a]).unwrap_err();
        shop.reorder(drawing.id, &[c, a, a]).unwrap_err();
    }

    /// Two amides on a chain, as in glutamine: `N2` and `N5` are beside different numbers.
    #[test]
    fn an_element_is_found_beside_a_number() {
        let mut shop = Workshop::default();
        // C1(=O)N, C2-N, C3
        let bonds = [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5)];
        let drawing = shop.draw("C O N C N C", &bonds);
        let [
            first,
            oxygen,
            first_nitrogen,
            second,
            second_nitrogen,
            third,
        ] = drawing.atoms[..]
        else {
            panic!("six atoms");
        };
        shop.set_order(first, oxygen, BondOrder::Double);
        for (atom, number) in [(first, "1"), (second, "2"), (third, "3")] {
            shop.add_locant(atom, locant(number));
        }
        let at = |label| shop.atom_at(drawing.id, &locant(label));
        assert_eq!(at("N1"), Some(first_nitrogen));
        assert_eq!(at("N2"), Some(second_nitrogen));
        assert_eq!(at("O1"), Some(oxygen));
        assert_eq!(at("N3"), None);
        assert_eq!(at("N'1"), None);
        assert_eq!(at("C2"), Some(second));
        assert!(shop.has_locant(second_nitrogen, &locant("N2")));
        assert!(!shop.has_locant(second_nitrogen, &locant("N1")));
        assert!(!shop.has_locant(second_nitrogen, &locant("N'2")));
        assert!(!shop.has_locant(second_nitrogen, &locant("O2")));
    }

    /// The atom with the lower bond order comes first, then the one with an open end.
    #[test]
    fn elements_beside_a_number_are_counted_in_order() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C N N N", &[(0, 1), (0, 2), (0, 3)]);
        let [carbon, double, single, open] = drawing.atoms[..] else {
            panic!("four atoms");
        };
        shop.set_order(carbon, double, BondOrder::Double);
        shop.add_locant(carbon, locant("5"));
        shop.open(open, BondOrder::Single, EndOrigin::Named);
        let at = |label| shop.atom_at(drawing.id, &locant(label));
        assert_eq!(at("N5"), Some(open));
        assert_eq!(at("N'5"), Some(single));
        assert_eq!(at("N''5"), Some(double));
    }

    /// The exception of `FragmentTools.getAtomByAminoAcidStyleLocant` for `C=N-N`.
    #[test]
    fn the_first_nitrogen_of_a_hydrazone_is_skipped() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C N N", &[(0, 1), (1, 2)]);
        let [carbon, inner, outer] = drawing.atoms[..] else {
            panic!("three atoms");
        };
        shop.set_order(carbon, inner, BondOrder::Double);
        shop.add_locant(carbon, locant("2"));
        let at = |label| shop.atom_at(drawing.id, &locant(label));
        assert_eq!(at("N2"), Some(outer));
        assert_eq!(at("N'2"), Some(outer));
    }
}
