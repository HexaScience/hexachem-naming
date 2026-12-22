//! Which atoms carry the function of a group, and the changes to its oxygens.

use super::atoms::{AtomId, AtomMark, AtomRole, Place, Valence, WorkElement};
use super::elements::electronegativity;
use super::fragments::{FragmentId, FragmentKind, OpenEnd};
use super::valence::pairs;
use super::workshop::{Workshop, broken};
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::groups::GroupSubkind;

/// Whether a bond between two elements is likely to be covalent, by its place in the triangle of
/// van Arkel. `FragmentTools.isCovalent`
pub(crate) fn is_covalent(one: Element, other: Element) -> bool {
    let values = [one, other].map(|element| electronegativity(element).map(i32::from));
    let [Some(one), Some(other)] = values else {
        return false;
    };
    // The values are hundredths. Below a mean of 1.6 the bond is metallic, and it is covalent when
    // the difference is less than 1.76 times the mean, less 3.03.
    let sum = one + other;
    sum >= 320 && 100 * (one - other).abs() < 88 * sum - 30_300
}

impl Workshop {
    /// Whether an atom belongs to the function of its group: it came with a suffix, it is the
    /// carbon of an aldehyde, an acid oxygen or a hydroxy group. A substituent without a position
    /// goes somewhere else.
    ///
    /// The ends of a chain such as disulfane are no hydroxy groups. `isCharacteristicAtom`
    pub(crate) fn is_characteristic(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        let kind = self.fragment(atom.fragment()).kind;
        let is_chain = matches!(kind, FragmentKind::Group(_, GroupSubkind::HeteroStem));
        atom.role == AtomRole::Suffix
            || atom.element.is_chalcogen() && !is_chain && self.is_single_end(id)
            || self.is_acid_or_aldehyde(id)
    }

    /// `isFunctionalAtomOrAldehyde`
    pub(crate) fn is_acid_or_aldehyde(&self, atom: AtomId) -> bool {
        self.atom(atom).has(AtomMark::Aldehyde) || self.is_acid_site(atom)
    }

    /// `isFunctionalAtom`
    pub(crate) fn is_acid_site(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        atom.element.is_chalcogen() && self.fragment(atom.fragment()).acid_sites.contains(&id)
    }

    /// Whether an atom has one single bond, no open end and no charge.
    fn is_single_end(&self, atom: AtomId) -> bool {
        self.bond_sum(atom) == 1 && self.open_order(atom) == 0 && self.atom(atom).charge == 0
    }

    /// The atoms of an element that end a branch with a single bond, as the oxygen of a hydroxy
    /// group. `findHydroxyLikeTerminalAtoms`
    pub(crate) fn single_ends(&self, atoms: &[AtomId], element: Element) -> Vec<AtomId> {
        let wanted =
            |atom: &AtomId| self.atom(*atom).element == element && self.is_single_end(*atom);
        atoms.iter().copied().filter(wanted).collect()
    }

    /// The oxygens of the hydroxy groups on carbon, without those of acids and oximes.
    /// `findHydroxyGroups`
    pub(crate) fn hydroxy_groups(&self, fragment: FragmentId) -> Vec<AtomId> {
        let oxygens = self.single_ends(self.fragment(fragment).atoms(), Element::OXYGEN);
        let on_alcohol = |oxygen: &AtomId| {
            let Some(carbon) = self.neighbours(*oxygen).next() else {
                return false;
            };
            self.atom(carbon).element == Element::CARBON && !self.has_carbonyl(carbon)
        };
        oxygens.into_iter().filter(on_alcohol).collect()
    }

    fn has_carbonyl(&self, carbon: AtomId) -> bool {
        let bonds = self.atom(carbon).bonds().iter();
        bonds.map(|bond| self.bond(*bond)).any(|bond| {
            let other = self.atom(bond.other_end(carbon)).element;
            bond.order == BondOrder::Double && other == Element::OXYGEN
        })
    }

    /// Whether an atom with three neighbours is flat, or a nitrogen or phosphorus with three
    /// groups: `>C=`, `>N-` or `>N+=`. An atom with a written hydrogen does not count. `isArylD3`
    pub(crate) fn has_three_groups(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        let is = |elements: [Element; 2]| elements.iter().any(|element| atom.element == *element);
        let bonds = match atom.charge {
            0 if is([Element::CARBON, Element::SILICON]) => 4,
            0 if is([Element::NITROGEN, Element::PHOSPHORUS]) => 3,
            1 if is([Element::NITROGEN, Element::PHOSPHORUS]) => 4,
            _ => return false,
        };
        let mut neighbours = self.neighbours(id);
        atom.bonds().len() == 3
            && self.bond_sum(id) == bonds
            && !neighbours.any(|other| self.atom(other).element == Element::HYDROGEN)
    }

    /// Whether the atoms of a ring look the same, as those of benzene.
    /// `allAtomsInRingAreIdentical`
    pub(crate) fn atoms_look_alike(&self, ring: FragmentId) -> bool {
        let look = |id: AtomId| {
            let atom = self.atom(id);
            (atom.element, self.bond_sum(id), atom.conjugation)
        };
        let mut looks = self.fragment(ring).atoms().iter().map(|atom| look(*atom));
        let first = looks.next();
        looks.all(|other| Some(other) == first)
    }

    /// Removes an atom at the end of a branch. In the configuration of its neighbour a hydrogen
    /// takes its place. `removeTerminalAtom`
    pub(crate) fn remove_end(&mut self, atom: AtomId) {
        let neighbour = self.neighbours(atom).next();
        if let Some(neighbour) = neighbour
            && let Some(configuration) = &mut self.atom_mut(neighbour).configuration
        {
            for place in &mut configuration.neighbours {
                if *place == Place::Atom(atom) {
                    *place = Place::DeoxyHydrogen;
                }
            }
        }
        self.remove_atom(atom);
    }

    /// Removes an oxygen that only this atom holds, with this order of the bond. The oxygen of
    /// `[N+][O-]` counts as a double one. `removeTerminalOxygen`
    pub(crate) fn remove_oxygen(&mut self, from: AtomId, order: BondOrder) -> Result<(), Refusal> {
        let bonds = self.atom(from).bonds().iter().map(|bond| self.bond(*bond));
        let is_ylide = self.atom(from).charge == 1 && self.atom(from).element == Element::NITROGEN;
        let found = bonds.into_iter().find_map(|bond| {
            let id = bond.other_end(from);
            let oxygen = self.atom(id);
            if oxygen.element != Element::OXYGEN || oxygen.bonds().len() != 1 {
                return None;
            }
            let plain = bond.order == order && oxygen.charge == 0;
            let ylide = is_ylide
                && oxygen.charge == -1
                && bond.order == BondOrder::Single
                && order == BondOrder::Double;
            (plain || ylide).then_some((id, ylide))
        });
        let Some((oxygen, ylide)) = found else {
            let kind = if order == BondOrder::Single {
                "hydroxy group"
            } else {
                "double bonded oxygen"
            };
            return Err(broken(&format!(
                "a suffix needs a {kind} that is not there"
            )));
        };
        self.remove_end(oxygen);
        let atom = self.atom_mut(from);
        if ylide {
            atom.neutralise();
            return Ok(());
        }
        // The atom of a phosphine oxide has two bonds less without the oxygen.
        let less = u8::try_from(pairs(order)).unwrap_or(0);
        atom.valence = match atom.valence {
            Valence::Usual => Valence::Usual,
            Valence::AtLeast(valence) => Valence::AtLeast(valence.saturating_sub(less)),
            Valence::Exactly(valence) => Valence::Exactly(valence.saturating_sub(less)),
        };
        Ok(())
    }

    /// Makes several open ends with a single bond of one with a double or triple bond. The new
    /// ones stand at the end of the list. `splitOutAtomIntoValency1OutAtoms`
    pub(crate) fn split_open_end(&mut self, fragment: FragmentId, place: usize) {
        let ends = &mut self.fragment_mut(fragment).open_ends;
        let Some(end) = ends.get_mut(place) else {
            return;
        };
        let more = pairs(end.order) - 1;
        end.order = BondOrder::Single;
        let new = OpenEnd::new(end.atom, BondOrder::Single, end.origin);
        ends.extend((0..more).map(|_| new.clone()));
    }

    /// The carbon of the group, counted from its end, that can take one more bond.
    /// `lastNonSuffixCarbonWithSufficientValency`
    pub(crate) fn last_free_carbon(&self, fragment: FragmentId) -> Option<AtomId> {
        let mut atoms = self.fragment(fragment).atoms().iter().rev().copied();
        atoms.find(|id| {
            let atom = self.atom(*id);
            atom.role != AtomRole::Suffix
                && atom.element == WorkElement::Known(Element::CARBON)
                && self.has_room_for(*id, BondOrder::Single)
        })
    }

    /// Adds primes to every label of a fragment. `relabelLocants`
    pub(crate) fn add_primes(&mut self, fragment: FragmentId, primes: usize) {
        if primes == 0 {
            return;
        }
        for atom in self.fragment(fragment).atoms().to_vec() {
            let labels = self.atom(atom).locants().to_vec();
            self.remove_locants(atom, |_| true);
            for label in labels {
                self.add_locant(atom, label.with_primes(label.primes() + primes));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::locant;
    use super::super::symmetry::drawings::draw;
    use super::*;
    use crate::fragment::atoms::Configuration;
    use crate::fragment::fragments::EndOrigin;
    use crate::molecule::{StereoGroup, Turn};

    fn characteristic(shop: &Workshop, atoms: &[AtomId]) -> Vec<bool> {
        let atoms = atoms.iter();
        atoms.map(|atom| shop.is_characteristic(*atom)).collect()
    }

    /// The four cases `testIsCharacteristicAtom...` of
    /// `FragmentTest`
    #[test]
    fn the_atoms_of_a_function_are_characteristic() {
        let mut shop = Workshop::default();
        let amine = draw(&mut shop, "CCN");
        shop.make_suffix(&amine[2..]);
        assert_eq!(characteristic(&shop, &amine), [false, false, true]);

        let aldehyde = draw(&mut shop, "CC=O");
        shop.make_suffix(&aldehyde[2..]);
        shop.atom_mut(aldehyde[1]).marks.push(AtomMark::Aldehyde);
        assert_eq!(characteristic(&shop, &aldehyde), [false, true, true]);

        let acid = draw(&mut shop, "CC(=O)[O-]");
        let fragment = shop.atom(acid[0]).fragment();
        shop.fragment_mut(fragment).acid_sites.push(acid[3]);
        assert_eq!(characteristic(&shop, &acid), [false, false, false, true]);

        let phenol = draw(&mut shop, "OC1=CC=CC=C1");
        assert_eq!(
            shop.hydroxy_groups(shop.atom(phenol[0]).fragment()),
            [phenol[0]]
        );
        let expected: Vec<_> = (0..7).map(|place| place == 0).collect();
        assert_eq!(characteristic(&shop, &phenol), expected);
    }

    #[test]
    fn the_oxygen_of_an_acid_or_an_oxime_is_no_hydroxy_group() {
        let mut shop = Workshop::default();
        for text in ["CC(=O)O", "CC=NO", "COC"] {
            let atoms = draw(&mut shop, text);
            let fragment = shop.atom(atoms[0]).fragment();
            assert_eq!(shop.hydroxy_groups(fragment), [], "{text}");
        }
    }

    #[test]
    fn metals_form_ionic_bonds() {
        assert!(is_covalent(Element::CARBON, Element::HYDROGEN));
        assert!(is_covalent(Element::SILICON, Element::CHLORINE));
        let element = |symbol| Element::from_symbol(symbol).unwrap();
        assert!(!is_covalent(element("Na"), Element::CHLORINE));
        assert!(!is_covalent(element("Na"), element("Mg")));
        assert!(!is_covalent(element("He"), Element::CARBON));
    }

    #[test]
    fn a_removed_oxygen_leaves_a_hydrogen_in_the_configuration() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CC(N)O");
        let places = [
            Place::Atom(atoms[0]),
            Place::Atom(atoms[2]),
            Place::Atom(atoms[3]),
            Place::Hydrogen,
        ];
        shop.atom_mut(atoms[1]).configuration = Some(Configuration {
            neighbours: places,
            turn: Turn::Clockwise,
            group: StereoGroup::Absolute,
        });
        let double = shop.remove_oxygen(atoms[1], BondOrder::Double);
        double.unwrap_err();
        shop.remove_oxygen(atoms[1], BondOrder::Single).unwrap();
        assert!(!shop.holds(atoms[3]));
        let configuration = shop.atom(atoms[1]).configuration.unwrap();
        assert_eq!(configuration.neighbours[2], Place::DeoxyHydrogen);
    }

    #[test]
    fn the_charged_oxygen_of_a_nitro_group_counts_as_double() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "C[N+]([O-])C");
        shop.remove_oxygen(atoms[1], BondOrder::Double).unwrap();
        assert!(!shop.holds(atoms[2]));
        assert_eq!(shop.atom(atoms[1]).charge, 0);
    }

    #[test]
    fn a_phosphorus_without_its_oxygen_has_two_bonds_less() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "P=O");
        shop.atom_mut(atoms[0]).valence = Valence::AtLeast(5);
        shop.remove_oxygen(atoms[0], BondOrder::Double).unwrap();
        assert_eq!(shop.atom(atoms[0]).valence, Valence::AtLeast(3));
    }

    #[test]
    fn an_open_double_end_becomes_two_single_ones() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CC");
        shop.open(atoms[0], BondOrder::Triple, EndOrigin::Named);
        shop.open(atoms[1], BondOrder::Single, EndOrigin::Named);
        let fragment = shop.atom(atoms[0]).fragment();
        shop.split_open_end(fragment, 0);
        let ends = &shop.fragment(fragment).open_ends;
        assert!(ends.iter().all(|end| end.order == BondOrder::Single));
        let places: Vec<_> = ends.iter().map(|end| end.atom).collect();
        assert_eq!(places, [atoms[0], atoms[1], atoms[0], atoms[0]]);
    }

    #[test]
    fn primes_are_added_to_every_label() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CN");
        shop.add_locant(atoms[0], locant("1'"));
        shop.add_locant(atoms[1], locant("N"));
        let fragment = shop.atom(atoms[0]).fragment();
        shop.add_primes(fragment, 2);
        assert_eq!(shop.atom_at(fragment, &locant("1'''")), Some(atoms[0]));
        assert_eq!(shop.atom_at(fragment, &locant("N''")), Some(atoms[1]));
        assert_eq!(shop.atom_at(fragment, &locant("N")), None);
    }

    #[test]
    fn flat_atoms_have_three_groups() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CC(=O)N(C)C");
        let found = atoms.iter().map(|atom| shop.has_three_groups(*atom));
        assert_eq!(
            found.collect::<Vec<_>>(),
            [false, true, false, true, false, false]
        );
    }
}
