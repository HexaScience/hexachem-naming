//! Ways to put one atom in the place of another.

use super::atoms::{AtomId, Place, WorkAtom, WorkElement};
use super::workshop::{Workshop, broken};
use crate::locant::Locant;
use crate::reading::Refusal;

/// What an atom becomes: the element and the charge of a replacement such as `aza` or `azonia`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Replacement {
    pub(crate) element: WorkElement,
    pub(crate) charge: i8,
    pub(crate) protons: i8,
}

/// Whether a replaced atom is labelled with its new element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ElementLabel {
    None,
    /// `N`, or the first of `N'`, `N''` and so on that the fragment does not have.
    Next,
}

impl From<&WorkAtom> for Replacement {
    fn from(atom: &WorkAtom) -> Self {
        Self {
            element: atom.element,
            charge: atom.charge,
            protons: atom.protons,
        }
    }
}

impl Workshop {
    /// Changes the element of an atom that keeps its place, its bonds and its number.
    ///
    /// Refused when the atom and the replacement have different charges.
    /// `FragmentManager.replaceAtomWithAtom`
    pub(crate) fn change_element(
        &mut self,
        id: AtomId,
        new: Replacement,
        label: ElementLabel,
    ) -> Result<(), Refusal> {
        let atom = self.atom_mut(id);
        if new.charge != 0 {
            if atom.charge == 0 {
                atom.add_charge(new.charge, new.protons);
            } else if atom.charge == new.charge {
                atom.protons = new.protons;
            } else {
                return Err(broken("an atom and its replacement have different charges"));
            }
        }
        atom.element = new.element;
        self.remove_locants(id, Locant::is_element);
        if let (ElementLabel::Next, Some(element)) = (label, new.element.known()) {
            let fragment = self.atom(id).fragment;
            let mut free = (0..).map(|primes| Locant::from_element(element, primes));
            if let Some(free) = free.find(|label| self.atom_at(fragment, label).is_none()) {
                self.add_locant(id, free);
            }
        }
        Ok(())
    }

    /// Gives the bonds and the numbers of `old` to `new`, and removes `old`. The bonds that `new`
    /// has stay. Each configuration that names `old` now names `new`.
    ///
    /// OPSIN forgets the configuration of a double bond of `old`, and leaves the removed atom in
    /// that of a double bond beside it. `replaceAtomWithAnotherAtomPreservingConnectivity`
    pub(crate) fn take_place_of(&mut self, new: AtomId, old: AtomId) -> Result<(), Refusal> {
        self.remove_locants(old, Locant::is_element);
        let numbers = self.atom(old).locants.clone();
        self.remove_locants(old, |_| true);
        for number in numbers {
            self.add_locant(new, number);
        }
        // What the name says about the hydrogens of a ring atom stays true for its place.
        let marks = self.atom(old).marks.iter().copied();
        let marks: Vec<_> = marks.filter(|mark| mark.is_about_hydrogens()).collect();
        self.atom_mut(new).marks.extend(marks);
        self.rename_in_configurations(old, new);
        for bond in self.atom(old).bonds.clone() {
            let data = *self.bond(bond);
            let made = self.add_bond(new, data.other_end(old), data.order)?;
            self.bond_mut(made).configuration = data.configuration;
        }
        self.remove_atom(old);
        Ok(())
    }

    /// Writes `new` for `old` in every configuration near `old`. One can name it when it belongs to
    /// a neighbour, to a bond of `old` or to a bond of a neighbour.
    fn rename_in_configurations(&mut self, old: AtomId, new: AtomId) {
        let neighbours: Vec<_> = self.neighbours(old).collect();
        for neighbour in neighbours {
            self.rename_beside(neighbour, old, new);
        }
    }

    /// The same for the configuration of one atom and those of its bonds.
    pub(crate) fn rename_beside(&mut self, neighbour: AtomId, old: AtomId, new: AtomId) {
        if let Some(centre) = &mut self.atom_mut(neighbour).configuration {
            for place in &mut centre.neighbours {
                if *place == Place::Atom(old) {
                    *place = Place::Atom(new);
                }
            }
        }
        for bond in self.atom(neighbour).bonds.clone() {
            if let Some(sides) = &mut self.bond_mut(bond).configuration {
                for atom in &mut sides.path {
                    if *atom == old {
                        *atom = new;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::atoms::{Configuration, DoubleBondSides};
    use super::super::samples::locant;
    use super::*;
    use crate::molecule::{BondOrder, Element, Side, StereoGroup, Turn};

    const AZONIA: Replacement = Replacement {
        element: WorkElement::Known(Element::NITROGEN),
        charge: 1,
        protons: 1,
    };

    #[test]
    fn a_new_element_takes_the_next_label() {
        let mut shop = Workshop::default();
        let ring = shop.chain(3, &[(0, 2)]);
        let neutral = Replacement {
            charge: 0,
            protons: 0,
            ..AZONIA
        };
        shop.add_locant(ring.atoms[1], locant("C"));
        shop.add_locant(ring.atoms[1], locant("2"));
        for atom in &ring.atoms[..2] {
            shop.change_element(*atom, neutral, ElementLabel::Next)
                .unwrap();
        }
        let labels = [locant("2"), locant("N'")];
        assert_eq!(shop.atom(ring.atoms[1]).locants(), labels);
        assert_eq!(shop.atom_at(ring.id, &locant("N")), Some(ring.atoms[0]));
        assert_eq!(shop.atom_at(ring.id, &locant("C")), None);
    }

    #[test]
    fn charges_have_to_agree() {
        let mut shop = Workshop::default();
        let atom = shop.chain(1, &[]).atoms[0];
        let mut change = |charge| {
            shop.atom_mut(atom).charge = charge;
            let result = shop.change_element(atom, AZONIA, ElementLabel::None);
            result.map(|()| shop.atom(atom).charge)
        };
        assert_eq!(change(0), Ok(1));
        assert_eq!(change(1), Ok(1));
        change(-1).unwrap_err();
        assert_eq!(shop.atom(atom).locants(), []);
    }

    #[test]
    fn a_new_atom_takes_bonds_numbers_and_configurations() {
        let mut shop = Workshop::default();
        // F-C(-O)=C-S, where sulfur takes the place of oxygen on the same carbon.
        let drawing = shop.draw("F C O C Cl", &[(0, 1), (1, 2), (1, 3), (3, 4)]);
        let sulfur = shop.draw("S", &[]).atoms[0];
        let [_, start, oxygen, end, last] = drawing.atoms[..] else {
            panic!("five atoms");
        };
        shop.add_locant(oxygen, locant("O"));
        shop.add_locant(oxygen, locant("3"));
        let double = shop.bond_between(start, end).unwrap();
        shop.bond_mut(double).configuration = Some(DoubleBondSides {
            path: [oxygen, start, end, last],
            side: Side::Same,
        });
        shop.atom_mut(start).configuration = Some(Configuration {
            neighbours: [
                Place::Hydrogen,
                Place::LonePair,
                Place::Atom(oxygen),
                Place::Atom(end),
            ],
            turn: Turn::Clockwise,
            group: StereoGroup::Absolute,
        });
        shop.set_order(start, oxygen, BondOrder::Double);
        shop.take_place_of(sulfur, oxygen).unwrap();
        assert!(!shop.holds(oxygen));
        assert_eq!(shop.atom(sulfur).locants(), [locant("3")]);
        let bond = shop.bond(shop.bond_between(sulfur, start).unwrap());
        assert_eq!(bond.order, BondOrder::Double);
        let sides = shop.bond(double).configuration.unwrap();
        assert_eq!(sides.path, [sulfur, start, end, last]);
        let centre = shop.atom(start).configuration.unwrap();
        assert_eq!(centre.neighbours[2], Place::Atom(sulfur));
    }
}
