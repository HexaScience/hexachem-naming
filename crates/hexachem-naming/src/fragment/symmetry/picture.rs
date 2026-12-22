//! Atoms and bonds with every hydrogen, as they are at one moment.

use std::collections::BTreeMap;

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Place};
use crate::fragment::valence::pairs;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

/// The number of an atom or a hydrogen in a [`Picture`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Spot(pub(super) usize);

/// What stands at a [`Spot`], and its bonds.
#[derive(Debug)]
pub(super) struct Occupant {
    /// [`Place::Atom`], or [`Place::Hydrogen`] for one that the workshop only counts.
    pub(super) place: Place,
    /// `None` for a place that waits for the atom of another fragment.
    pub(super) element: Option<Element>,
    pub(super) isotope: Option<u16>,
    pub(super) charge: i8,
    pub(super) bonds: Vec<(Spot, BondOrder)>,
}

/// What a wrong number finds.
static NOBODY: Occupant = Occupant {
    place: Place::LonePair,
    element: None,
    isotope: None,
    charge: 0,
    bonds: Vec::new(),
};

/// Some atoms with everything that is joined to them, in any fragment.
///
/// The hydrogens that the workshop only counts have spots of their own here, because the rules
/// about priorities and symmetry treat them like the others. A picture does not follow later
/// changes of the workshop.
#[derive(Debug)]
pub(crate) struct Picture {
    spots: Vec<Occupant>,
    places: BTreeMap<AtomId, Spot>,
}

impl Picture {
    /// The first spots are `atoms`, in this order. The hydrogens come last.
    /// `AmbiguityChecker.analyseRelevantAtomsAndBonds`
    pub(super) fn new(
        shop: &Workshop,
        atoms: impl IntoIterator<Item = AtomId>,
        budget: &mut Budget,
    ) -> Result<Self, Refusal> {
        let mut order = Vec::new();
        let mut places = BTreeMap::new();
        for atom in atoms {
            if shop.holds(atom) && !places.contains_key(&atom) {
                places.insert(atom, Spot(order.len()));
                order.push(atom);
            }
        }
        let mut next = 0;
        while let Some(&atom) = order.get(next) {
            next += 1;
            budget.spend(1)?;
            for other in shop.neighbours(atom) {
                budget.spend(1)?;
                places.entry(other).or_insert_with(|| {
                    order.push(other);
                    Spot(order.len() - 1)
                });
            }
        }
        let mut spots: Vec<_> = order
            .iter()
            .map(|atom| occupant(shop, *atom, &places))
            .collect();
        for (number, atom) in order.iter().enumerate() {
            for _ in 0..shop.substitutable_hydrogens(*atom) {
                budget.spend(1)?;
                let hydrogen = Spot(spots.len());
                if let Some(owner) = spots.get_mut(number) {
                    owner.bonds.push((hydrogen, BondOrder::Single));
                }
                spots.push(Occupant {
                    place: Place::Hydrogen,
                    element: Some(Element::HYDROGEN),
                    isotope: None,
                    charge: 0,
                    bonds: vec![(Spot(number), BondOrder::Single)],
                });
            }
        }
        Ok(Self { spots, places })
    }

    /// The spot of an atom, or `None` when the picture does not show it.
    pub(super) fn spot(&self, atom: AtomId) -> Option<Spot> {
        self.places.get(&atom).copied()
    }

    pub(super) fn at(&self, spot: Spot) -> &Occupant {
        self.spots.get(spot.0).unwrap_or(&NOBODY)
    }

    pub(super) fn spots(&self) -> impl Iterator<Item = Spot> + use<> {
        (0..self.spots.len()).map(Spot)
    }

    pub(super) fn neighbours(&self, spot: Spot) -> impl Iterator<Item = Spot> + Clone {
        self.at(spot).bonds.iter().map(|(other, _)| *other)
    }

    /// The atomic number, and 0 for a place that waits for an atom.
    pub(super) fn atomic_number(&self, spot: Spot) -> u8 {
        self.at(spot).element.map_or(0, Element::number)
    }

    /// The sum of the orders of all bonds, with those to hydrogen.
    pub(super) fn bond_sum(&self, spot: Spot) -> i32 {
        let bonds = self.at(spot).bonds.iter();
        bonds.map(|(_, order)| pairs(*order)).sum()
    }

    pub(super) fn is_hydrogen(&self, spot: Spot) -> bool {
        self.at(spot).element == Some(Element::HYDROGEN)
    }

    /// What stands around an atom, in the order of its bonds, with the counted hydrogens last.
    pub(crate) fn around(&self, atom: AtomId) -> Vec<Place> {
        let Some(spot) = self.spot(atom) else {
            return Vec::new();
        };
        let neighbours = self.neighbours(spot);
        neighbours.map(|other| self.at(other).place).collect()
    }

    /// Whether a hydrogen, or one of its isotopes, stands beside an atom.
    pub(crate) fn has_hydrogen(&self, atom: AtomId) -> bool {
        let spot = self.spot(atom);
        spot.is_some_and(|spot| self.neighbours(spot).any(|other| self.is_hydrogen(other)))
    }

    /// Whether two joined atoms are in a ring of six atoms or fewer that has their bond.
    /// The opposite of `FragmentTools.notIn6MemberOrSmallerRing`
    pub(crate) fn in_small_ring(
        &self,
        [from, to]: [AtomId; 2],
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let (Some(from), Some(to)) = (self.spot(from), self.spot(to)) else {
            return Ok(false);
        };
        let mut seen = vec![from];
        let mut layer = vec![from];
        for step in 0..5 {
            let mut next = Vec::new();
            for spot in layer {
                budget.spend(1)?;
                for other in self.neighbours(spot) {
                    // The way of one step is the bond itself.
                    let is_end = other == to;
                    if is_end && step > 0 {
                        return Ok(true);
                    }
                    if !is_end && !seen.contains(&other) {
                        seen.push(other);
                        next.push(other);
                    }
                }
            }
            layer = next;
        }
        Ok(false)
    }
}

fn occupant(shop: &Workshop, id: AtomId, places: &BTreeMap<AtomId, Spot>) -> Occupant {
    let atom = shop.atom(id);
    let bonds = atom.bonds().iter().filter_map(|bond| {
        let bond = shop.bond(*bond);
        let other = places.get(&bond.other_end(id))?;
        Some((*other, bond.order))
    });
    Occupant {
        place: Place::Atom(id),
        element: atom.element.known(),
        isotope: atom.isotope,
        charge: atom.charge,
        bonds: bonds.collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::super::drawings::{budget, draw};
    use super::*;

    #[test]
    fn counted_hydrogens_are_shown() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CC(O)=N[2H]");
        let picture = Picture::new(&shop, [atoms[0]], &mut budget()).unwrap();
        assert_eq!(picture.spots().count(), 5 + 4);
        let around = picture.around(atoms[2]);
        assert_eq!(around, [Place::Atom(atoms[1]), Place::Hydrogen]);
        let hydrogens = atoms.iter().map(|atom| picture.has_hydrogen(*atom));
        let hydrogens: Vec<_> = hydrogens.collect();
        assert_eq!(hydrogens, [true, false, true, true, false]);
        let carbon = picture.spot(atoms[1]).unwrap();
        assert_eq!(picture.bond_sum(carbon), 4);
    }

    #[test]
    fn a_ring_is_small_up_to_six_atoms() {
        for (size, small) in [(3, true), (6, true), (7, false), (8, false)] {
            let mut shop = Workshop::default();
            let text = format!("C1{}1", "C".repeat(size - 1));
            let atoms = draw(&mut shop, &text);
            let picture = Picture::new(&shop, atoms.clone(), &mut budget()).unwrap();
            let ends = [atoms[0], atoms[1]];
            let found = picture.in_small_ring(ends, &mut budget());
            assert_eq!(found, Ok(small), "{size}");
        }
    }
}
