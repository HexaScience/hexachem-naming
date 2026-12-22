//! The lists of atoms, bonds and fragments, and the ways to change them.

use super::atoms::{AtomId, BondId, WorkAtom, WorkBond, WorkElement};
use super::fragments::{Fragment, FragmentId, FragmentKind};
use crate::budget::Budget;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// Every atom, bond and fragment of one interpretation.
///
/// A number belongs to the workshop that made it. A removed atom, bond or fragment keeps its data
/// and cannot be bound or joined any more. With a number of another workshop, a question finds an
/// empty [`WorkElement::Any`] or an empty fragment. No molecule can come from either, so such a
/// mistake ends in a refusal and never in a wrong structure.
#[derive(Debug)]
pub(crate) struct Workshop {
    pub(super) atoms: Vec<WorkAtom>,
    pub(super) bonds: Vec<WorkBond>,
    pub(super) fragments: Vec<Fragment>,
    /// Sets of atoms that can be exchanged, because the name does not say which one is meant.
    pub(super) alike: Vec<Vec<AtomId>>,
    nowhere: Nowhere,
}

/// What a wrong number finds.
#[derive(Debug)]
struct Nowhere {
    atom: WorkAtom,
    bond: WorkBond,
    fragment: Fragment,
}

impl Nowhere {
    fn new() -> Self {
        let mut atom = WorkAtom::new(WorkElement::Any);
        atom.removed = true;
        let mut fragment = Fragment::new(FragmentKind::Other);
        fragment.removed = true;
        Self {
            atom,
            bond: WorkBond {
                order: BondOrder::Single,
                configuration: None,
                joins_rings: false,
                ends: [AtomId(usize::MAX); 2],
            },
            fragment,
        }
    }
}

impl Default for Workshop {
    fn default() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            fragments: Vec::new(),
            alike: Vec::new(),
            nowhere: Nowhere::new(),
        }
    }
}

impl Workshop {
    pub(crate) fn atom(&self, id: AtomId) -> &WorkAtom {
        self.atoms.get(id.0).unwrap_or(&self.nowhere.atom)
    }

    pub(crate) fn atom_mut(&mut self, id: AtomId) -> &mut WorkAtom {
        if let Some(atom) = self.atoms.get_mut(id.0) {
            return atom;
        }
        self.nowhere = Nowhere::new();
        &mut self.nowhere.atom
    }

    pub(crate) fn bond(&self, id: BondId) -> &WorkBond {
        self.bonds.get(id.0).unwrap_or(&self.nowhere.bond)
    }

    pub(crate) fn bond_mut(&mut self, id: BondId) -> &mut WorkBond {
        if let Some(bond) = self.bonds.get_mut(id.0) {
            return bond;
        }
        self.nowhere = Nowhere::new();
        &mut self.nowhere.bond
    }

    pub(crate) fn fragment(&self, id: FragmentId) -> &Fragment {
        self.fragments.get(id.0).unwrap_or(&self.nowhere.fragment)
    }

    pub(crate) fn fragment_mut(&mut self, id: FragmentId) -> &mut Fragment {
        if let Some(fragment) = self.fragments.get_mut(id.0) {
            return fragment;
        }
        self.nowhere = Nowhere::new();
        &mut self.nowhere.fragment
    }

    /// The fragments that were neither removed nor merged into another one, the oldest first.
    pub(crate) fn fragments(&self) -> impl Iterator<Item = FragmentId> {
        let numbered = self.fragments.iter().enumerate();
        numbered
            .filter(|(_, fragment)| !fragment.removed)
            .map(|(number, _)| FragmentId(number))
    }

    /// Makes an empty fragment.
    pub(crate) fn add_fragment(&mut self, kind: FragmentKind) -> FragmentId {
        let id = FragmentId(self.fragments.len());
        self.fragments.push(Fragment::new(kind));
        id
    }

    /// Puts a new atom at the end of a fragment.
    pub(crate) fn add_atom(
        &mut self,
        fragment: FragmentId,
        atom: WorkAtom,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        budget.spend(1)?;
        budget.spend_atoms(1)?;
        if self.fragment(fragment).removed {
            return Err(broken("an atom needs a fragment"));
        }
        let id = AtomId(self.atoms.len());
        self.atoms.push(WorkAtom { fragment, ..atom });
        self.fragment_mut(fragment).atoms.push(id);
        Ok(id)
    }

    /// Joins two atoms of the same fragment or of two fragments. The order of the ends stays, and
    /// some rules look at it.
    pub(crate) fn add_bond(
        &mut self,
        from: AtomId,
        to: AtomId,
        order: BondOrder,
    ) -> Result<BondId, Refusal> {
        if self.atom(from).removed || self.atom(to).removed {
            return Err(broken("a bond needs two atoms"));
        }
        if from == to {
            return Err(broken("an atom would bind to itself"));
        }
        if self.bond_between(from, to).is_some() {
            return Err(broken("two atoms would have two bonds between them"));
        }
        let id = BondId(self.bonds.len());
        self.bonds.push(WorkBond {
            order,
            configuration: None,
            joins_rings: false,
            ends: [from, to],
        });
        self.atom_mut(from).bonds.push(id);
        self.atom_mut(to).bonds.push(id);
        let [first, second] = [self.atom(from).fragment, self.atom(to).fragment];
        if first == second {
            self.fragment_mut(first).bonds.push(id);
        } else {
            self.fragment_mut(first).links.push(id);
            self.fragment_mut(second).links.push(id);
        }
        Ok(id)
    }

    /// Cuts a bond. Nothing happens when it was cut before.
    pub(crate) fn remove_bond(&mut self, bond: BondId) {
        for atom in self.bond(bond).ends {
            let atom = self.atom_mut(atom);
            atom.bonds.retain(|other| *other != bond);
            let fragment = atom.fragment;
            let fragment = self.fragment_mut(fragment);
            fragment.bonds.retain(|other| *other != bond);
            fragment.links.retain(|other| *other != bond);
        }
    }

    /// Removes an atom with its bonds.
    pub(crate) fn remove_atom(&mut self, atom: AtomId) {
        if self.atom(atom).removed {
            return;
        }
        for bond in self.atom(atom).bonds.clone() {
            self.remove_bond(bond);
        }
        self.leave_alike(atom);
        let gone = self.atom_mut(atom);
        gone.removed = true;
        let fragment = gone.fragment;
        let locants = gone.locants.clone();
        let fragment = self.fragment_mut(fragment);
        fragment.atoms.retain(|other| *other != atom);
        for locant in &locants {
            fragment.positions.remove(locant);
        }
        fragment.entry = fragment.entry.filter(|entry| *entry != atom);
    }

    /// Whether the atom is still there.
    pub(crate) fn holds(&self, atom: AtomId) -> bool {
        !self.atom(atom).removed
    }

    /// The atoms that an atom binds to, in the order of its bonds, in any fragment.
    pub(crate) fn neighbours(&self, atom: AtomId) -> impl Iterator<Item = AtomId> {
        let bonds = self.atom(atom).bonds.iter();
        bonds.map(move |bond| self.bond(*bond).other_end(atom))
    }

    /// The atoms of the same fragment that an atom binds to, in the order of its bonds.
    pub(crate) fn neighbours_inside(&self, atom: AtomId) -> impl Iterator<Item = AtomId> {
        let fragment = self.atom(atom).fragment;
        self.neighbours(atom)
            .filter(move |other| self.atom(*other).fragment == fragment)
    }

    /// The neighbours of the same conjugated system: not the next ring of a row such as bipyridine.
    pub(super) fn neighbours_in_system(&self, atom: AtomId) -> impl Iterator<Item = AtomId> {
        self.neighbours_inside(atom).filter(move |other| {
            let bond = self.bond_between(atom, *other);
            !bond.is_some_and(|bond| self.bond(bond).joins_rings)
        })
    }

    pub(crate) fn bond_between(&self, first: AtomId, second: AtomId) -> Option<BondId> {
        let mut bonds = self.atom(first).bonds.iter().copied();
        bonds.find(|bond| self.bond(*bond).other_end(first) == second)
    }

    /// Notes that the name does not say which of these atoms is which, as the two oxygens of
    /// `thioacetate` before one becomes sulfur. An atom is in one such set at most, the last one.
    pub(crate) fn set_alike(&mut self, atoms: &[AtomId]) {
        let set = self.alike.len();
        for atom in atoms {
            self.leave_alike(*atom);
            self.atom_mut(*atom).alike = Some(set);
        }
        self.alike.push(atoms.to_vec());
    }

    /// The atoms that can be exchanged with this one, with the atom itself. Empty when there are
    /// none.
    pub(crate) fn alike(&self, atom: AtomId) -> &[AtomId] {
        let set = self.atom(atom).alike.and_then(|set| self.alike.get(set));
        set.map_or(&[], Vec::as_slice)
    }

    /// Takes an atom out of its set. One atom alone is no longer a set.
    pub(crate) fn leave_alike(&mut self, atom: AtomId) {
        let Some(number) = self.atom_mut(atom).alike.take() else {
            return;
        };
        let Some(set) = self.alike.get_mut(number) else {
            return;
        };
        set.retain(|other| *other != atom);
        if let [last] = *set.as_slice() {
            set.clear();
            self.atom_mut(last).alike = None;
        }
    }
}

pub(super) use crate::reading::refused as broken;

#[cfg(test)]
mod tests {
    use super::super::samples::{budget, locant};
    use super::*;
    use crate::molecule::Element;
    use crate::options::Limits;
    use crate::reading::Limit;

    /// `FragmentTest.testAddAtom` and `testAddBond`
    #[test]
    fn atoms_and_bonds_go_into_their_fragment() {
        let mut shop = Workshop::default();
        let pair = shop.draw("C C", &[]);
        assert_eq!(shop.fragment(pair.id).atoms(), pair.atoms);
        assert_eq!(shop.fragment(pair.id).bonds(), []);
        let [from, to] = [pair.atoms[0], pair.atoms[1]];
        let bond = shop.add_bond(from, to, BondOrder::Single).unwrap();
        assert_eq!(shop.fragment(pair.id).bonds(), [bond]);
        assert_eq!(shop.fragment(pair.id).links(), []);
    }

    /// `FragmentTest.testFindBond` and `BondTest.testBond`
    #[test]
    fn a_bond_is_found_from_both_ends() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C N O", &[(1, 3), (0, 1), (0, 2)]);
        let [a, b, c, d] = drawing.atoms[..] else {
            panic!("four atoms");
        };
        shop.set_order(b, d, BondOrder::Double);
        shop.set_order(a, c, BondOrder::Triple);
        let order = |first, second| {
            let bond = shop.bond_between(first, second)?;
            Some(shop.bond(bond).order)
        };
        assert_eq!(order(b, d), Some(BondOrder::Double));
        assert_eq!(order(c, a), Some(BondOrder::Triple));
        assert_eq!(order(b, c), None);
        let bond = shop.bond(shop.bond_between(d, b).unwrap());
        assert_eq!(bond.ends(), [b, d]);
        assert_eq!((bond.other_end(b), bond.other_end(d)), (d, b));
    }

    #[test]
    fn neighbours_follow_the_order_of_the_bonds() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C C C", &[(2, 0), (0, 3), (1, 0)]);
        let other = shop.draw("O", &[]);
        let centre = drawing.atoms[0];
        shop.add_bond(centre, other.atoms[0], BondOrder::Single)
            .unwrap();
        let inside: Vec<_> = shop.neighbours_inside(centre).collect();
        assert_eq!(drawing.numbers(&inside), [2, 3, 1]);
        assert_eq!(shop.neighbours(centre).last(), Some(other.atoms[0]));
    }

    #[test]
    fn impossible_bonds_are_refused() {
        let mut shop = Workshop::default();
        let pair = shop.draw("C C", &[(0, 1)]);
        let [a, b] = [pair.atoms[0], pair.atoms[1]];
        shop.add_bond(a, a, BondOrder::Single).unwrap_err();
        shop.add_bond(b, a, BondOrder::Double).unwrap_err();
        shop.remove_atom(b);
        shop.add_bond(a, b, BondOrder::Single).unwrap_err();
        assert_eq!(shop.atom(a).bonds(), []);
    }

    #[test]
    fn a_removed_atom_leaves_nothing_behind() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C O", &[(0, 1), (1, 2)]);
        let [a, b, c] = drawing.atoms[..] else {
            panic!("three atoms");
        };
        shop.add_locant(b, locant("2"));
        shop.fragment_mut(drawing.id).entry = Some(b);
        shop.remove_atom(b);
        shop.remove_atom(b);
        let fragment = shop.fragment(drawing.id);
        assert_eq!(fragment.atoms(), [a, c]);
        assert_eq!(fragment.bonds(), []);
        assert_eq!(fragment.entry_or_first(), Some(a));
        assert_eq!(shop.atom_at(drawing.id, &locant("2")), None);
        assert_eq!(shop.neighbours(a).count(), 0);
        assert!(!shop.holds(b));
        assert_eq!(shop.atom(b).element, Element::CARBON);
    }

    #[test]
    fn a_number_of_another_workshop_changes_nothing() {
        let mut other = Workshop::default();
        let drawing = other.draw("C C", &[(0, 1)]);
        let bond = other.fragment(drawing.id).bonds()[0];
        let mut shop = Workshop::default();
        let atom = drawing.atoms[0];
        shop.atom_mut(atom).element = Element::OXYGEN.into();
        shop.bond_mut(bond).order = BondOrder::Double;
        shop.fragment_mut(drawing.id).entry = Some(atom);
        shop.remove_atom(atom);
        shop.remove_bond(bond);
        assert_eq!(shop.atom(atom).element, WorkElement::Any);
        assert_eq!(shop.bond(bond).order, BondOrder::Single);
        assert_eq!(shop.fragment(drawing.id).entry, None);
        let carbon = WorkAtom::new(Element::CARBON);
        shop.add_atom(drawing.id, carbon, &mut budget())
            .unwrap_err();
        assert_eq!(shop.fragments().count(), 0);
    }

    #[test]
    fn every_atom_is_paid_for() {
        let limits = Limits {
            max_atoms: 1,
            ..Limits::default()
        };
        let mut budget = Budget::new(&limits);
        let mut shop = Workshop::default();
        let id = shop.add_fragment(FragmentKind::Other);
        let mut add = || shop.add_atom(id, WorkAtom::new(Element::CARBON), &mut budget);
        let first = add().unwrap();
        assert_eq!(add(), Err(Refusal::LimitReached(Limit::Atoms)));
        assert_eq!(shop.fragment(id).atoms(), [first]);
    }

    #[test]
    fn one_atom_alone_can_be_exchanged_with_nothing() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C O S", &[(0, 1), (0, 2)]);
        let [carbon, oxygen, sulfur] = drawing.atoms[..] else {
            panic!("three atoms");
        };
        shop.set_alike(&[oxygen, sulfur]);
        assert_eq!(shop.alike(sulfur), [oxygen, sulfur]);
        assert_eq!(shop.alike(carbon), []);
        shop.remove_atom(oxygen);
        assert_eq!(shop.alike(sulfur), []);
    }
}
