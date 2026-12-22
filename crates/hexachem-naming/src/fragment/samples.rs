//! Small fragments for the tests of this folder. The reader of SMILES comes later, so they are
//! drawn by hand.

use super::atoms::{AtomId, AtomRole, Conjugation, WorkAtom};
use super::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use super::workshop::Workshop;
use crate::budget::Budget;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::options::Limits;

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

pub(super) fn locant(text: &str) -> Locant {
    Locant::from_normal(text)
}

impl Workshop {
    /// A fragment with these elements and single bonds between the atoms with these numbers.
    pub(super) fn draw(&mut self, symbols: &str, bonds: &[(usize, usize)]) -> Drawing {
        let id = self.add_fragment(FragmentKind::Other);
        let mut budget = budget();
        for symbol in symbols.split(' ').filter(|symbol| !symbol.is_empty()) {
            let element = Element::from_symbol(symbol).unwrap();
            let atom = WorkAtom::new(element);
            self.add_atom(id, atom, &mut budget).unwrap();
        }
        let atoms = self.fragment(id).atoms().to_vec();
        for (from, to) in bonds {
            let ends = (atoms[*from], atoms[*to]);
            self.add_bond(ends.0, ends.1, BondOrder::Single).unwrap();
        }
        Drawing { id, atoms }
    }

    /// Carbon atoms in a row, joined one to the next, and more bonds between them.
    pub(super) fn chain(&mut self, length: usize, more: &[(usize, usize)]) -> Drawing {
        let symbols = vec!["C"; length].join(" ");
        let row = (1..length).map(|to| (to - 1, to));
        let bonds: Vec<_> = row.chain(more.iter().copied()).collect();
        self.draw(&symbols, &bonds)
    }

    pub(super) fn set_order(&mut self, from: AtomId, to: AtomId, order: BondOrder) {
        let bond = self.bond_between(from, to).unwrap();
        self.bond_mut(bond).order = order;
    }

    pub(super) fn open(&mut self, atom: AtomId, order: BondOrder, origin: EndOrigin) {
        let fragment = self.atom(atom).fragment();
        let end = OpenEnd::new(atom, order, origin);
        self.fragment_mut(fragment).open_ends.push(end);
    }

    pub(super) fn make_suffix(&mut self, atoms: &[AtomId]) {
        for atom in atoms {
            self.atom_mut(*atom).role = AtomRole::Suffix;
        }
    }

    pub(super) fn conjugate(&mut self, atoms: &[AtomId]) {
        for atom in atoms {
            self.atom_mut(*atom).conjugation = Conjugation::Pending;
        }
    }
}

/// A fragment and its atoms in the order of the drawing.
#[derive(Debug)]
pub(super) struct Drawing {
    pub(super) id: FragmentId,
    pub(super) atoms: Vec<AtomId>,
}

impl Drawing {
    /// The numbers of these atoms in the drawing.
    pub(super) fn numbers(&self, atoms: &[AtomId]) -> Vec<usize> {
        let number = |atom| self.atoms.iter().position(|own| own == atom).unwrap();
        atoms.iter().map(number).collect()
    }
}
