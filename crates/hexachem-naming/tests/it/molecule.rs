//! The structure type and its checks.

use hexachem_naming::{
    Atom, AtomIndex, Bond, BondOrder, Centre, Element, FreeValence, InvalidMolecule, Molecule,
    Neighbour, Parts, StereoGroup, Turn,
};

fn carbon(hydrogens: u8) -> Atom {
    Atom {
        element: Element::from_symbol("C").unwrap(),
        charge: 0,
        isotope: None,
        hydrogens,
    }
}

fn single(from: usize, to: usize) -> Bond {
    Bond {
        ends: [AtomIndex(from), AtomIndex(to)],
        order: BondOrder::Single,
    }
}

#[test]
fn ethane_is_a_molecule() {
    let parts = Parts {
        atoms: vec![carbon(3), carbon(3)],
        bonds: vec![single(0, 1)],
        ..Parts::default()
    };
    let ethane = Molecule::new(parts).unwrap();
    assert_eq!(ethane.atoms().len(), 2);
    assert_eq!(ethane.bonds(), [single(0, 1)]);
}

#[test]
fn a_bond_needs_two_atoms_that_exist() {
    let with = |bond| Parts {
        atoms: vec![carbon(4)],
        bonds: vec![bond],
        ..Parts::default()
    };
    assert_eq!(
        Molecule::new(with(single(0, 1))),
        Err(InvalidMolecule::NoSuchAtom(AtomIndex(1)))
    );
    assert_eq!(
        Molecule::new(with(single(0, 0))),
        Err(InvalidMolecule::BondToItself(AtomIndex(0)))
    );
}

#[test]
fn a_centre_names_atoms_that_exist() {
    let parts = Parts {
        atoms: vec![carbon(4)],
        centres: vec![Centre {
            atom: AtomIndex(0),
            neighbours: [
                Neighbour::Implicit,
                Neighbour::Implicit,
                Neighbour::Implicit,
                Neighbour::Atom(AtomIndex(7)),
            ],
            turn: Turn::Clockwise,
            group: StereoGroup::Absolute,
        }],
        ..Parts::default()
    };
    assert_eq!(
        Molecule::new(parts),
        Err(InvalidMolecule::NoSuchAtom(AtomIndex(7)))
    );
}

#[test]
fn elements_keep_their_numbers() {
    for (symbol, number) in [("H", 1), ("C", 6), ("Br", 35), ("Pb", 82), ("Og", 118)] {
        let element = Element::from_symbol(symbol).unwrap();
        assert_eq!(element.number(), number);
        assert_eq!(element.to_string(), symbol);
    }
    assert_eq!(Element::from_symbol(""), None);
}

#[test]
fn a_radical_keeps_its_free_valences_in_order() {
    let free = |atom, order| FreeValence {
        atom: AtomIndex(atom),
        order,
    };
    let ends = [free(1, BondOrder::Double), free(0, BondOrder::Single)];
    let parts = Parts {
        atoms: vec![carbon(2), carbon(1)],
        bonds: vec![single(0, 1)],
        free_valences: ends.to_vec(),
        ..Parts::default()
    };
    assert_eq!(Molecule::new(parts).unwrap().free_valences(), ends);
}

#[test]
fn a_free_valence_needs_an_atom_that_exists() {
    let parts = Parts {
        atoms: vec![carbon(3)],
        free_valences: vec![FreeValence {
            atom: AtomIndex(1),
            order: BondOrder::Single,
        }],
        ..Parts::default()
    };
    assert_eq!(
        Molecule::new(parts),
        Err(InvalidMolecule::NoSuchAtom(AtomIndex(1)))
    );
}
