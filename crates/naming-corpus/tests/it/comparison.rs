//! The comparison itself: it must accept the right structure and refuse a wrong one.

use hexachem_naming::{
    Atom, AtomIndex, Bond, BondOrder, Centre, DoubleBond, Element, Molecule, Neighbour, Parts,
    Side, StereoGroup, Turn,
};
use inchi::{Parity, Stereo, Structure, struct_from_inchi};
use naming_corpus::fixtures::{FAMILIES, Family};
use naming_corpus::identifier::compared_layers;
use naming_corpus::report::{Kind, Outcome, same_structure};

fn atom(structure: &inchi::StructureAtom) -> Atom {
    Atom {
        element: Element::from_symbol(&structure.element).expect("a known element"),
        charge: structure.charge,
        isotope: structure.isotope,
        hydrogens: structure.implicit_hydrogens,
    }
}

fn bond(bond: &inchi::StructureBond) -> Bond {
    Bond {
        ends: [AtomIndex(bond.from), AtomIndex(bond.to)],
        order: match bond.order {
            inchi::BondOrder::Single => BondOrder::Single,
            inchi::BondOrder::Double => BondOrder::Double,
            inchi::BondOrder::Triple => BondOrder::Triple,
            order @ (inchi::BondOrder::Alternating | _) => panic!("{order:?} is not expected"),
        },
    }
}

fn molecule(structure: &Structure) -> Molecule {
    let mut parts = Parts {
        atoms: structure.atoms().iter().map(atom).collect(),
        bonds: structure.bonds().iter().map(bond).collect(),
        ..Parts::default()
    };
    for stereo in structure.stereo() {
        match *stereo {
            Stereo::Tetrahedral {
                center,
                neighbors,
                parity: parity @ (Parity::Even | Parity::Odd),
            } => parts.centres.push(Centre {
                atom: AtomIndex(center),
                neighbours: neighbors.map(|index| {
                    if index == center {
                        Neighbour::Implicit
                    } else {
                        Neighbour::Atom(AtomIndex(index))
                    }
                }),
                turn: if parity == Parity::Even {
                    Turn::Clockwise
                } else {
                    Turn::Anticlockwise
                },
                group: StereoGroup::Absolute,
            }),
            Stereo::DoubleBond {
                ends,
                parity: parity @ (Parity::Even | Parity::Odd),
            } => parts.double_bonds.push(DoubleBond {
                path: ends.map(AtomIndex),
                side: if parity == Parity::Even {
                    Side::Opposite
                } else {
                    Side::Same
                },
            }),
            // An unknown configuration, or an allene, which `Molecule` does not hold yet.
            Stereo::Tetrahedral { .. } | Stereo::DoubleBond { .. } | Stereo::Allene { .. } | _ => {}
        }
    }
    Molecule::new(parts).expect("a structure of the InChI library is consistent")
}

/// Reads an InChI text and turns it into the type of the library.
fn read(inchi: &str) -> Option<Molecule> {
    Some(molecule(&struct_from_inchi(inchi).ok()?))
}

/// The `inchi` crate does not always give back the hydrogens that are deuterium or tritium.
fn holds_heavy_hydrogen(inchi: &str) -> bool {
    inchi
        .split_once("/i")
        .is_some_and(|(_, isotopes)| isotopes.contains(['D', 'T']))
}

#[test]
fn the_expected_structures_are_equal_to_themselves() {
    let (skipped, cases): (Vec<_>, Vec<_>) = FAMILIES
        .iter()
        .flat_map(Family::cases)
        .partition(|case| holds_heavy_hydrogen(case.inchi));
    assert_eq!((cases.len(), skipped.len()), (1_409, 57));
    for case in cases {
        let molecule = read(case.inchi).expect(case.name);
        assert_eq!(
            same_structure(&molecule, case.inchi),
            Outcome::Equal,
            "{}",
            case.name
        );
    }
}

#[test]
fn deuterium_is_an_atom_of_its_own() {
    let atom = |symbol, isotope, hydrogens| Atom {
        element: Element::from_symbol(symbol).unwrap(),
        charge: 0,
        isotope,
        hydrogens,
    };
    let parts = Parts {
        atoms: vec![atom("C", None, 3), atom("H", Some(2), 0)],
        bonds: vec![Bond {
            ends: [AtomIndex(0), AtomIndex(1)],
            order: BondOrder::Single,
        }],
        ..Parts::default()
    };
    let methane = Molecule::new(parts).unwrap();
    assert_eq!(
        same_structure(&methane, "InChI=1S/CH4/h1H4/i1D"),
        Outcome::Equal
    );
    assert_eq!(
        same_structure(&methane, "InChI=1S/CH4/h1H4").kind(),
        Kind::Different
    );
}

#[test]
fn the_other_configuration_is_different() {
    let left = "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0/s1";
    let right = "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1";
    assert_eq!(same_structure(&read(left).unwrap(), left), Outcome::Equal);
    assert_eq!(
        same_structure(&read(left).unwrap(), right).kind(),
        Kind::Different
    );
    let trans = "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+";
    let cis = "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-";
    assert_eq!(same_structure(&read(cis).unwrap(), cis), Outcome::Equal);
    assert_eq!(
        same_structure(&read(cis).unwrap(), trans).kind(),
        Kind::Different
    );
}

#[test]
fn butan_2_ol_drawn_by_hand_has_the_right_configuration() {
    // (R)-butan-2-ol. Seen from the hydrogen, O, C2H5 and CH3 turn anticlockwise, since the
    // hydrogen has the lowest rank and R turns clockwise seen from the other side.
    let atom = |symbol, hydrogens| Atom {
        element: Element::from_symbol(symbol).unwrap(),
        charge: 0,
        isotope: None,
        hydrogens,
    };
    let single = |from, to| Bond {
        ends: [AtomIndex(from), AtomIndex(to)],
        order: BondOrder::Single,
    };
    let at = |index| Neighbour::Atom(AtomIndex(index));
    let parts = Parts {
        atoms: vec![
            atom("C", 3),
            atom("C", 1),
            atom("C", 2),
            atom("C", 3),
            atom("O", 1),
        ],
        bonds: vec![single(0, 1), single(1, 2), single(2, 3), single(1, 4)],
        centres: vec![Centre {
            atom: AtomIndex(1),
            neighbours: [Neighbour::Implicit, at(4), at(2), at(0)],
            turn: Turn::Anticlockwise,
            group: StereoGroup::Absolute,
        }],
        ..Parts::default()
    };
    // PubChem gives this text for (R)-butan-2-ol, CID 84682.
    let expected = "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1";
    assert_eq!(
        same_structure(&Molecule::new(parts).unwrap(), expected),
        Outcome::Equal
    );
}

#[test]
fn only_the_layers_of_the_comparison_are_kept() {
    assert_eq!(compared_layers("InChI=1S/CH4/h1H4"), "InChI=1/CH4/h1H4");
    assert_eq!(
        compared_layers("InChI=1/CH4O/c1-2/h2H,1H3/f/h2H"),
        "InChI=1/CH4O/c1-2/h2H,1H3"
    );
}
