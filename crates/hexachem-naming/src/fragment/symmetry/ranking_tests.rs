//! The cases of OPSIN's `StereochemistryTest` about priorities, centres and double bonds.

use super::centres::{CentreKind, has_mobile_neighbours, is_tetrahedral};
use super::drawings::{budget, draw};
use super::picture::Picture;
use super::ranking::{Ranking, Unranked};
use super::surroundings::Surroundings;
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Place};
use crate::fragment::workshop::Workshop;
use crate::options::Limits;
use crate::reading::{Limit, Refusal};

/// The text of `testCIPpriority11`.
const CAGE: &str = "C17C=CC23C45OC6C19.O74.O2C3.C5.C6(C)C.C9";

struct Drawn {
    shop: Workshop,
    atoms: Vec<AtomId>,
    surroundings: Surroundings,
}

fn drawn(text: &str) -> Drawn {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, text);
    let surroundings = Surroundings::new(&shop, atoms.clone(), &mut budget()).unwrap();
    Drawn {
        shop,
        atoms,
        surroundings,
    }
}

impl Drawn {
    /// The number of an atom in the text, from 1 as in the tests of OPSIN. 0 is a counted
    /// hydrogen.
    fn number(&self, place: Place) -> usize {
        match place {
            Place::Atom(atom) => self.atoms.iter().position(|own| *own == atom).unwrap() + 1,
            Place::Hydrogen | Place::DeoxyHydrogen | Place::LonePair => 0,
        }
    }

    fn rank(&self, atom: usize) -> Ranking {
        let centre = self.atoms[atom - 1];
        let ranking = self.surroundings.rank(centre, None, &mut budget());
        ranking.unwrap()
    }

    /// The neighbours of an atom, the lowest first as in the tests of OPSIN.
    fn order(&self, atom: usize) -> Vec<usize> {
        let ranking = self.rank(atom);
        let Ranking::Sorted(places) = ranking else {
            panic!("{ranking:?}");
        };
        places
            .iter()
            .rev()
            .map(|place| self.number(*place))
            .collect()
    }

    fn centres(&self) -> Vec<(usize, CentreKind)> {
        let found = self.surroundings.centres(&mut budget()).unwrap();
        let numbered = found
            .iter()
            .map(|centre| (self.number(Place::Atom(centre.atom)), centre.kind));
        numbered.collect()
    }

    /// The ends of the double bonds with two sides.
    fn double_bonds(&self) -> Vec<[usize; 2]> {
        let fragment = self.shop.atom(self.atoms[0]).fragment();
        let bonds = self.shop.fragment(fragment).bonds().iter();
        let sided = bonds.filter(|bond| self.surroundings.has_sides(&self.shop, **bond));
        let ends = |bond| self.shop.bond(bond).ends();
        sided
            .map(|bond| ends(*bond).map(|end| self.number(Place::Atom(end))))
            .collect()
    }
}

/// `StereochemistryTest.testCIPpriority1` to `testCIPpriority15`, with `findStereoCentresNacetylleucine`.
#[test]
fn neighbours_have_the_order_of_opsin() {
    let steroid = "[H]OC2([H])(C([H])([H])C([H])([H])C3([H])(C4([H])(C([H])([H])C([H])([H])\
                   C1=C([H])C([H])([H])C([H])([H])C([H])([H])C1([H])C4([H])(C([H])([H])\
                   C([H])([H])C23(C([H])([H])[H])))))";
    let halogens = "C(O[H])([H])(C1([H])C([H])(F)C([H])(Cl)C([H])([H])C([H])(I)C1([H])([H]))\
                    C1([H])C([H])(F)C([H])(Br)C([H])([H])C([H])(Cl)C1([H])([H])";
    let cases: [(&str, usize, [usize; 4]); 21] = [
        ("C(Br)(F)([H])Cl", 1, [4, 3, 5, 2]),
        ("C([H])(C1CC1)(C1CCC1)O", 1, [2, 3, 6, 10]),
        ("C(N)(C1=CC(O)=CC=C1)([H])C2=CC=C(O)C=C2", 1, [10, 11, 3, 2]),
        ("C(N)(C1CC(O)CCC1)([H])C2CCC(O)CC2", 1, [10, 11, 3, 2]),
        (
            "C1([H])(C(=O)O[H])C([H])([H])SC([H])([H])N([H])1",
            1,
            [2, 3, 7, 14],
        ),
        (
            "C1([H])(O)C([H])(C([H])([H])[H])OC([H])([H])C([H])([H])C1([H])(O[H])",
            1,
            [2, 17, 4, 3],
        ),
        (steroid, 35, [36, 37, 13, 33]),
        // 6-phenyl-6,6a-dihydroisoindolo[2,1-a]quinazoline-5,11-dione at 6a.
        (
            "C1(=CC=CC2=C1N3C(C4=CC=CC=C4C3=O)N(C2=O)C5=CC=CC=C5)",
            8,
            [0, 9, 17, 7],
        ),
        ("C1(C=C)CC1C2=CC=CC=C2", 1, [0, 4, 2, 5]),
        (halogens, 1, [4, 5, 22, 2]),
        (CAGE, 1, [0, 2, 8, 9]),
        (CAGE, 4, [3, 11, 5, 10]),
        (CAGE, 5, [12, 4, 6, 9]),
        (CAGE, 7, [0, 13, 8, 6]),
        (CAGE, 8, [0, 16, 7, 1]),
        ("C1(C)(CCC(=O)N1)CCC(=O)NC(C)C", 1, [2, 3, 8, 7]),
        ("C(O)(C#CC)C1=CC=CC=C1", 1, [0, 6, 3, 2]),
        ("C(Cl)([2H])([3H])[H]", 1, [5, 3, 4, 2]),
        ("C([H])(O)(C(C(F)CCl)CCBr)C(C(F)CF)CCI", 1, [2, 12, 4, 3]),
        // N-acetylleucine
        ("CC(=O)NC(CC(C)C)C(=O)O", 5, [0, 6, 10, 4]),
        // Bromochlorofluoromethane
        ("C(F)(Cl)Br", 1, [0, 2, 3, 4]),
    ];
    for (text, atom, expected) in cases {
        assert_eq!(drawn(text).order(atom), expected, "{text} at {atom}");
    }
}

/// Cyclohexenyl against phenyl. Both have two branches that are alike in the third sphere. In the
/// fourth, the higher branch of cyclohexenyl has `(C,C,H)` and `(C,H,H)` and the one of phenyl
/// `(C,C,H)` and a copy. OPSIN reads both branches together and puts phenyl first.
#[test]
fn a_higher_branch_is_read_to_its_end_before_the_next_one() {
    let text = "C(O)(C1=CCCCC1C(C)C)C1=CC=CC=C1";
    assert_eq!(drawn(text).order(1), [0, 12, 3, 2]);
}

/// `StereochemistryTest.testCipUnassignable`: both ways around the ring are the same.
#[test]
fn equal_branches_have_no_order() {
    let ring = drawn("NC1(O)CCC(CCC2CCCCC2)CC1");
    assert_eq!(ring.rank(2), Ranking::Open(Unranked::LaterRules));
    // The middle of a ribaric acid, which rule 5 decides.
    let acid = drawn("OC(=O)C(O)C(O)C(O)C(=O)O");
    assert_eq!(acid.rank(6), Ranking::Open(Unranked::LaterRules));
}

/// P-92.3: the higher mass number comes first. An atom without one has its atomic weight, which
/// OPSIN puts below every isotope.
#[test]
fn isotopes_are_compared_with_the_atomic_weight() {
    assert_eq!(drawn("C(O)(C)[13C]([H])([H])[H]").order(1), [0, 3, 4, 2]);
    assert_eq!(drawn("C(O)(C)[11C]([H])([H])[H]").order(1), [0, 4, 3, 2]);
    let unclear = drawn("C(O)(C)[12C]([H])([H])[H]");
    assert_eq!(unclear.rank(1), Ranking::Open(Unranked::MassNumber));
}

/// The atoms that a double bond of an aromatic ring leads to depend on the drawing.
#[test]
fn an_order_never_depends_on_the_drawing_of_a_ring() {
    // Pyridin-2-yl against C(=NH)CH3: equal at the first look in one drawing, lower in the other.
    let one = drawn("C(O)(C1=NC=CC=C1)C(=N)C");
    let other = drawn("C(O)(C1N=CC=CC=1)C(=N)C");
    assert_eq!(one.rank(1), other.rank(1));
    // Toluene has no such trouble.
    let phenyl = drawn("C(O)(C1=CC=CC=C1)C");
    assert_eq!(phenyl.order(1), [0, 9, 3, 2]);
}

/// `findStereoCentresBromoChloroFluoroMethane`, `findStereoCentresNacetylleucine`,
/// `testFindPseudoAsymmetricCarbon1`, `testFindPseudoAsymmetricCarbon2`, and the molecules of
/// `testChiralAtomWhichBecomesAchiral`
#[test]
fn centres_are_found() {
    use CentreKind::{Dependent, Own};
    let cases: [(&str, &[(usize, CentreKind)]); 6] = [
        ("C(F)(Cl)Br", &[(1, Own)]),
        ("CC(=O)NC(CC(C)C)C(=O)O", &[(5, Own)]),
        ("OCC(O)C(O)C(O)CO", &[(3, Own), (7, Own), (5, Dependent)]),
        (
            "OCC(O)C(C(Cl)(Br)C)(C(Cl)(Br)C)C(O)CO",
            &[(3, Own), (6, Own), (10, Own), (14, Own), (5, Dependent)],
        ),
        ("CC(N)(N)C(=O)O", &[]),
        ("C1CC(C)CCC1C", &[]),
    ];
    for (text, expected) in cases {
        assert_eq!(drawn(text).centres(), expected, "{text}");
    }
}

/// `findStereoCentresBut2ene` and the molecule of `testChiralBondWhichBecomesAchiral`
#[test]
fn double_bonds_are_found() {
    let cases: [(&str, &[[usize; 2]]); 6] = [
        ("CC=CC", &[[2, 3]]),
        ("CC(C)=CC(=O)O", &[]),
        ("CC=NO", &[[2, 3]]),
        ("CC=[N+](C)C", &[]),
        ("CC=C=CC", &[]),
        ("C=CC", &[]),
    ];
    for (text, expected) in cases {
        assert_eq!(drawn(text).double_bonds(), expected, "{text}");
    }
}

fn first_atom(text: &str, question: fn(&Picture, super::picture::Spot) -> bool) -> bool {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, text);
    let picture = Picture::new(&shop, atoms.clone(), &mut budget()).unwrap();
    question(&picture, picture.spot(atoms[0]).unwrap())
}

/// `StereochemistryTest.testIsTetrahedral`
#[test]
fn tetrahedral_atoms_are_known() {
    let texts = "C(N)(O)(Cl)Br [Si](N)(O)(Cl)Br [Ge](N)(O)(Cl)Br [N+](N)(O)(Cl)Br \
                 [P+](N)(O)(Cl)Br [As+](N)(O)(Cl)Br [B-](N)(O)(Cl)Br [Sn](N)(O)(Cl)Br \
                 [N](=N)(O)(Cl)Br [P](=N)(O)(Cl)Br [S](=N)(=O)(Cl)Br [S+](=N)(O)(Cl)Br \
                 [S](=O)(Cl)Br [S+](O)(Cl)Br N1(C)(OS1) [Se](=N)(=O)(Cl)Br \
                 [Se+](=N)(O)(Cl)Br [Se](=O)(Cl)Br [Se+](O)(Cl)Br P(C)(O)Br";
    for text in texts.split_whitespace() {
        assert!(first_atom(text, is_tetrahedral), "{text}");
    }
    for text in ["N(C)(O)Br", "C(=O)(C)O", "[Fe](C)(O)(Cl)Br", "S(C)O"] {
        assert!(!first_atom(text, is_tetrahedral), "{text}");
    }
}

/// `StereochemistryTest.testAchiralDueToResonance` and `testAchiralDueToTautomerism`
#[test]
fn a_mobile_hydrogen_or_charge_makes_neighbours_alike() {
    let texts = "[S](=N)(=O)([O-])Br [S](=O)([O-])Br [S](=N)(=O)(O)Br [S](=O)(O)Br N([H])(CC)(C)";
    for text in texts.split_whitespace() {
        assert!(first_atom(text, has_mobile_neighbours), "{text}");
    }
    let texts = "[S](=S)([O-])Br C(N)([O-])(Cl)Br [S](=S)(O)Br C(N)(O)(Cl)Br N1(C)(OS1)";
    for text in texts.split_whitespace() {
        assert!(!first_atom(text, has_mobile_neighbours), "{text}");
    }
}

/// Dodecahedrane with three different neighbours. The ways through the cage are too many to walk,
/// so a question either ends early or ends the budget.
#[test]
fn a_cage_stays_inside_the_budget() {
    let mut shop = Workshop::default();
    // The text of the cage would need rings with two digits, so it is joined by hand.
    let atoms = draw(&mut shop, &format!("{}.O.S.C", ["C"; 20].join(".")));
    let outer = |number: usize| 15 + number % 5;
    let mut bonds = Vec::new();
    for number in 0..5 {
        bonds.push((number, (number + 1) % 5));
        bonds.push((number, 5 + number));
        bonds.push((5 + number, 10 + number));
        bonds.push((10 + number, 5 + (number + 1) % 5));
        bonds.push((10 + number, outer(number)));
        bonds.push((outer(number), outer(number + 1)));
    }
    bonds.extend([(0, 20), (7, 21), (18, 22)]);
    for (from, to) in bonds {
        let order = crate::molecule::BondOrder::Single;
        shop.add_bond(atoms[from], atoms[to], order).unwrap();
    }
    let limits = Limits {
        max_work: 20_000,
        ..Limits::default()
    };
    let mut budget = Budget::new(&limits);
    let surroundings = Surroundings::new(&shop, atoms.clone(), &mut budget).unwrap();
    for atom in &atoms[..20] {
        match surroundings.rank(*atom, None, &mut budget) {
            Ok(_) => {}
            Err(refusal) => {
                assert_eq!(refusal, Refusal::LimitReached(Limit::Work));
                return;
            }
        }
    }
}
