//! The terms on small molecules with known configurations, and the cases of OPSIN's
//! `StereochemistryTest` that need no whole name.

use super::descriptors::{Chirality, Sides, axial};
use super::faces::Face;
use super::output::configurations;
use super::ring_sides::{KnownPairs, Outcome, RingWord};
use super::survey::Survey;
use crate::fragment::atoms::{AtomId, BondId, Configuration, DoubleBondSides, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::symmetry::drawings::{budget, draw};
use crate::fragment::turns::turn_in_order;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{AtomIndex, BondOrder, Neighbour, Side, StereoGroup, Turn};
use crate::reading::Refusal;
use crate::tree::groups::FaceAtom;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{Axial, ChiralSymbol, CisTrans, DoubleBondSymbol, FaceSide};

const R: ChiralSymbol = ChiralSymbol::R;
const S: ChiralSymbol = ChiralSymbol::S;
/// `@` and `@@` of a SMILES text.
const AT: Turn = Turn::Anticlockwise;
const AT_AT: Turn = Turn::Clockwise;
/// The hydrogen and the lone pair in the lists of neighbours below.
const H: usize = 100;
const PAIR: usize = 101;

struct Drawn {
    shop: Workshop,
    atoms: Vec<AtomId>,
    fragment: FragmentId,
    survey: Survey,
}

/// A molecule whose atoms have their number in the text as a label, from 0.
fn drawn(text: &str) -> Drawn {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, text);
    for (number, atom) in atoms.iter().enumerate() {
        shop.add_locant(*atom, Locant::from_normal(&number.to_string()));
    }
    surveyed(shop, atoms)
}

fn surveyed(mut shop: Workshop, atoms: Vec<AtomId>) -> Drawn {
    let survey = Survey::new(&mut shop, &mut budget()).unwrap();
    Drawn {
        fragment: shop.atom(atoms[0]).fragment(),
        shop,
        atoms,
        survey,
    }
}

impl Drawn {
    fn chirality(&mut self, atom: usize, symbol: ChiralSymbol) -> Result<bool, Refusal> {
        let locant = Locant::from_normal(&atom.to_string());
        let wanted = Chirality {
            symbol,
            group: StereoGroup::Absolute,
        };
        let place = (self.fragment, Some(&locant));
        let survey = &mut self.survey;
        survey.set_chirality(&mut self.shop, place, wanted, &mut budget())
    }

    fn sides(&mut self, position: Option<&str>, wanted: Sides) -> Result<bool, Refusal> {
        let locant = position.map(Locant::from_normal);
        let place = (self.fragment, locant.as_ref());
        let survey = &mut self.survey;
        survey.set_sides(&mut self.shop, place, wanted, &mut budget())
    }

    fn ring(&mut self, word: CisTrans, known: KnownPairs) -> Result<Outcome, Refusal> {
        let wanted = RingWord {
            word,
            known,
            group: StereoGroup::Relative(1),
        };
        let survey = &mut self.survey;
        survey.set_ring_sides(&mut self.shop, self.fragment, wanted, &mut budget())
    }

    fn face(&mut self, position: &str, face: Face<'_>) -> Result<bool, Refusal> {
        let locant = Locant::from_normal(position);
        let place = (self.fragment, &locant);
        self.survey.set_face(&mut self.shop, place, face)
    }

    fn configuration(&self, atom: usize) -> Option<Configuration> {
        self.shop.atom(self.atoms[atom]).configuration
    }

    /// The turn at an atom, with its neighbours in this order.
    fn turn(&self, atom: usize, neighbours: [usize; 4]) -> Turn {
        let places = neighbours.map(|number| match number {
            H => Place::Hydrogen,
            PAIR => Place::LonePair,
            _ => Place::Atom(self.atoms[number]),
        });
        turn_in_order(&self.configuration(atom).unwrap(), places).unwrap()
    }

    fn bond(&self, from: usize, to: usize) -> BondId {
        let bond = self.shop.bond_between(self.atoms[from], self.atoms[to]);
        bond.unwrap()
    }

    /// The numbers of the four atoms along a double bond, and their sides.
    fn path(&self, from: usize, to: usize) -> Option<([usize; 4], Side)> {
        let DoubleBondSides { path, side } = self.shop.bond(self.bond(from, to)).configuration?;
        let number = |atom| self.atoms.iter().position(|own| *own == atom);
        Some((path.map(|atom| number(atom).unwrap_or(H)), side))
    }
}

/// The SMILES texts and labels were checked with the CIP labeller of `RDKit` 2026.09.3. The first
/// one is L-alanine.
#[test]
fn r_and_s_are_those_of_known_molecules() {
    let cases = [
        ("CC(N)C(=O)O", 1, S, [0, H, 2, 3], AT),
        ("NC(CS)C(=O)O", 1, R, [0, H, 2, 4], AT_AT),
        ("O=CC(O)CO", 2, R, [1, H, 3, 4], AT),
        ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", 10, S, [7, H, 11, 12], AT),
        ("CC1=CCC(CC1)C(=C)C", 4, R, [3, H, 5, 7], AT_AT),
        ("CS(=O)C1=CC=CC=C1", 1, S, [0, PAIR, 2, 3], AT),
        ("FC(Cl)(Br)[H]", 1, R, [0, 2, 3, 4], AT),
        ("CC([2H])([H])O", 1, R, [0, 2, 3, 4], AT),
        ("CP(CC)C1=CC=CC=C1", 1, R, [0, PAIR, 2, 4], AT),
        ("CC(O)CC", 1, S, [0, H, 2, 3], AT),
        ("C[N+](CC)(C1=CC=CC=C1)CC=C", 1, R, [0, 2, 4, 10], AT),
    ];
    for (text, atom, symbol, neighbours, turn) in cases {
        let mut one = drawn(text);
        assert_eq!(one.chirality(atom, symbol), Ok(true), "{text}");
        assert_eq!(one.turn(atom, neighbours), turn, "{text}");
        let mut other = drawn(text);
        let opposite = if symbol == R { S } else { R };
        assert_eq!(other.chirality(atom, opposite), Ok(true), "{text}");
        assert_ne!(other.turn(atom, neighbours), turn, "{text}");
    }
}

#[test]
fn a_term_without_a_position_takes_the_first_open_centre() {
    let mut one = drawn("OC(F)C(O)(Cl)C");
    let wanted = Chirality {
        symbol: R,
        group: StereoGroup::Racemic(3),
    };
    for expected in [true, true, false] {
        let place = (one.fragment, None);
        let survey = &mut one.survey;
        let found = survey.set_chirality(&mut one.shop, place, wanted, &mut budget());
        assert_eq!(found, Ok(expected));
    }
    let groups = [1, 3].map(|atom| one.configuration(atom).unwrap().group);
    assert_eq!(groups, [StereoGroup::Racemic(3); 2]);
    assert_eq!(one.chirality(1, S), Ok(false), "it has one already");
    assert_eq!(one.chirality(6, S), Ok(false), "no centre");
    assert_eq!(one.chirality(70, S), Ok(false), "no atom");
}

/// The centre 2 of ribitol has two branches that differ only in their configurations.
#[test]
fn an_order_by_later_rules_is_refused() {
    let mut ribitol = drawn("OCC(O)C(O)C(O)CO");
    assert_eq!(ribitol.chirality(2, R), Ok(true));
    assert_eq!(ribitol.chirality(6, S), Ok(true));
    let refused = ribitol.chirality(4, S);
    assert!(
        matches!(refused, Err(Refusal::NotCovered(_))),
        "{refused:?}"
    );
}

/// `applyStereochemistryLocantedZ`, `applyStereochemistryLocantedE`,
/// `applyStereochemistryUnlocantedZ`, `applyStereochemistryUnlocantedE`,
/// `applyStereochemistryCis` and `applyStereochemistryTrans`
#[test]
fn but_2_ene_has_all_its_terms() {
    let e = Sides::Symbol(DoubleBondSymbol::E);
    let z = Sides::Symbol(DoubleBondSymbol::Z);
    let cases = [
        (Some("1"), z, Side::Same),
        (Some("1"), e, Side::Opposite),
        (Some("1(2)"), e, Side::Opposite),
        (None, z, Side::Same),
        (None, e, Side::Opposite),
        (None, Sides::Word(CisTrans::Cis), Side::Same),
        (None, Sides::Word(CisTrans::Trans), Side::Opposite),
    ];
    for (position, term, side) in cases {
        let mut butene = drawn("CC=CC");
        assert_eq!(butene.sides(position, term), Ok(true));
        assert_eq!(butene.path(1, 2), Some(([0, 1, 2, 3], side)));
        assert_eq!(butene.sides(position, term), Ok(false), "used");
    }
    assert_eq!(drawn("CC=CC").sides(Some("0"), z), Ok(false));
    assert_eq!(drawn("CC=CC").sides(Some("0(1)"), z), Ok(false));
    assert_eq!(drawn("CC=C").sides(None, z), Ok(false));
    assert_eq!(drawn("C1CCCC=C1").sides(None, z), Ok(false), "a small ring");
}

/// `testCisTransUnambiguous` and `testCisTransAmbiguous`
#[test]
fn cis_and_trans_need_a_hydrogen_at_both_ends() {
    let cis = Sides::Word(CisTrans::Cis);
    assert_eq!(
        drawn("[H]C([H])([H])C([H])=C([H])C([H])([H])[H]").sides(None, cis),
        Ok(true)
    );
    let mut chloride = drawn("[H]C([H])([H])C(Cl)=C([H])C([H])([H])[H]");
    assert_eq!(chloride.sides(None, cis), Ok(false));
    assert_eq!(
        chloride.sides(None, Sides::Symbol(DoubleBondSymbol::Z)),
        Ok(true)
    );
    assert_eq!(chloride.path(4, 6), Some(([5, 4, 6, 8], Side::Same)));
}

/// An imine has nothing but its hydrogen at the nitrogen.
#[test]
fn the_hydrogen_of_an_imine_becomes_an_atom() {
    let mut imine = drawn("CC=N");
    assert_eq!(
        imine.sides(None, Sides::Symbol(DoubleBondSymbol::E)),
        Ok(true)
    );
    assert_eq!(imine.path(1, 2), Some(([0, 1, 2, H], Side::Opposite)));
    assert_eq!(imine.shop.fragment(imine.fragment).atoms().len(), 4);
    assert_eq!(imine.shop.substitutable_hydrogens(imine.atoms[2]), 0);
}

/// `StereochemistryHandler.sortInterFragmentBonds`
#[test]
fn a_double_bond_between_two_fragments_belongs_to_both() {
    for owner in [0, 1] {
        let mut shop = Workshop::default();
        let left = draw(&mut shop, "CC");
        let right = draw(&mut shop, "CC");
        shop.add_bond(left[1], right[0], BondOrder::Double).unwrap();
        let mut both = surveyed(shop, [left, right].concat());
        both.fragment = both.shop.atom(both.atoms[owner * 2]).fragment();
        assert_eq!(
            both.sides(None, Sides::Symbol(DoubleBondSymbol::Z)),
            Ok(true)
        );
        assert_eq!(both.path(1, 2), Some(([0, 1, 2, 3], Side::Same)));
    }
}

/// The labels were checked with `RDKit`. `trans-(1R,2R)-cyclohexane-1,2-diol` is in the corpus.
#[test]
fn cis_and_trans_agree_with_r_and_s_on_a_ring() {
    let cis = CisTrans::Cis;
    let trans = CisTrans::Trans;
    let cases = [
        ("C1CC(O)C(O)CC1", trans, [R, R]),
        ("C1CC(O)C(O)CC1", cis, [R, S]),
        ("C1CC(C)C(C)CC1", trans, [S, S]),
        ("C1CC(C)C(C)CC1", cis, [S, R]),
        ("C1CC(C)C(O)CC1", trans, [R, R]),
        ("C1CC(C)C(O)CC1", cis, [R, S]),
    ];
    for (text, word, [first, second]) in cases {
        let labelled = || {
            let mut ring = drawn(text);
            assert_eq!(ring.chirality(2, first), Ok(true));
            assert_eq!(ring.chirality(4, second), Ok(true));
            ring
        };
        let other = if word == cis { trans } else { cis };
        assert_eq!(labelled().ring(word, KnownPairs::Check), Ok(Outcome::Done));
        assert_eq!(
            labelled().ring(word, KnownPairs::Skip),
            Ok(Outcome::NotHere)
        );
        let refused = labelled().ring(other, KnownPairs::Check);
        assert!(
            matches!(refused, Err(Refusal::Contradiction(_))),
            "{refused:?}"
        );

        // One centre is known and the word gives the other one.
        let expected = labelled();
        let around = [3, H, 1, 4];
        for known in [2, 4] {
            let mut ring = drawn(text);
            let symbol = if known == 2 { first } else { second };
            assert_eq!(ring.chirality(known, symbol), Ok(true));
            assert_eq!(ring.ring(word, KnownPairs::Skip), Ok(Outcome::Done));
            assert_eq!(ring.turn(2, around), expected.turn(2, around));
            assert_eq!(ring.turn(4, [5, H, 2, 6]), expected.turn(4, [5, H, 2, 6]));
            assert_eq!(ring.configuration(2).unwrap().group, StereoGroup::Absolute);
        }
    }
}

#[test]
fn a_word_alone_tells_only_how_two_centres_relate() {
    let mut ring = drawn("CC1CCC(C)CC1");
    assert_eq!(
        ring.ring(CisTrans::Cis, KnownPairs::Skip),
        Ok(Outcome::Done)
    );
    // Both methyl groups are up: seen from them, the ways around the ring turn oppositely.
    let first = ring.turn(1, [0, H, 2, 7]);
    let second = ring.turn(4, [5, H, 3, 6]);
    assert_ne!(first, second);
    for atom in [1, 4] {
        assert_eq!(
            ring.configuration(atom).unwrap().group,
            StereoGroup::Relative(1)
        );
    }
    // `rejectMultipleCisTransDescriptorsForSameRingPair`
    assert_eq!(
        ring.ring(CisTrans::Cis, KnownPairs::Check),
        Ok(Outcome::NotHere)
    );
    assert_eq!(
        ring.ring(CisTrans::Trans, KnownPairs::Check),
        Ok(Outcome::NotHere)
    );
    // R and S do not fit it, because each centre depends on the other one.
    assert_eq!(drawn("CC1CCC(C)CC1").chirality(1, R), Ok(false));
}

#[test]
fn cis_and_trans_need_exactly_two_places() {
    let mut decalin = drawn("C1CCCC2C1CCCC2");
    assert_eq!(
        decalin.ring(CisTrans::Trans, KnownPairs::Skip),
        Ok(Outcome::Done)
    );
    assert_eq!(decalin.turn(4, [5, H, 3, 9]), decalin.turn(5, [4, H, 0, 6]));
    let mut three = drawn("CC1CC(C)CC(C)C1");
    assert_eq!(
        three.ring(CisTrans::Cis, KnownPairs::Skip),
        Ok(Outcome::NotHere)
    );
    let mut chain = drawn("CC(O)C(O)C");
    assert_eq!(
        chain.ring(CisTrans::Cis, KnownPairs::Skip),
        Ok(Outcome::NotHere)
    );
}

/// The ring of `testAmbiguousStereoTerm`, with smaller groups.
#[test]
fn cis_without_a_hydrogen_is_a_doubt() {
    let mut ring = drawn("N1CC(C=O)C(O)(C)CC1");
    let done = ring.ring(CisTrans::Trans, KnownPairs::Skip);
    assert!(matches!(done, Ok(Outcome::Unsure(_))), "{done:?}");
    // The hydrogen at 2 and the methyl group at 5 are the lower ones, and on opposite sides.
    assert_eq!(ring.turn(2, [3, H, 1, 5]), ring.turn(5, [6, 7, 8, 2]));
}

/// `applyCisTransToAlkeneWithFullyDefinedRingSubstituent`
#[test]
fn a_word_goes_to_the_double_bond_when_the_ring_is_known() {
    let text = "CC=CC1C(O)CCCC1";
    for symbol in [R, S] {
        let mut alkene = drawn(text);
        assert_eq!(alkene.chirality(3, R), Ok(true));
        assert_eq!(alkene.chirality(4, symbol), Ok(true));
        assert_eq!(
            alkene.ring(CisTrans::Cis, KnownPairs::Skip),
            Ok(Outcome::NotHere)
        );
        assert_eq!(alkene.sides(None, Sides::Word(CisTrans::Cis)), Ok(true));
        assert_eq!(alkene.path(1, 2), Some(([0, 1, 2, 3], Side::Same)));
    }
}

const STEROID: &str = "CC12CCC(O)CC1CCC1C2CCC2(C)C(=O)CCC12";
/// The labels of a steroid, in the order of the text.
const STEROID_LABELS: [&str; 21] = [
    "19", "10", "1", "2", "3", "O3", "4", "5", "6", "7", "8", "9", "11", "12", "13", "18", "17",
    "O17", "16", "15", "14",
];
/// The order of the table for `androst`.
const STEROID_ORDER: &str = "11/12/13/17/16/15/14/8/7/6/5/4/3/2/1/10/9";

fn steroid() -> Drawn {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, STEROID);
    for (atom, label) in atoms.iter().zip(STEROID_LABELS) {
        shop.add_locant(*atom, Locant::from_normal(label));
    }
    surveyed(shop, atoms)
}

/// Androsterone is (3R,5S,8R,9S,10S,13S,14S)-3-hydroxyandrostan-17-one, and has its hydroxy group
/// at 3 and its hydrogen at 5 on the alpha side.
#[test]
fn alpha_and_beta_agree_with_r_and_s_in_androsterone() {
    let order: Vec<_> = STEROID_ORDER.split('/').map(Locant::from_normal).collect();
    let order: Vec<_> = order.into_iter().map(FaceAtom::Locant).collect();
    let (alpha, beta) = (FaceSide::Alpha, FaceSide::Beta);
    let centres = [
        ("3", R, alpha),
        ("5", S, alpha),
        ("8", R, beta),
        ("9", S, alpha),
        ("10", S, beta),
        ("13", S, beta),
        ("14", S, alpha),
    ];
    for (label, symbol, side) in centres {
        let mut by_symbol = steroid();
        let locant = Locant::from_normal(label);
        let wanted = Chirality {
            symbol,
            group: StereoGroup::Absolute,
        };
        let place = (by_symbol.fragment, Some(&locant));
        let survey = &mut by_symbol.survey;
        let found = survey.set_chirality(&mut by_symbol.shop, place, wanted, &mut budget());
        assert_eq!(found, Ok(true), "{label}");

        let mut by_side = steroid();
        let face = |side| Face {
            side,
            order: &order,
            substituent: None,
        };
        assert_eq!(by_side.face(label, face(side)), Ok(true), "{label}");
        let atom = STEROID_LABELS.iter().position(|own| *own == label).unwrap();
        let expected = by_symbol.configuration(atom).unwrap();
        let found = by_side.configuration(atom).unwrap();
        assert_eq!(
            turn_in_order(&found, expected.neighbours),
            Some(expected.turn),
            "{label}"
        );

        // The same side again is right, and the other one is not.
        assert_eq!(by_side.face(label, face(side)), Ok(true));
        let other = if side == alpha { beta } else { alpha };
        let refused = by_side.face(label, face(other));
        assert!(
            matches!(refused, Err(Refusal::Contradiction(_))),
            "{refused:?}"
        );
        assert_eq!(by_side.face(label, face(FaceSide::Xi)), Ok(true));
        assert_eq!(by_side.configuration(atom), None);
    }
    let face = Face {
        side: alpha,
        order: &order,
        substituent: None,
    };
    assert_eq!(steroid().face("2", face), Ok(false), "no centre");
    let without = Face { order: &[], ..face };
    assert!(matches!(
        steroid().face("3", without),
        Err(Refusal::NotCovered(_))
    ));
}

/// The order of a sugar ends with an oxygen that has no label.
#[test]
fn an_oxygen_without_a_label_is_known_by_the_atom_after_it() {
    let turn = |last: FaceAtom, label: Option<&str>| {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "C1(C)CCCCO1");
        let labels = [
            Some("2"),
            Some("7"),
            Some("3"),
            Some("4"),
            Some("5"),
            Some("6"),
            label,
        ];
        for (atom, label) in atoms.iter().zip(labels) {
            if let Some(label) = label {
                shop.add_locant(*atom, Locant::from_normal(label));
            }
        }
        let mut ring = surveyed(shop, atoms);
        let labels = ["2", "3", "4", "5", "6"].map(Locant::from_normal);
        let mut order = labels.map(FaceAtom::Locant).to_vec();
        order.push(last);
        let face = Face {
            side: FaceSide::Alpha,
            order: &order,
            substituent: None,
        };
        assert_eq!(ring.face("2", face), Ok(true));
        ring.turn(0, [6, 1, H, 2])
    };
    let labelled = turn(FaceAtom::Locant(Locant::from_normal("1")), Some("1"));
    assert_eq!(labelled, Turn::Clockwise);
    assert_eq!(turn(FaceAtom::UnlabelledOxygen, None), labelled);
}

fn with_configuration(text: &str, atom: usize, places: [Place; 4]) -> Drawn {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, text);
    shop.atom_mut(atoms[atom]).configuration = Some(Configuration {
        neighbours: places.map(|place| match place {
            Place::Atom(_) | Place::LonePair => Place::Atom(atoms[0]),
            Place::Hydrogen | Place::DeoxyHydrogen => place,
        }),
        turn: Turn::Clockwise,
        group: StereoGroup::Absolute,
    });
    surveyed(shop, atoms)
}

/// `testChiralAtomWhichBecomesAchiral`: `alpha-amino-alanine`
#[test]
fn a_centre_with_two_equal_neighbours_is_forgotten() {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, "CC(N)(N)C(=O)O");
    let [methyl, amine, acid] = [0, 2, 4].map(|number| Place::Atom(atoms[number]));
    shop.atom_mut(atoms[1]).configuration = Some(Configuration {
        neighbours: [amine, Place::Hydrogen, acid, methyl],
        turn: Turn::Anticlockwise,
        group: StereoGroup::Absolute,
    });
    let mut one = surveyed(shop, atoms);
    let neighbours = one.configuration(1).unwrap().neighbours;
    assert_eq!(neighbours, [amine, Place::Atom(one.atoms[3]), acid, methyl]);
    one.survey.remove_redundant(&mut one.shop);
    assert_eq!(one.configuration(1), None);
}

/// `testChiralBondWhichBecomesAchiral`: `3-methylcrotonic acid`
#[test]
fn a_double_bond_with_equal_neighbours_is_forgotten() {
    for (text, stays) in [("CC(C)=CC(=O)O", false), ("CC([H])=CC(=O)O", true)] {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, text);
        let bond = shop.bond_between(atoms[1], atoms[3]).unwrap();
        shop.bond_mut(bond).configuration = Some(DoubleBondSides {
            path: [0, 1, 3, 4].map(|number| atoms[number]),
            side: Side::Opposite,
        });
        let mut acid = surveyed(shop, atoms);
        acid.survey.remove_redundant(&mut acid.shop);
        assert_eq!(acid.path(1, 3).is_some(), stays, "{text}");
    }
}

/// A sugar without a hydroxy group keeps a place for what stands there now.
#[test]
fn new_neighbours_take_the_places_of_hydrogens() {
    let mut shop = Workshop::default();
    let atoms = draw(&mut shop, "CC(Cl)(F)O");
    let [methyl, oxygen] = [0, 4].map(|number| Place::Atom(atoms[number]));
    shop.atom_mut(atoms[1]).configuration = Some(Configuration {
        neighbours: [methyl, Place::Hydrogen, Place::DeoxyHydrogen, oxygen],
        turn: Turn::Clockwise,
        group: StereoGroup::Absolute,
    });
    let one = surveyed(shop, atoms);
    let [chlorine, fluorine] = [2, 3].map(|number| Place::Atom(one.atoms[number]));
    let neighbours = one.configuration(1).unwrap().neighbours;
    assert_eq!(neighbours, [methyl, fluorine, chlorine, oxygen]);

    let deoxy = with_configuration(
        "CC",
        1,
        [
            Place::LonePair,
            Place::Hydrogen,
            Place::DeoxyHydrogen,
            Place::Hydrogen,
        ],
    );
    assert_eq!(deoxy.configuration(1), None, "a group with three hydrogens");
}

/// `testRacemicAndRelativeAxialStereoRejected`. OPSIN writes the others in an extension of SMILES.
#[test]
fn an_axis_is_refused() {
    let axes = [
        Axial::M,
        Axial::P,
        Axial::Ra,
        Axial::Sa,
        Axial::Rp,
        Axial::Sp,
    ];
    for symbol in axes {
        let Refusal::NotCovered(reason) = axial(symbol) else {
            panic!("{symbol:?}");
        };
        assert!(reason.contains(symbol.as_table()), "{reason}");
    }
}

#[test]
fn configurations_are_given_with_the_places_of_the_atoms() {
    let mut one = drawn("CC(O)C=CC");
    assert_eq!(one.chirality(1, S), Ok(true));
    assert_eq!(
        one.sides(None, Sides::Symbol(DoubleBondSymbol::E)),
        Ok(true)
    );
    let index = |atom| one.atoms.iter().position(|own| *own == atom).map(AtomIndex);
    let found = configurations(&one.shop, index).unwrap();
    let [centre] = &found.centres[..] else {
        panic!("{found:?}");
    };
    // The hydrogen first, then the hydroxy group, the double bond and the methyl group.
    let [oxygen, carbon, methyl] = [2, 3, 0].map(|atom| Neighbour::Atom(AtomIndex(atom)));
    assert_eq!(centre.atom, AtomIndex(1));
    assert_eq!(
        centre.neighbours,
        [Neighbour::Implicit, oxygen, carbon, methyl]
    );
    assert_eq!(centre.turn, Turn::Clockwise);
    let [double] = &found.double_bonds[..] else {
        panic!("{found:?}");
    };
    assert_eq!(double.path, [1, 3, 4, 5].map(AtomIndex));
    assert_eq!(double.side, Side::Opposite);
    configurations(&one.shop, |_| None).unwrap_err();

    // A configuration that no longer fits the atoms.
    one.shop.remove_atom(one.atoms[2]);
    let index = |atom| one.atoms.iter().position(|own| *own == atom).map(AtomIndex);
    let refused = configurations(&one.shop, index);
    assert!(
        matches!(refused, Err(Refusal::Contradiction(_))),
        "{refused:?}"
    );
}
