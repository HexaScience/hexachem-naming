//! The cases of `SMILESFragmentBuilderTest` and `SSSRTest` of OPSIN, and some of our own.

use crate::budget::Budget;
use crate::fragment::atoms::{
    AtomId, AtomRole, Configuration, Conjugation, Place, Valence, WorkAtom, WorkElement,
};
use crate::fragment::fragments::{EndOrigin, Fragment, FragmentId, FragmentKind};
use crate::fragment::valence::OpenEnds;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element, Side, Turn};
use crate::notation::draw::fragment;
use crate::notation::labels::label_as_fused_ring;
use crate::options::Limits;
use crate::reading::{Limit, Refusal};
use crate::tree::groups::{Labels, Notation};

/// A text that was read. Atoms are named by their place in the text, from 0.
struct Drawn {
    shop: Workshop,
    id: FragmentId,
}

fn try_draw(text: &str, labels: &Labels) -> Result<Drawn, Refusal> {
    let mut shop = Workshop::default();
    let mut budget = Budget::new(&Limits::default());
    let kind = FragmentKind::Other;
    let id = fragment(&mut shop, kind, &Notation::new(text), labels, &mut budget)?;
    Ok(Drawn { shop, id })
}

fn draw(text: &str) -> Drawn {
    try_draw(text, &Labels::None).unwrap_or_else(|refusal| panic!("{text}: {refusal}"))
}

fn assert_refused(text: &str) {
    let refused = try_draw(text, &Labels::None).err();
    assert!(
        matches!(refused, Some(Refusal::Contradiction(_))),
        "{text}: {refused:?}"
    );
}

impl Drawn {
    fn fragment(&self) -> &Fragment {
        self.shop.fragment(self.id)
    }

    fn id(&self, place: usize) -> AtomId {
        self.fragment().atoms()[place]
    }

    fn atom(&self, place: usize) -> &WorkAtom {
        self.shop.atom(self.id(place))
    }

    fn places(&self, atoms: impl IntoIterator<Item = AtomId>) -> Vec<usize> {
        let place = |atom| self.fragment().atoms().iter().position(|own| *own == atom);
        atoms.into_iter().map(|atom| place(atom).unwrap()).collect()
    }

    fn symbols(&self) -> String {
        let atoms = self.fragment().atoms().iter();
        let symbols = atoms.map(|atom| match self.shop.atom(*atom).element {
            WorkElement::Known(element) => element.symbol(),
            WorkElement::Any => "*",
        });
        symbols.collect::<Vec<_>>().join(" ")
    }

    fn neighbours(&self, place: usize) -> Vec<usize> {
        self.places(self.shop.neighbours(self.id(place)))
    }

    fn order(&self, from: usize, to: usize) -> Option<BondOrder> {
        let bond = self.shop.bond_between(self.id(from), self.id(to))?;
        Some(self.shop.bond(bond).order)
    }

    fn orders(&self) -> Vec<BondOrder> {
        let bonds = self.fragment().bonds().iter();
        bonds.map(|bond| self.shop.bond(*bond).order).collect()
    }

    fn valence(&self, place: usize) -> i32 {
        self.shop.full_valence(self.id(place), OpenEnds::Counted)
    }

    fn centre(&self, place: usize) -> Configuration {
        self.atom(place).configuration.unwrap()
    }

    /// The configuration of a double bond, with the places of its path.
    fn sides(&self, from: usize, to: usize) -> Option<(Vec<usize>, Side)> {
        let bond = self.shop.bond_between(self.id(from), self.id(to)).unwrap();
        let sides = self.shop.bond(bond).configuration?;
        Some((self.places(sides.path), sides.side))
    }

    fn side(&self, from: usize, to: usize) -> Option<Side> {
        self.sides(from, to).map(|(_, side)| side)
    }

    fn labels(&self) -> Vec<String> {
        let atoms = self.fragment().atoms().iter();
        let labels = atoms.map(|atom| {
            let locants = self.shop.atom(*atom).locants().iter();
            locants.map(Locant::as_str).collect::<Vec<_>>().join(",")
        });
        labels.collect()
    }
}

/// `testBuild` and `testSimple1` to `testSimple5`
#[test]
fn chains_and_branches_keep_the_order_of_the_text() {
    assert_eq!(draw("C").symbols(), "C");
    assert_eq!(draw("CC").symbols(), "C C");
    let dioxide = draw("O=C=O");
    assert_eq!(dioxide.symbols(), "O C O");
    assert_eq!(dioxide.orders(), [BondOrder::Double; 2]);
    let cyanide = draw("C#N");
    assert_eq!(cyanide.symbols(), "C N");
    assert_eq!(cyanide.orders(), [BondOrder::Triple]);
    let amine = draw("CCN(CC)CC");
    assert_eq!(amine.symbols(), "C C N C C C C");
    assert_eq!(amine.neighbours(2), [1, 3, 5]);
    let acid = draw("CC(=O)O");
    assert_eq!(acid.symbols(), "C C O O");
    assert_eq!(acid.neighbours(1), [0, 2, 3]);
    assert_eq!(acid.order(1, 2), Some(BondOrder::Double));
}

/// `testSimple6` and `testSimple7`
#[test]
fn small_letters_wait_for_a_double_bond() {
    for (text, conjugation) in [
        ("C1CCCCC1", Conjugation::None),
        ("c1ccccc1", Conjugation::Pending),
    ] {
        let ring = draw(text);
        assert_eq!(ring.symbols(), "C C C C C C");
        for place in 0..6 {
            assert_eq!(ring.neighbours(place).len(), 2);
            assert_eq!(ring.atom(place).conjugation, conjugation);
            assert!(ring.atom(place).in_ring);
        }
    }
}

/// `testSimple8` to `testSimple11`
#[test]
fn parts_brackets_and_written_bonds_are_read() {
    let salt = draw("[I-].[Na+]");
    assert_eq!(salt.symbols(), "I Na");
    assert_eq!((salt.atom(0).charge, salt.atom(1).charge), (-1, 1));
    assert_eq!(salt.orders(), []);
    let acid = draw("(C(=O)O)");
    assert_eq!(acid.symbols(), "C O O");
    assert_eq!(acid.neighbours(0), [1, 2]);
    assert_eq!(draw("C-C-O").symbols(), "C C O");
    let halogens = draw("NC(Cl)(Br)C(=O)O");
    assert_eq!(halogens.symbols(), "N C Cl Br C O O");
}

/// `doublePositiveCharge1` to `doubleNegativeCharge2`, `noIsotopeSpecified`, `isotopeSpecified`
#[test]
fn charges_and_isotopes_are_read() {
    for (text, charge) in [("[C++]", 2), ("[C+2]", 2), ("[O--]", -2), ("[O-2]", -2)] {
        assert_eq!(draw(text).atom(0).charge, charge, "{text}");
    }
    assert_eq!(draw("[NH3]").atom(0).isotope, None);
    assert_eq!(draw("[15NH3]").atom(0).isotope, Some(15));
}

/// `unterminatedRingOpening` and `badlyFormedSMILE1` to `badlyFormedSMILE8`
#[test]
fn wrong_texts_of_opsin_are_refused() {
    for text in [
        "C1CC",
        "H5",
        "CH4",
        "13C",
        "C=#C",
        "C#=C",
        "F//C=C/F",
        "F/C=C/\\F",
        "F[C@@](Cl)Br",
    ] {
        assert_refused(text);
    }
}

/// OPSIN reads some of these, and stops with an error of Java at others.
#[test]
fn other_wrong_texts_are_refused() {
    for text in [
        "-",
        "==",
        "1",
        "C.1",
        "C(C",
        "CC)",
        "C(=)C",
        "C=.C",
        "C=(C)",
        "/C",
        "C%1C",
        "C%1",
        "C11",
        "C12CC12",
        "[C",
        "[]",
        "[13]",
        "[C+-]",
        "[C+300]",
        "[C+++-]",
        "[CHH]",
        "[CH@]C",
        "[C@@@H]",
        "[C|]",
        "[P|5|3]",
        "[Cx]",
        "[Xx]",
        "[b]",
        "[ca]",
        "si",
        "b",
        "q",
        "é",
        "C C",
        "[é]",
        "[N@H2]",
        "[fe]",
        "[se+2]",
        "N[P@](C)O",
        "C[C@](F)(Cl)(Br)I",
        "(C)-",
    ] {
        assert_refused(text);
    }
}

/// `ringClosureHandling1` to `ringClosureHandling4`, `ringSupportGreaterThan10`
#[test]
fn a_ring_bond_has_one_order() {
    for text in ["C=1CN1", "C1CN=1", "C=1CN=1"] {
        let ring = draw(text);
        assert_eq!(ring.symbols(), "C C N");
        assert_eq!(ring.order(0, 2), Some(BondOrder::Double), "{text}");
    }
    assert_refused("C#1CN=1");
    assert_eq!(draw("C%10CC%10").neighbours(0), [1, 2]);
    // The ring 10, and the ring 0.
    let spiro = draw("C%100CC%10CC0");
    assert_eq!(spiro.neighbours(0), [1, 2, 4]);
}

/// `hydrogenHandling1` to `hydrogenHandling12`
#[test]
fn written_hydrogens_give_the_valence_and_the_protons() {
    for (text, charge, protons, valence) in [
        ("[OH3+]", 1, 1, 3),
        ("[SH2]", 0, 0, 2),
        ("[SH4]", 0, 0, 4),
        ("[SH6]", 0, 0, 6),
        ("[SH3]", 0, 0, 3),
        ("[SH3+]", 1, 1, 3),
        ("[SH+]", 1, -1, 1),
        ("[SH3-]", -1, 1, 3),
        ("[SH-]", -1, -1, 1),
        ("[SH5+]", 1, 1, 5),
        ("[Li+]", 1, 0, 0),
    ] {
        let drawn = draw(text);
        let atom = drawn.atom(0);
        assert_eq!(drawn.symbols().split(' ').count(), 1, "{text}");
        assert_eq!((atom.charge, atom.protons), (charge, protons), "{text}");
        assert_eq!(drawn.valence(0), valence, "{text}");
    }
    let ethanol = draw("[CH3][CH2][OH]");
    for (place, valence) in [(0, 4), (1, 4), (2, 2)] {
        assert_eq!(ethanol.valence(place), valence);
        assert_eq!(ethanol.atom(place).protons, 0);
    }
    let valence = |text| draw(text).atom(0).valence;
    assert_eq!(valence("[SH4]"), Valence::AtLeast(4));
    assert_eq!(valence("[SH6]"), Valence::AtLeast(6));
    assert_eq!(valence("[SH3]"), Valence::AtLeast(3));
    assert_eq!(valence("[SH5+]"), Valence::Exactly(4));
}

/// `hydrogenHandling13`
#[test]
fn the_hydrogen_of_a_metal_is_an_atom() {
    let hydride = draw("[NaH]");
    assert_eq!(hydride.symbols(), "Na H");
    assert_eq!(hydride.neighbours(0), [1]);
    for place in 0..2 {
        let atom = hydride.atom(place);
        assert_eq!((atom.charge, atom.protons), (0, 0));
    }
    // They stand behind the other atoms, so that these keep their ranks and their labels.
    let two = try_draw("[ZnH]C", &Labels::Numeric).unwrap();
    assert_eq!(two.symbols(), "Zn C H");
    assert_eq!(two.labels(), ["1", "2", ""]);
}

/// `hydrogenHandling14` to `hydrogenHandling20`
#[test]
fn open_ends_count_as_bonds() {
    use BondOrder::{Double, Single, Triple};
    for (text, orders) in [
        ("-[SiH3]", vec![Single]),
        ("=[SiH2]", vec![Double]),
        ("#[SiH]", vec![Triple]),
        ("[SiH3]-", vec![Single]),
        ("[SiH2]=", vec![Double]),
        ("[SiH]#", vec![Triple]),
        ("=[Si]=", vec![Double, Double]),
    ] {
        let silicon = draw(text);
        assert_eq!(silicon.symbols(), "Si");
        assert_eq!(silicon.valence(0), 4, "{text}");
        assert_eq!(silicon.atom(0).protons, 0);
        let ends = &silicon.fragment().open_ends;
        let found: Vec<_> = ends.iter().map(|end| end.order).collect();
        assert_eq!(found, orders, "{text}");
        assert!(ends.iter().all(|end| end.origin == EndOrigin::Named));
    }
}

#[test]
fn the_last_open_end_is_outside_of_branches() {
    let bridge = draw("-CC(=O)-");
    let ends = bridge.fragment().open_ends.iter().map(|end| end.atom);
    assert_eq!(bridge.places(ends), [0, 1]);
}

/// `hydrogenHandling21`
#[test]
fn a_charged_atom_can_be_conjugated() {
    let pyrylium = draw("[o+]1ccccc1");
    for (place, protons, valence) in [(0, 1, 3), (1, 0, 4)] {
        let atom = pyrylium.atom(place);
        assert_eq!(atom.protons, protons);
        assert_eq!(atom.conjugation, Conjugation::Pending);
        assert_eq!(pyrylium.valence(place), valence);
    }
}

/// `indicatedHydrogen`
#[test]
fn a_hydrogen_in_a_conjugated_ring_is_noted() {
    let guanine = draw("Nc1[nH]c(=O)c2c(n1)nc[nH]2");
    assert_eq!(guanine.fragment().atoms().len(), 11);
    let indicated = guanine.fragment().indicated_hydrogens.clone();
    assert_eq!(guanine.places(indicated), [2, 10]);
    let noted = |text| draw(text).fragment().indicated_hydrogens.len();
    assert_eq!(noted("[cH]1cccc1"), 0);
    assert_eq!(noted("[cH2]1cccc1"), 1);
}

#[test]
fn additions_of_opsin_are_read() {
    let lambda = draw("[P|5]");
    assert_eq!(lambda.atom(0).valence, Valence::Exactly(5));
    assert_eq!(lambda.valence(0), 5);
    let isocyanide = draw("[N|4+]#[C-]");
    assert_eq!(isocyanide.atom(0).charge, 1);
    assert_eq!(isocyanide.atom(0).protons, 0);
    assert_eq!(isocyanide.valence(0), 4);
    let usual = draw("[SeH?]");
    assert_eq!(usual.atom(0).valence, Valence::Usual);
    assert_eq!(usual.valence(0), 2);
    let place = draw("[*]=O");
    assert_eq!(place.symbols(), "* O");
    let ring = draw("[te]1cccc1");
    assert_eq!(ring.symbols(), "Te C C C C");
    assert_eq!(ring.atom(0).conjugation, Conjugation::Pending);
    assert_eq!(draw("").symbols(), "");
}

/// `chiralityTest1` to `chiralityTest8`
#[test]
fn a_centre_has_its_neighbours_in_the_order_of_the_text() {
    use Place::{Hydrogen, LonePair};
    use Turn::{Anticlockwise, Clockwise};
    let check = |text: &str, centre: usize, turn: Turn, expected: [Result<usize, Place>; 4]| {
        let drawn = draw(text);
        let found = drawn.centre(centre);
        let expected = expected.map(|place| match place {
            Ok(place) => Place::Atom(drawn.id(place)),
            Err(place) => place,
        });
        assert_eq!(found.neighbours, expected, "{text}");
        assert_eq!(found.turn, turn, "{text}");
    };
    let beside = [Ok(0), Err(Hydrogen), Ok(2), Ok(3)];
    check("N[C@@H](F)C", 1, Clockwise, beside);
    check("N[C@H](F)C", 1, Anticlockwise, beside);
    let closed = [Err(Hydrogen), Ok(0), Ok(2), Ok(1)];
    check("C2.N1.F3.[C@@H]231", 3, Clockwise, closed);
    let opened = [Err(Hydrogen), Ok(1), Ok(3), Ok(2)];
    check("[C@@H]231.C2.N1.F3", 0, Clockwise, opened);
    let two = "[C@@H](Cl)1[C@H](C)(F).Br1";
    let first = [Err(Hydrogen), Ok(1), Ok(5), Ok(2)];
    check(two, 0, Clockwise, first);
    let second = [Ok(0), Err(Hydrogen), Ok(3), Ok(4)];
    check(two, 2, Anticlockwise, second);
    let full = [Ok(0), Ok(2), Ok(3), Ok(4)];
    check("I[C@@](Cl)(Br)F", 1, Clockwise, full);
    let behind_carbon = [Ok(0), Err(LonePair), Ok(2), Ok(3)];
    check("C[S@](N)=O", 1, Anticlockwise, behind_carbon);
    let at_the_start = [Err(LonePair), Ok(1), Ok(2), Ok(3)];
    check("[S@](C)(N)=O", 0, Anticlockwise, at_the_start);
    // OPSIN puts this lone pair behind the carbon, which turns the centre around.
    let ring_bond_only = [Err(LonePair), Ok(0), Ok(2), Ok(3)];
    check("C1.[S@]1(N)=O", 1, Anticlockwise, ring_bond_only);
}

#[test]
fn a_sugar_starts_where_its_hydroxy_group_was() {
    let sugar = draw("-[C@@H](O)C");
    let neighbours = sugar.centre(0).neighbours;
    let [oxygen, carbon] = [1, 2].map(|place| Place::Atom(sugar.id(place)));
    let expected = [Place::DeoxyHydrogen, Place::Hydrogen, oxygen, carbon];
    assert_eq!(neighbours, expected);
}

/// `testDoubleBondStereo1` to `testDoubleBondStereo6`
#[test]
fn slashes_place_a_double_bond() {
    use Side::{Opposite, Same};
    for (text, from, to, side) in [
        ("F/C=C/F", 1, 2, Opposite),
        ("F\\C=C/F", 1, 2, Same),
        ("C(/F)=C/F", 0, 2, Same),
        ("C(\\F)=C/F", 0, 2, Opposite),
        ("CC1=C/F.O\\1", 1, 2, Same),
        ("CC/1=C/F.O1", 1, 2, Same),
        ("CC1=C/F.O/1", 1, 2, Opposite),
    ] {
        assert_eq!(draw(text).side(from, to), Some(side), "{text}");
    }
}

/// `testDoubleBondMultiStereo1` to `testDoubleBondMultiStereo4`
#[test]
fn one_slash_can_serve_two_double_bonds() {
    use Side::{Opposite, Same};
    for (text, first, second) in [
        ("F/C=C/C=C/C", Some(Opposite), Some(Opposite)),
        ("F/C=C\\C=C/C", Some(Same), Some(Same)),
        ("F/C=C\\C=C\\C", Some(Same), Some(Opposite)),
        ("F/C=C\\C=CC", Some(Same), None),
    ] {
        let diene = draw(text);
        assert_eq!((diene.side(1, 2), diene.side(3, 4)), (first, second));
    }
}

/// `testDoubleBondNoela` to `testDoubleBondNoelg`
#[test]
fn a_slash_can_stand_at_a_ring_bond() {
    for text in ["C/C=C\\1/NC1", "C/C=C1/NC1", "C/C=C\\1/NC/1", "C/C=C1/NC/1"] {
        // The other neighbour of the ring would say the same with the other side.
        let sides = draw(text).sides(1, 2).unwrap();
        let expected = [
            (vec![0, 1, 2, 3], Side::Opposite),
            (vec![0, 1, 2, 4], Side::Same),
        ];
        assert!(expected.contains(&sides), "{text}: {sides:?}");
    }
    let opposite = Some((vec![0, 1, 2, 3], Side::Opposite));
    assert_eq!(draw("C/C=C1/NC1").sides(1, 2), opposite);
    // In the Java texts of the last two, `\1` is a control character and not a slash.
    for text in [
        "C/C=C\\1\\NC1",
        "C/C=C\u{1}NC\u{1}",
        "C/C=C\u{1}/NC\u{1}",
        "C/C=C\\1NC\\1",
        "C/C=C\\1/NC\\1",
    ] {
        assert_refused(text);
    }
}

/// `testDoubleBondCornerCase1` to `testDoubleBondCornerCase6`
#[test]
fn both_ends_of_a_ring_bond_have_to_agree() {
    let same = Some((vec![0, 2, 3, 4], Side::Same));
    assert_eq!(draw("C\\1NC1=C/C").sides(2, 3), same);
    assert_eq!(draw("C1NC/1=C/C").sides(2, 3), same);
    assert_refused("C/1=C/CCCCCC/1");
    assert_refused("C\\1=C/CCCCCC\\1");
    let ring = |side| Some((vec![7, 0, 1, 2], side));
    let trans = draw("C\\1=C/CCCCCC/1").sides(0, 1);
    assert_eq!(trans, ring(Side::Opposite));
    let cis = draw("C/1=C/CCCCCC\\1").sides(0, 1);
    assert_eq!(cis, ring(Side::Same));
}

#[test]
fn atoms_get_the_labels_of_the_table() {
    let numeric = try_draw("CCO", &Labels::Numeric).unwrap();
    assert_eq!(numeric.labels(), ["1", "2", "3"]);
    let locants = |labels: &[&str]| {
        labels
            .iter()
            .map(|text| Locant::from_normal(text))
            .collect()
    };
    let lists = vec![locants(&["1", "N"]), locants(&[]), locants(&["alpha"])];
    let listed = try_draw("NCC", &Labels::Listed(lists.clone())).unwrap();
    assert_eq!(listed.labels(), ["1,N", "", "alpha"]);
    let found = listed.shop.atom_at(listed.id, &Locant::from_normal("N"));
    assert_eq!(found, Some(listed.id(0)));
    try_draw("NC", &Labels::Listed(lists)).err().unwrap();
}

#[test]
fn a_fused_ring_has_letters_between_the_rings() {
    let naphthalene = try_draw("c1cccc2ccccc12", &Labels::FusedRing).unwrap();
    let expected = ["1", "2", "3", "4", "4a", "5", "6", "7", "8", "8a"];
    assert_eq!(naphthalene.labels(), expected);
    let indolizine = try_draw("c1ccn2ccccc12", &Labels::FusedRing).unwrap();
    let expected = ["1", "2", "3", "4", "5", "6", "7", "8", "8a"];
    assert_eq!(indolizine.labels(), expected);
}

#[test]
fn more_letters_than_the_alphabet_has_are_refused() {
    let mut row = draw(&format!("{}C", "C(C)".repeat(30)));
    let atoms = row.fragment().atoms().to_vec();
    let carbons: Vec<_> = atoms.iter().copied().skip(2).step_by(2).take(27).collect();
    label_as_fused_ring(&mut row.shop, &carbons[..26]).unwrap();
    label_as_fused_ring(&mut row.shop, &carbons).unwrap_err();
}

#[test]
fn the_atoms_of_a_suffix_are_marked() {
    let mut shop = Workshop::default();
    let mut budget = Budget::new(&Limits::default());
    let text = Notation::new("[*][ZnH]");
    let kind = FragmentKind::Suffix;
    let id = fragment(&mut shop, kind, &text, &Labels::None, &mut budget).unwrap();
    let atoms = shop.fragment(id).atoms();
    assert_eq!(atoms.len(), 3);
    for atom in atoms {
        assert_eq!(shop.atom(*atom).role, AtomRole::Suffix);
    }
}

#[test]
fn a_text_is_paid_for() {
    let refusal = |limits: Limits| {
        let mut shop = Workshop::default();
        let text = Notation::new("CCCC");
        let kind = FragmentKind::Other;
        let mut budget = Budget::new(&limits);
        fragment(&mut shop, kind, &text, &Labels::None, &mut budget)
    };
    let few_atoms = Limits {
        max_atoms: 3,
        ..Limits::default()
    };
    assert_eq!(refusal(few_atoms), Err(Refusal::LimitReached(Limit::Atoms)));
    let little_work = Limits {
        max_work: 3,
        ..Limits::default()
    };
    assert_eq!(
        refusal(little_work),
        Err(Refusal::LimitReached(Limit::Work))
    );
}

/// `SSSRTest.testFindSSSR`, with the texts of the tables
#[test]
fn the_smallest_rings_of_large_systems_are_found() {
    for (name, text, atoms, sizes) in [
        (
            "aceanthrene",
            "C1Cc2cccc3cc4ccccc4c1c23",
            16,
            vec![5, 6, 6, 6],
        ),
        (
            "violanthrene",
            "c1cccc2Cc3ccc4c5ccc6Cc7ccccc7c8ccc9c%10ccc%11c12.c3%11c4%10.c59c68",
            34,
            vec![6; 9],
        ),
    ] {
        let system = draw(text);
        assert_eq!(system.fragment().atoms().len(), atoms, "{name}");
        assert!((0..atoms).all(|place| system.atom(place).in_ring));
        let mut budget = Budget::new(&Limits::default());
        let rings = system.shop.smallest_rings(system.id, &mut budget).unwrap();
        let mut found: Vec<_> = rings.iter().map(|ring| ring.atoms().len()).collect();
        found.sort_unstable();
        assert_eq!(found, sizes, "{name}");
    }
}

#[test]
fn silicon_and_carbon_need_two_hydrogens_to_be_noted() {
    let ring = draw("[siH2]1cccc1");
    assert_eq!(ring.atom(0).element, Element::SILICON);
    assert_eq!(ring.fragment().indicated_hydrogens.len(), 1);
    let ring = draw("[siH]1ccccc1");
    assert_eq!(ring.fragment().indicated_hydrogens.len(), 0);
}

/// `SSSRTest.testFusedRingNumberingDependentOnSSSR`
///
/// The table text of coronene with one more ring. As in OPSIN, only the number of rings is sure:
/// with another order of the atoms, the search can end with the edge of the system as one ring.
#[test]
fn benzocoronene_has_eight_rings() {
    for text in [
        "c1%10c%11c2ccc3ccc4ccc5ccc6ccc71.c28c3c4c5c6c78.c%10ccc%11",
        "c1ccc2c(c1)c1ccc3ccc4ccc5ccc6ccc2c2c6c5c4c3c12",
    ] {
        let system = draw(text);
        assert_eq!(system.fragment().atoms().len(), 28);
        let mut budget = Budget::new(&Limits::default());
        let rings = system.shop.smallest_rings(system.id, &mut budget).unwrap();
        let sizes: Vec<_> = rings.iter().map(|ring| ring.atoms().len()).collect();
        assert_eq!(sizes.len(), 8, "{sizes:?}");
    }
}
