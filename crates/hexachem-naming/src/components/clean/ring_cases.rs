//! Rings that a name counts out.

use super::sample::{
    an, bonds, budget, chain, change, group, is_not_covered, is_refused, number, number_of, root,
};
use super::skeleton::{Skeleton, ring_number};
use crate::tree::arena::Node;
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait, Labels};
use crate::tree::part::Part;
use crate::tree::terms::{HydrocarbonRings, MultiplierKind};

fn alkane(length: usize) -> Node {
    chain("alk", &"C".repeat(length))
}

fn bicycle(rings: u16, descriptor: &str, length: usize) -> [Node; 4] {
    let rings = number_of(MultiplierKind::VonBaeyer, "poly", rings);
    [
        rings,
        Node::new(Part::WrittenBicycle, descriptor),
        alkane(length),
        an(),
    ]
}

fn spiro(spiros: u16, descriptor: &str, length: usize) -> Vec<Node> {
    let mut parts = Vec::new();
    if spiros > 1 {
        parts.push(number("poly", spiros));
    }
    parts.extend([
        Node::new(Part::WrittenSpiro, descriptor),
        alkane(length),
        an(),
    ]);
    parts
}

fn bonds_of(parts: impl IntoIterator<Item = Node>) -> String {
    let sample = root(parts).clean().unwrap();
    let ring = sample.group(&[0, 0]);
    assert_eq!(ring.kind, GroupKind::Ring);
    assert!(!ring.has(GroupTrait::Joiner));
    let (atoms, bonds) = bonds(ring.structure.as_str());
    format!("{atoms}: {bonds}")
}

#[test]
fn bicycles_are_numbered_around_the_main_ring() {
    let norbornane = "7: 1-2 1-6 1-7 2-3 3-4 4-5 4-7 5-6";
    assert_eq!(bonds_of(bicycle(2, "cyclo[2.2.1]", 7)), norbornane);
    let propellane = "6: 1-2 1-4 1-6 2-3 3-4 4-5 5-6";
    assert_eq!(bonds_of(bicycle(2, "cyclo[2.2.0]", 6)), propellane);
}

#[test]
fn secondary_bridges_have_many_spellings() {
    let adamantane = "10: 1-2 1-8 1-9 2-3 3-4 3-10 4-5 5-6 5-9 6-7 7-8 7-10";
    let spellings = [
        "cyclo[3.3.1.1^3,7]",
        "cyclo[3.3.1.13,7]",
        "cyclo[3.3.1.1~3,7~]",
        "cyclo[3.3.1.1(3,7)]",
        "cyclo[3.3.1.1^7,3]",
    ];
    for text in spellings {
        assert_eq!(bonds_of(bicycle(3, text, 10)), adamantane, "{text}");
    }
    // A bridge without atoms: prismane is `tetracyclo[2.2.0.0^2,6.0^3,5]hexane`.
    let prismane = "6: 1-2 1-4 1-6 2-3 2-6 3-4 3-5 4-5 5-6";
    let parts = bicycle(4, "cyclo[2.2.0.0^2,6.0^3,5]", 6);
    assert_eq!(bonds_of(parts), prismane);
}

/// Rule VB-8.4: the bridge at the highest atoms has the lowest numbers.
#[test]
fn bridges_are_numbered_from_the_highest_atom_down() {
    let parts = bicycle(4, "cyclo[5.5.1.1^3,11.1^5,9]", 15);
    let bonds = bonds_of(parts);
    assert!(
        bonds.contains(" 3-14 ") && bonds.contains(" 11-14"),
        "{bonds}"
    );
    assert!(
        bonds.contains(" 5-15 ") && bonds.contains(" 9-15"),
        "{bonds}"
    );
}

/// Rule VB-8.3: a bridge that ends on another one comes after it.
#[test]
fn a_bridge_may_end_on_another() {
    let parts = bicycle(4, "cyclo[4.4.2.2^2,5.1^14,8]", 15);
    let bonds = bonds_of(parts);
    assert!(bonds.contains(" 14-15"), "{bonds}");
    assert!(bonds.contains(" 8-15"), "{bonds}");
    assert!(is_refused(root(bicycle(3, "cyclo[2.2.1.1^2,20]", 8))));
}

#[test]
fn a_bicycle_that_does_not_add_up_is_refused() {
    // The atoms, the rings, a missing bridgehead, and a bridge that is there twice.
    assert!(is_refused(root(bicycle(2, "cyclo[2.2.1]", 8))));
    assert!(is_refused(root(bicycle(3, "cyclo[2.2.1]", 7))));
    assert!(is_refused(root(bicycle(3, "cyclo[2.2.1.0^2,9]", 7))));
    assert!(is_refused(root(bicycle(3, "cyclo[2.2.0.0^1,4]", 6))));
    assert!(root(bicycle(2, "cyclo[2.2]", 6)).clean().is_err());
}

#[test]
fn spiro_rings_follow_their_descriptor() {
    let spirodecane = "10: 1-2 1-5 2-3 3-4 4-5 5-6 5-10 6-7 7-8 8-9 9-10";
    assert_eq!(bonds_of(spiro(1, "spiro[4.5]", 10)), spirodecane);
    let dispiro = "14: 1-2 1-5 2-3 3-4 4-5 5-6 5-14 6-7 7-8 8-9 8-12 8-13 9-10 10-11 11-12 13-14";
    // With signs, without superscripts, and with superscripts that lost their sign.
    for text in ["spiro[4.2.4^8.2^5]", "spiro[4.2.4.2]", "spiro[4.2.48.25]"] {
        assert_eq!(bonds_of(spiro(2, text, 14)), dispiro, "{text}");
    }
}

/// `trispiro[2.2.2^6.2.2^11.2^3]pentadecane` of rule P-24.2.3.
#[test]
fn a_spiro_system_may_branch() {
    let expected = "15: 1-2 1-3 2-3 3-4 3-15 4-5 5-6 6-7 6-8 6-9 7-8 9-10 10-11 11-12 11-13 \
                    11-14 12-13 14-15";
    for text in ["spiro[2.2.2^6.2.2^11.2^3]", "spiro[2.2.26.2.211.23]"] {
        assert_eq!(bonds_of(spiro(3, text, 15)), expected, "{text}");
    }
}

#[test]
fn a_spiro_system_that_does_not_close_is_refused() {
    assert!(is_refused(root(spiro(1, "spiro[4.5]", 11))));
    assert!(is_refused(root(spiro(2, "spiro[4.5]", 11))));
    assert!(is_refused(root(spiro(2, "spiro[4.2.4^7.2^5]", 14))));
    let silicon = chain("trisiloxan", "[SiH?]O[SiH?]O[SiH?]");
    let parts = [Node::new(Part::WrittenSpiro, "spiro[2.2]"), silicon];
    assert!(is_not_covered(root(parts)));
}

#[test]
fn cyclo_joins_the_ends_of_a_chain() {
    let cyclo = || Node::new(Part::Cyclo, "cyclo");
    let hexane = root([cyclo(), alkane(6), an()]).clean().unwrap();
    assert_eq!(
        bonds(hexane.structure(&[0, 0])).1,
        "1-2 1-6 2-3 3-4 4-5 5-6"
    );
    let Labels::Listed(labels) = &hexane.group(&[0, 0]).labels else {
        panic!("a ring of six has listed labels");
    };
    assert_eq!(super::sample::listed(&labels[1]), "2,ortho");
    let siloxane = chain("disilox", "[SiH?]O[SiH?]O");
    let siloxane = root([cyclo(), siloxane]).clean().unwrap();
    assert_eq!(bonds(siloxane.structure(&[0, 0])).1, "1-2 1-4 2-3 3-4");
    assert!(is_refused(root([cyclo(), alkane(2)])));
    assert!(is_not_covered(root([cyclo(), chain("isobut", "CC(C)C")])));
}

fn family(family: HydrocarbonRings, count: u16) -> String {
    let parts = [
        number("n", count),
        Node::new(Part::HydrocarbonRings(family), "en"),
    ];
    let sample = root(parts).clean().unwrap();
    let ring = sample.group(&[0, 0]);
    assert_eq!(ring.labels, Labels::FusedRing);
    ring.structure.as_str().to_owned()
}

/// The texts were compared with the compounds of the names in `RDKit`.
#[test]
fn hydrocarbon_families_count_their_rings() {
    use HydrocarbonRings::{Acene, Alene, Aphene, Helicene, Naphthylene, Phenylene};

    let cases = [
        (Acene, 4, "c1cccc2cc3cc4ccccc4cc3cc12"),
        (Acene, 5, "c1cccc2cc3cc4cc5ccccc5cc4cc3cc12"),
        (Aphene, 4, "c1cccc2ccc3cc4ccccc4cc3c12"),
        (Aphene, 5, "c1cccc2cc3ccc4cc5ccccc5cc4c3cc12"),
        (Alene, 5, "c1ccc2cccc12"),
        (Alene, 7, "c1ccccc2cccccc12"),
        (Phenylene, 2, "c1cccc2c3ccccc3c12"),
        (Phenylene, 3, "c1cccc2c3ccccc3c3ccccc3c12"),
        (
            Naphthylene,
            3,
            "c1cccc2cc3c4cc5ccccc5cc4c4cc5ccccc5cc4c3cc12",
        ),
        (Helicene, 6, "c1cccc2ccc3ccc4ccc5ccc6ccccc6c5c4c3c12"),
    ];
    for (of, count, expected) in cases {
        assert_eq!(family(of, count), expected, "{of:?} {count}");
    }
}

#[test]
fn a_family_has_a_smallest_and_a_largest_member() {
    let rings = |count| {
        let ring = Node::new(Part::HydrocarbonRings(HydrocarbonRings::Acene), "acen");
        root([number("n", count), ring])
    };
    assert!(is_refused(rings(3)));
    // The rings of a long acene are all open in the middle of its text.
    rings(99).clean().unwrap();
    assert!(is_not_covered(rings(101)));
    let alone = Node::new(Part::HydrocarbonRings(HydrocarbonRings::Acene), "acen");
    assert!(is_refused(root([alone])));
}

#[test]
fn an_annulene_has_its_number_in_brackets() {
    let annulene = |text| root([Node::new(Part::Annulen, text)]);
    let ring = annulene("[10]annulen").clean().unwrap();
    assert_eq!(ring.structure(&[0, 0]), "c1ccccccccc1");
    let ring = annulene("[12]annulyn").clean().unwrap();
    assert_eq!(ring.structure(&[0, 0]), "C1#Ccccccccccc1");
    assert!(is_refused(annulene("[2]annulen")));
    // The limits of a name stop this one, not the memory of the computer.
    assert!(annulene("[4000000000]annulen").clean().is_err());
}

#[test]
fn a_phane_has_an_atom_for_each_node() {
    let phane = || group(GroupKind::Chain, GroupSubkind::Phane, ["phan", ""]);
    let phane = || change(phane(), |phane| phane.labels = Labels::Numeric);
    let sample = root([number("hepta", 7), phane()]).clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "CCCCCCC");
    assert!(is_refused(root([phane()])));
    assert!(is_refused(root([number("mono", 1), phane()])));
}

#[test]
fn a_ring_number_is_free_again_behind_its_atom() {
    let atoms = |count| vec!["C".into(); count];
    // A row of triangles needs two numbers in turn.
    let mut row = Skeleton::new(atoms(5));
    for (one, other) in [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2), (2, 4)] {
        row.bond(one, other);
    }
    let text = row.write(&mut budget()).unwrap();
    assert_eq!(text.as_str(), "C1CC12CC2");
    // Atoms that are not bonded to the one before start a new part.
    let mut open = Skeleton::new(atoms(4));
    for (one, other) in [(0, 1), (0, 2), (2, 3), (1, 3)] {
        open.bond(one, other);
    }
    let text = open.write(&mut budget()).unwrap();
    assert_eq!(bonds(text.as_str()).1, "1-2 1-3 2-4 3-4");
}

#[test]
fn a_ring_number_has_two_digits_at_most() {
    assert_eq!(ring_number(9).unwrap(), "9");
    assert_eq!(ring_number(10).unwrap(), "%10");
    assert_eq!(ring_number(99).unwrap(), "%99");
    ring_number(100).unwrap_err();
    let nested = |rings: usize| {
        let mut ladder = Skeleton::new(vec!["C".into(); 2 * rings + 2]);
        for atom in 1..ladder.len() {
            ladder.bond(atom - 1, atom);
        }
        for ring in 0..rings {
            ladder.bond(ring, 2 * rings + 1 - ring);
        }
        ladder.write(&mut budget())
    };
    let text = nested(99).unwrap();
    assert!(text.as_str().contains("%99") && !text.as_str().contains("%100"));
    assert_eq!(bonds(text.as_str()).1.split(' ').count(), 199 + 99);
    nested(100).unwrap_err();
}
