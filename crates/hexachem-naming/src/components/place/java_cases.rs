//! The cases of OPSIN's `ComponentProcessorTest`, on trees that are written by hand.

use super::handed::apply_to_amino_acid;
use super::moved_prefixes::give_to_group;
use crate::components::samples::budget;
use crate::draft::Draft;
use crate::fragment::atoms::Configuration;
use crate::fragment::fragments::FragmentKind;
use crate::fragment::turns::opposite;
use crate::molecule::{Element, StereoGroup};
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::terms::{Handed, LocantStyle, Multiplier, MultiplierKind, Subtraction};
use crate::tree::word_rules::{Word, WordKind};

fn group_of(kind: GroupKind, subkind: GroupSubkind) -> Part {
    let structure = Notation::new("N[C@@H](C)C");
    Part::Group(Box::new(Group::new(kind, subkind, structure)))
}

fn group(subkind: GroupSubkind) -> Part {
    group_of(GroupKind::SimpleGroup, subkind)
}

fn deoxy() -> Part {
    Part::Subtraction(Subtraction::Deoxy(Element::OXYGEN))
}

/// A word with these parts, and the parts.
fn word(units: Vec<(Part, Vec<Part>)>) -> (Draft, Vec<NodeId>) {
    let mut tree = Tree::new("a test");
    let word = Part::Word(Word {
        kind: WordKind::Full,
        is_salt: false,
    });
    let word = tree.append_new(Tree::root(), Node::added(word)).unwrap();
    let mut nodes = Vec::new();
    for (unit, inside) in units {
        let unit = tree.append_new(word, Node::added(unit)).unwrap();
        for part in inside {
            tree.append_new(unit, Node::added(part)).unwrap();
        }
        nodes.push(unit);
    }
    (Draft::new(tree), nodes)
}

fn child(draft: &Draft, unit: NodeId, place: usize) -> &Part {
    draft.tree.part(draft.tree.children(unit)[place])
}

/// `testSubtractiveWithNoGroupToAttachTo`
#[test]
fn a_subtraction_needs_a_group() {
    let (mut draft, units) = word(vec![(Part::Substituent, vec![deoxy()])]);
    let refusal = give_to_group(&mut draft, units[0]).unwrap_err();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal}");
}

/// `testSubtractiveWithBiochemicalToAttachTo`
#[test]
fn a_subtraction_goes_to_a_natural_compound() {
    let sugar = group(GroupSubkind::Biochemical);
    let (mut draft, units) = word(vec![
        (Part::Substituent, vec![deoxy()]),
        (Part::Root, vec![sugar]),
    ]);
    give_to_group(&mut draft, units[0]).unwrap();
    assert_eq!(draft.tree.parent(units[0]), None);
    assert_eq!(draft.tree.children(units[1]).len(), 2);
    assert_eq!(*child(&draft, units[1], 0), deoxy());
}

/// `testSubtractiveRightMostPreferred`
#[test]
fn a_subtraction_goes_to_the_last_of_two_groups() {
    let (mut draft, units) = word(vec![
        (Part::Substituent, vec![deoxy()]),
        (Part::Substituent, vec![group(GroupSubkind::SimpleGroup)]),
        (Part::Root, vec![group(GroupSubkind::Biochemical)]),
    ]);
    give_to_group(&mut draft, units[0]).unwrap();
    assert_eq!(draft.tree.parent(units[0]), None);
    assert_eq!(draft.tree.children(units[1]).len(), 1);
    assert_eq!(*child(&draft, units[2], 0), deoxy());
}

/// `testSubtractiveBiochemicalPreferredToRightMost`
#[test]
fn a_subtraction_prefers_a_natural_compound_to_the_last_group() {
    let (mut draft, units) = word(vec![
        (Part::Substituent, vec![deoxy()]),
        (Part::Substituent, vec![group(GroupSubkind::Biochemical)]),
        (Part::Root, vec![group(GroupSubkind::SimpleGroup)]),
    ]);
    give_to_group(&mut draft, units[0]).unwrap();
    assert_eq!(draft.tree.parent(units[0]), None);
    assert_eq!(draft.tree.children(units[2]).len(), 1);
    assert_eq!(draft.tree.children(units[1]).len(), 2);
    assert_eq!(*child(&draft, units[1], 0), deoxy());
}

/// `testSubtractiveWithMultiplierAndLocants`
#[test]
fn a_subtraction_takes_its_positions_and_multiplier_along() {
    let locants = Part::Locants {
        style: LocantStyle::Plain,
        at: Vec::new(),
    };
    let twice = Part::Multiplier(Multiplier {
        kind: MultiplierKind::Basic,
        count: 2,
    });
    let moved = vec![locants, twice, deoxy()];
    let (mut draft, units) = word(vec![
        (Part::Substituent, moved.clone()),
        (Part::Root, vec![group(GroupSubkind::Biochemical)]),
    ]);
    give_to_group(&mut draft, units[0]).unwrap();
    assert_eq!(draft.tree.parent(units[0]), None);
    assert_eq!(draft.tree.children(units[1]).len(), 4);
    for (place, part) in moved.iter().enumerate() {
        assert_eq!(child(&draft, units[1], place), part);
    }
}

/// What a term did with an acid.
struct Turned {
    is_used: bool,
    before: Option<Configuration>,
    after: Option<Configuration>,
}

fn turned(structure: &str, handed: Handed) -> Turned {
    let acid = group_of(GroupKind::AminoAcid, GroupSubkind::None);
    let (mut draft, units) = word(vec![(Part::Root, vec![acid])]);
    let acid = draft.tree.children(units[0])[0];
    let (kind, structure) = (FragmentKind::Other, Notation::new(structure));
    let shop = &mut draft.workshop;
    let fragment = draw::fragment(shop, kind, &structure, &Labels::None, &mut budget()).unwrap();
    draft.set_fragment(acid, fragment);
    let centre = draft.workshop.fragment(fragment).atoms()[1];
    let before = draft.workshop.atom(centre).configuration;
    let is_used = apply_to_amino_acid(&mut draft, acid, handed).unwrap();
    Turned {
        is_used,
        before,
        after: draft.workshop.atom(centre).configuration,
    }
}

const ALANINE: &str = "N[C@@H](C)C";

/// `testDLStereochemistryLOnAminoAcid`
#[test]
fn l_keeps_the_configuration_of_an_amino_acid() {
    let turned = turned(ALANINE, Handed::L);
    assert!(turned.is_used && turned.before.is_some());
    assert_eq!(turned.before, turned.after);
}

/// `testDLStereochemistryDOnAminoAcid`
#[test]
fn d_turns_the_configuration_of_an_amino_acid() {
    let turned = turned(ALANINE, Handed::D);
    assert!(turned.is_used);
    let before = turned.before.unwrap().turn;
    assert_eq!(turned.after.unwrap().turn, opposite(before));
}

/// `testDLStereochemistryDLOnAminoAcid`
#[test]
fn dl_makes_a_racemic_group_of_an_amino_acid() {
    let turned = turned(ALANINE, Handed::Dl);
    assert!(turned.is_used);
    assert_eq!(turned.after.unwrap().group, StereoGroup::Racemic(1));
}

/// `testDLStereochemistryDOnAchiralAminoAcid`
#[test]
fn d_is_not_used_for_an_amino_acid_without_a_centre() {
    let turned = turned("NC(C)C", Handed::D);
    assert!(!turned.is_used);
    assert_eq!((turned.before, turned.after), (None, None));
}
