//! Chains, replacements with their number of bonds, positions and brackets.

use super::sample::{
    Sample, an, chain, en, group, is_not_covered, is_refused, listed, number, number_of, read,
    ring, root, simple, substituent, suffix, written,
};
use crate::reading::Refusal;
use crate::tree::arena::Node;
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::suffix_names::SuffixName;
use crate::tree::terms::{AlkaneShape, Heteroatom, MultiplierKind};
use crate::tree::word_rules::WordRule;

fn count(text: &str, count: u16) -> Node {
    Node::new(Part::AlkaneCount(count), text)
}

fn yl() -> Node {
    suffix("yl", SuffixName::Yl)
}

fn atom(text: &str, structure: &str) -> Node {
    let atom = Heteroatom {
        structure: Notation::new(structure),
        lambda: None,
    };
    Node::new(Part::Heteroatom(atom), text)
}

fn hetero_stem(text: &str, structure: &str) -> Node {
    group(
        GroupKind::Chain,
        GroupSubkind::HeteroStem,
        [text, structure],
    )
}

#[test]
fn the_numbers_of_a_chain_are_added() {
    let sample = root([count("do", 2), count("dec", 10), an()])
        .clean()
        .unwrap();
    assert_eq!(sample.texts(&[0]), ["dodec", "an"]);
    assert_eq!(sample.structure(&[0, 0]), "C".repeat(12));
    assert_eq!(sample.group(&[0, 0]).labels, Labels::Numeric);
}

#[test]
fn words_in_front_of_a_chain_branch_it() {
    let shaped = |shape, text, length| {
        let shape = Node::new(Part::AlkaneShape(shape), text);
        substituent([shape, count("alk", length), yl()])
    };
    let cases = [
        (Some(AlkaneShape::Iso), "iso", 3, "C(C)C"),
        (Some(AlkaneShape::Iso), "iso", 5, "CCC(C)C"),
        (Some(AlkaneShape::Secondary), "sec-", 4, "C(C)CC"),
        (Some(AlkaneShape::Tertiary), "tert-", 4, "C(C)(C)C"),
        (Some(AlkaneShape::Tertiary), "tert-", 8, "C(C)(C)CC(C)(C)C"),
        (Some(AlkaneShape::Neo), "neo", 5, "CC(C)(C)C"),
        (None, "i-", 4, "CC(C)C"),
        (None, "s-", 4, "C(C)CC"),
        (None, "n-", 4, "CCCC"),
    ];
    for (shape, text, length, expected) in cases {
        let sample = shaped(shape, text, length).clean().unwrap();
        assert_eq!(sample.structure(&[0, 0]), expected, "{text}{length}");
        let is_branched = expected.contains('(');
        assert_eq!(sample.group(&[0, 0]).has(GroupTrait::Joiner), !is_branched);
    }
    assert!(is_refused(shaped(Some(AlkaneShape::Tertiary), "tert-", 3)));
    assert!(is_refused(shaped(Some(AlkaneShape::Tertiary), "tert-", 9)));
    assert!(is_refused(shaped(Some(AlkaneShape::Neo), "neo", 4)));
    // The `n` of `n-methyl` is the position N.
    let methyl = shaped(None, "n-", 1).clean().unwrap();
    assert_eq!(methyl.texts(&[0]), ["N", "alk", "yl"]);
}

#[test]
fn a_number_repeats_an_atom_other_than_carbon() {
    let sample = root([number("tetra", 4), hetero_stem("phosph", "P"), an()]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["phosph", "an"]);
    assert_eq!(sample.structure(&[0, 0]), "PPPP");
    // `1,2-disulfanylpropane` has two groups.
    let parts = [
        written("1,2-"),
        number("di", 2),
        hetero_stem("sulfan", "S"),
        yl(),
    ];
    let sample = substituent(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["1,2", "di", "sulfan", "yl"]);
    assert_eq!(sample.structure(&[0, 2]), "S");
    // Diborane has bonds that no such chain has.
    let borane = root([number("di", 2), hetero_stem("bor", "B"), an()]);
    assert!(is_not_covered(borane));
}

#[test]
fn two_elements_in_turn_make_a_chain() {
    let parts = || {
        [
            number("tri", 3),
            atom("sil", "[SiH4]"),
            atom("ox", "O"),
            an(),
        ]
    };
    let sample = root(parts()).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["trisilox", "an"]);
    assert_eq!(sample.structure(&[0, 0]), "[SiH?]O[SiH?]O[SiH?]");
    assert_eq!(sample.group(&[0, 0]).subkind, GroupSubkind::HeteroStem);
    // `cyclotrisiloxane` has as many atoms of oxygen as of silicon.
    let cyclo = Node::new(Part::Cyclo, "cyclo");
    let sample = root([cyclo].into_iter().chain(parts())).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["trisilox", "an"]);
    assert_eq!(sample.group(&[0, 0]).kind, GroupKind::Ring);
    assert_eq!(sample.structure(&[0, 0]), "O1[SiH?]O[SiH?]O[SiH?]1");
}

/// `ComponentGenerator.checkForAmbiguityWithHWring`,
/// `ComponentGenerator.checkForAmbiguityWithHeterogenousHydride`
#[test]
fn the_order_of_elements_tells_a_ring_from_a_chain() {
    let ending = || {
        let texts = ["an", "[an]"];
        group(GroupKind::Ring, GroupSubkind::HantzschWidman, texts)
    };
    // `dithiaz-ane` as a chain of S and N is meant as a ring only with N, S, so it stays.
    let sulfur_first = [number("di", 2), atom("thi", "S"), atom("az", "N"), an()];
    root(sulfur_first).clean().unwrap();
    let ring_order = [number("di", 2), atom("ox", "O"), atom("thi", "S"), an()];
    assert!(is_refused(root(ring_order)));
    let chain_order = || [number("di", 2), atom("az", "N"), atom("ox", "O"), ending()];
    assert!(is_refused(root(chain_order())));
    // Each atom has its position, so a ring is meant.
    let with_positions = [read("1,3,2")].into_iter().chain(chain_order());
    root(with_positions).clean().unwrap();
    let unknown = [
        number("di", 2),
        atom("xenon", "[Xe]"),
        atom("ox", "O"),
        an(),
    ];
    assert!(is_not_covered(root(unknown)));
}

fn lambda(text: &str) -> Node {
    Node::new(Part::WrittenLambda, text)
}

fn bonds_of(node: &Node) -> (String, Option<u8>) {
    let bonds = if let Part::Heteroatom(atom) = &node.part {
        atom.lambda
    } else if let Part::Lambda(bonds) = &node.part {
        Some(*bonds)
    } else {
        panic!("{:?} has no number of bonds", node.part)
    };
    (listed(&node.locants), bonds)
}

#[test]
fn lambda_gives_an_atom_its_number_of_bonds() {
    let six = || {
        let texts = ["in", "[in]"];
        group(GroupKind::Ring, GroupSubkind::HantzschWidman, texts)
    };
    let parts = [
        lambda("1lambda4,3-"),
        atom("thia", "S"),
        atom("az", "N"),
        six(),
    ];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["thia", "az", "in"]);
    assert_eq!(bonds_of(sample.node(&[0, 0])), ("1".into(), Some(4)));
    assert_eq!(bonds_of(sample.node(&[0, 1])), ("3".into(), None));
    // `1lambda^4^,3-dithiin`: a part for each atom.
    let parts = [
        lambda("1LAMBDA^4^,3-"),
        number("di", 2),
        atom("thi", "S"),
        six(),
    ];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["thi", "thi", "in"]);
    assert_eq!(bonds_of(sample.node(&[0, 0])), ("1".into(), Some(4)));
    assert_eq!(bonds_of(sample.node(&[0, 1])), ("3".into(), None));
}

#[test]
fn lambda_in_front_of_a_group_is_a_part() {
    let sample = root([lambda("lambda5-"), hetero_stem("phosph", "P"), an()]);
    let sample = sample.clean().unwrap();
    assert_eq!(bonds_of(sample.node(&[0, 0])), (String::new(), Some(5)));
    assert_eq!(sample.texts(&[0]), ["", "phosph", "an"]);
    // A position without a number of bonds says nothing about one group.
    let parts = [lambda("1lambda5,2-"), hetero_stem("phosph", "P"), an()];
    assert!(is_refused(root(parts)));
    // In `1lambda4,3-benzothiazole` they are also the positions of the whole system.
    let benzo = simple("benzo", "c1ccccc1");
    let parts = [lambda("1lambda4,3-"), benzo, ring()];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["", "1,3", "benzo", "benzen"]);
    assert_eq!(bonds_of(sample.node(&[0, 0])), ("1".into(), Some(4)));
}

/// Package K takes the side of a sugar from its position.
#[test]
fn alpha_in_front_of_a_sugar_stays_a_position() {
    let sugar = group(
        GroupKind::Carbohydrate,
        GroupSubkind::Ring,
        ["glucose", "C"],
    );
    let sample = root([written("Alpha-"), sugar]).clean().unwrap();
    let positions = &sample.node(&[0, 0]).part;
    assert!(matches!(positions, Part::Locants { at, .. } if listed(at) == "alpha"));
}

#[test]
fn hydrogens_and_relative_positions_are_read() {
    let hydrogens = Node::new(Part::WrittenHydrogens, "1H,3H-");
    let sample = root([hydrogens, ring()]).clean().unwrap();
    let place = |place| listed(&sample.node(&[0, place]).locants);
    assert_eq!([place(0), place(1)], ["1", "3"]);
    assert_eq!(sample.node(&[0, 0]).part, Part::IndicatedHydrogen);
    let para = |parts: Vec<Node>| {
        let para = Node::new(Part::OrthoMetaPara, "p-");
        let sample = substituent([para].into_iter().chain(parts));
        sample.clean().unwrap().texts(&[0])[0].clone()
    };
    assert_eq!(
        para(vec![number("di", 2), chain("meth", "C"), yl()]),
        "1,para"
    );
    assert_eq!(para(vec![chain("meth", "C"), yl()]), "para");
}

fn open() -> Node {
    Node::new(Part::OpenBracket, "(")
}

fn close() -> Node {
    Node::new(Part::CloseBracket, ")")
}

#[test]
fn brackets_hold_the_parts_between_them() {
    // `di(2-(ethyl)propyl)benzene`
    let sample = Sample::new(WordRule::Simple)
        .with(
            Part::Substituent,
            [
                number("di", 2),
                open(),
                written("2-"),
                open(),
                chain("eth", "CC"),
                yl(),
                close(),
            ],
        )
        .with(Part::Substituent, [chain("prop", "CCC"), yl(), close()])
        .with(Part::Root, [ring()]);
    let sample = sample.clean().unwrap();
    let written = Part::Bracket(BracketOrigin::Written);
    assert_eq!(sample.node(&[0]).part, written);
    assert_eq!(sample.node(&[0, 0]).text.as_ref(), "di");
    let inner = &sample.node(&[0, 1]).part;
    assert_eq!(inner, &written);
    assert_eq!(sample.texts(&[0, 1])[0], "2");
    assert_eq!(sample.texts(&[0, 1, 1]), ["eth", "yl"]);
    assert_eq!(sample.texts(&[0, 2]), ["prop", "yl"]);
    assert_eq!(sample.node(&[1]).part, Part::Root);
}

#[test]
fn brackets_have_to_match() {
    let methyl = || [chain("meth", "C"), yl()];
    let opened = [open()].into_iter().chain(methyl());
    assert!(is_refused(substituent(opened)));
    let closed = methyl().into_iter().chain([close()]);
    assert!(is_refused(substituent(closed)));
    let crossed = [close()].into_iter().chain(methyl()).chain([open()]);
    assert!(is_refused(substituent(crossed)));
}

#[test]
fn deep_brackets_take_no_stack() {
    const DEPTH: usize = 2_000;
    let mut sample = Sample::new(WordRule::Simple);
    for _ in 0..DEPTH {
        sample = sample.with(Part::Substituent, [open(), simple("amino", "N")]);
    }
    for _ in 0..DEPTH {
        sample = sample.with(Part::Substituent, [simple("amino", "N"), close()]);
    }
    // The limit on the steps of one name may stop this first. Nothing else may.
    if let Err(refusal) = sample.clean() {
        assert!(matches!(refusal, Refusal::LimitReached(_)), "{refusal}");
    }
}

#[test]
fn replacements_in_front_of_a_bracket_go_to_the_last_group() {
    let sample = Sample::new(WordRule::Simple)
        .with(
            Part::Substituent,
            [
                read("2"),
                atom("oxa", "O"),
                open(),
                simple("amino", "N"),
                close(),
            ],
        )
        .with(Part::Root, [chain("hex", "CCCCCC"), an()]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[1]), ["2", "oxa", "hex", "an"]);
    let alone = [atom("oxa", "O"), open(), simple("amino", "N"), close()];
    assert!(is_refused(substituent(alone)));
}

#[test]
fn a_chain_with_a_bridge_letter_is_a_bridge() {
    let letter = Node::new(Part::BridgeEnding, "o");
    let sample = Sample::new(WordRule::Simple)
        .with(Part::Substituent, [chain("eth", "CC"), an(), letter])
        .with(Part::Root, [ring()]);
    let sample = sample.clean().unwrap();
    let bridge = Part::RingBridge(Notation::new("-CC-"));
    assert_eq!(sample.node(&[0, 0]).part, bridge);
    assert_eq!(sample.texts(&[0]).len(), 1);
}

#[test]
fn a_whole_diene_keeps_its_parts() {
    let two = number_of(MultiplierKind::Basic, "di", 2);
    let parts = [chain("but", "CCCC"), written("1,3-"), two, en()];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["but", "1,3", "di", "en"]);
}
