//! Suffixes, and the letters inside them that change them.

use super::sample::{
    Sample, chain, change, group, infix, is_not_covered, is_refused, number, number_of, ring, root,
    skipping, substituent, suffix, written,
};
use crate::tree::arena::Node;
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait, Notation};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::{InfixTarget, SuffixKind};
use crate::tree::terms::MultiplierKind;
use crate::tree::word_rules::{Word, WordKind, WordRule};

fn eth() -> Node {
    chain("ethan", "CC")
}

fn thi() -> Node {
    infix("thi", InfixTarget::Either, "S")
}

fn perox() -> Node {
    infix("perox", InfixTarget::SingleInChain, "OO")
}

fn oic() -> Node {
    suffix("oic acid", SuffixName::Ic)
}

fn open() -> Node {
    Node::new(Part::StructuralOpenBracket, "(")
}

fn close() -> Node {
    Node::new(Part::StructuralCloseBracket, ")")
}

fn acid(text: &str) -> Node {
    Node::new(Part::AcidSymbols, text)
}

/// The atoms that the infixes of the suffix at a place bring.
fn infixes(sample: &Sample, place: usize) -> Vec<&str> {
    let suffix = sample.suffix(&[0, place]);
    suffix
        .infixes
        .iter()
        .map(|infix| infix.by.as_str())
        .collect()
}

#[test]
fn an_infix_goes_into_its_suffix() {
    let sample = root([eth(), thi(), oic()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "oic acid"]);
    assert_eq!(infixes(&sample, 1), ["S"]);
    // `ethane(dithioate)`: the brackets say what the number counts.
    let parts = [eth(), open(), number("di", 2), thi(), oic(), close()];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "oic acid"]);
    assert_eq!(infixes(&sample, 1), ["S", "S"]);
    // `ethanedi(thioic) acid` has two acids.
    let parts = [eth(), number("di", 2), open(), thi(), oic(), close()];
    let sample = root(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "di", "oic acid"]);
    assert_eq!(infixes(&sample, 2), ["S"]);
}

#[test]
fn a_number_with_two_meanings_stays_for_the_atoms() {
    let sample = root([eth(), number("di", 2), thi(), oic()])
        .clean()
        .unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "di", "thi", "oic acid"]);
    assert_eq!(infixes(&sample, 3), ["S"]);
    // `ethanebisthioic acid` has two acids.
    let bis = number_of(MultiplierKind::Group, "bis", 2);
    let sample = root([eth(), bis, thi(), oic()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "bis", "oic acid"]);
    assert_eq!(infixes(&sample, 2), ["S"]);
    // Two numbers: the second one is about the infix.
    let bis = number_of(MultiplierKind::Group, "bis", 2);
    let sample = root([eth(), bis, number("di", 2), thi(), oic()])
        .clean()
        .unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "bis", "oic acid"]);
    assert_eq!(infixes(&sample, 2), ["S", "S"]);
}

#[test]
fn an_infix_needs_a_suffix() {
    assert!(is_refused(root([eth(), thi()])));
    assert!(is_refused(root([thi(), oic()])));
    let amid = skipping(infix("amid", InfixTarget::Single, "N"), "o");
    let oxy = suffix("oxy", SuffixName::Oxy);
    assert!(is_refused(substituent([eth(), amid, oxy])));
    let sulfon = || Node::new(Part::SuffixPrefix(Notation::new("S(=O)(=O)")), "sulfon");
    let amide = suffix("amid", SuffixName::Amide);
    let sample = root([eth(), sulfon(), amide]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "amid"]);
    let prefix = sample.suffix(&[0, 1]).prefix.as_ref();
    assert_eq!(prefix.map(Notation::as_str), Some("S(=O)(=O)"));
    assert!(is_refused(root([eth(), sulfon()])));
}

/// `ComponentGenerator.orientPeroxoInfixUsingAcidSymbols`
#[test]
fn symbols_say_which_oxygen_of_a_peroxy_acid_is_replaced() {
    let ic = || suffix("oic", SuffixName::Ic);
    let sample = root([eth(), thi(), perox(), ic(), acid(" OS-acid")]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "oic acid"]);
    assert_eq!(infixes(&sample, 1), ["OS"]);
    let sample = root([eth(), thi(), perox(), ic(), acid(" SO-acid")]);
    assert_eq!(infixes(&sample.clean().unwrap(), 1), ["SO"]);
    // An element beside its symbol, the brackets of the whole suffix, and two equal symbols.
    let selen = infix("selen", InfixTarget::Either, "[SeH?]");
    let sample = root([eth(), selen, perox(), ic(), acid(" SeO-acid")]);
    assert_eq!(infixes(&sample.clean().unwrap(), 1), ["[Se|2]O"]);
    let parts = [
        open(),
        open(),
        thi(),
        perox(),
        close(),
        ic(),
        acid(" OS-acid"),
        close(),
    ];
    let sample = root([eth()].into_iter().chain(parts)).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["ethan", "oic acid"]);
    assert_eq!(infixes(&sample, 1), ["OS"]);
    // The symbols do not fit the infix, or there is no peroxy group.
    assert!(is_refused(root([
        eth(),
        thi(),
        perox(),
        ic(),
        acid(" OSe-acid")
    ])));
    assert!(is_refused(root([eth(), thi(), ic(), acid(" OS-acid")])));
    let two = [eth(), thi(), perox(), ic(), acid(" OS,SO-acid")];
    assert!(is_not_covered(root(two)));
}

/// `ComponentGenerator.orientPeroxoInfixUsingEsterLocants`: `OS-methyl ethane(thioperoxoate)`.
#[test]
fn the_position_of_an_ester_says_which_oxygen_is_replaced() {
    let ester = |position| {
        let mut sample = Sample::new(WordRule::Ester).with(
            Part::Root,
            [eth(), thi(), perox(), suffix("oate", SuffixName::Ate)],
        );
        let words = sample.tree.parent(sample.word).unwrap();
        let word = Part::Word(Word {
            kind: WordKind::Substituent,
            is_salt: false,
        });
        let word = sample.tree.append_new(words, Node::added(word)).unwrap();
        let holder = Node::added(Part::Substituent);
        let holder = sample.tree.append_new(word, holder).unwrap();
        let methyl = [
            written(position),
            chain("meth", "C"),
            suffix("yl", SuffixName::Yl),
        ];
        for part in methyl {
            sample.tree.append_new(holder, part).unwrap();
        }
        sample.clean().unwrap()
    };
    assert_eq!(infixes(&ester("OS-"), 1), ["OS"]);
    assert_eq!(infixes(&ester("SO-"), 1), ["SO"]);
    // Without a word about it, both infixes stay for the package that applies suffixes.
    assert_eq!(infixes(&ester("O-"), 1), ["S", "OO"]);
}

/// `ComponentGenerator.checkPeroxoBracket`
#[test]
fn brackets_around_infixes_need_a_peroxy_group() {
    let ic = || suffix("oic acid", SuffixName::Ic);
    // `ethane(dithioperoxo)thioic acid`
    let parts = [
        eth(),
        open(),
        number("di", 2),
        thi(),
        perox(),
        close(),
        thi(),
        ic(),
    ];
    let sample = root(parts).clean().unwrap();
    assert_eq!(infixes(&sample, 1), ["S", "S", "OO", "S"]);
    // One sulfur atom may be either of the two.
    assert!(is_refused(root([
        eth(),
        open(),
        thi(),
        perox(),
        close(),
        thi(),
        ic()
    ])));
    assert!(is_refused(root([
        eth(),
        open(),
        number("di", 2),
        thi(),
        close(),
        ic()
    ])));
}

#[test]
fn an_acid_needs_its_word() {
    let ic = || suffix("ic", SuffixName::Ic);
    assert!(is_refused(root([eth(), ic()])));
    let anhydride = Sample::new(WordRule::Anhydride)
        .with(Part::Root, [eth(), ic()])
        .with(Part::Root, [ring()]);
    anhydride.clean().unwrap();
}

#[test]
fn quinones_have_two_ketones() {
    let quinone = || suffix("quinone", SuffixName::One);
    let sample = root([ring(), quinone()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["benzen", "", "one"]);
    assert_eq!(
        super::look::count(&sample.tree, sample.id(&[0, 1])),
        Some(2)
    );
    let sample = root([ring(), number("di", 2), quinone()]).clean().unwrap();
    assert_eq!(
        super::look::count(&sample.tree, sample.id(&[0, 1])),
        Some(4)
    );
    assert!(is_refused(root([
        ring(),
        number("many", 40_000),
        quinone()
    ])));
}

#[test]
fn ylene_binds_twice() {
    let ylene = || suffix("ylene", SuffixName::Yl);
    let phenyl = change(ring(), |ring| ring.traits = vec![GroupTrait::Joiner]);
    let sample = substituent([phenyl, ylene()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["benzen", "", "yl"]);
    assert_eq!(
        super::look::count(&sample.tree, sample.id(&[0, 1])),
        Some(2)
    );
    assert!(!sample.group(&[0, 0]).has(GroupTrait::Joiner));
    assert!(is_refused(substituent([ylene()])));
}

#[test]
fn ylium_depends_on_its_group() {
    let ylium = || suffix("ylium", SuffixName::Acylium);
    let of = |kind, subkind| root([group(kind, subkind, ["name", "CC"]), ylium()]);
    let acid = of(GroupKind::AcidStem, GroupSubkind::YlForAcyl)
        .clean()
        .unwrap();
    assert_eq!(acid.suffix(&[0, 1]).name, SuffixName::Acylium);
    let aryl = of(GroupKind::Ring, GroupSubkind::ArylSubstituent)
        .clean()
        .unwrap();
    assert_eq!(aryl.suffix(&[0, 1]).name, SuffixName::Ylium);
    assert_eq!(aryl.suffix(&[0, 1]).kind, SuffixKind::Charge);
    assert!(is_refused(of(GroupKind::Chain, GroupSubkind::AlkaneStem)));
    let sample = root([skipping(eth(), "o"), ylium()]);
    sample.clean().unwrap();
}

#[test]
fn nitrolic_acid_is_a_suffix_of_the_part_before() {
    let nitrolic = || suffix("nitrolic acid", SuffixName::NitrolicAcid);
    let methyl = [chain("meth", "C"), suffix("yl", SuffixName::Yl)];
    let sample = Sample::new(WordRule::Simple)
        .with(Part::Substituent, methyl)
        .with(Part::Root, [nitrolic()]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["meth", "nitrolic acid"]);
    assert_eq!(sample.node(&[0]).part, Part::Root);
    assert!(is_refused(root([nitrolic()])));
    let ylidene = [chain("meth", "C"), suffix("ylidene", SuffixName::Ylidene)];
    let sample = Sample::new(WordRule::Simple)
        .with(Part::Substituent, ylidene)
        .with(Part::Root, [nitrolic()]);
    assert!(is_refused(sample));
}
