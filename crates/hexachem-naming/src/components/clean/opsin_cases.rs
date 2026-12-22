//! The cases of `ComponentGeneration_AmbiguitiesAndIrregularitiesTest`,
//! `ComponentGeneration_MiscTest` and `ComponentGeneration_ProcesslocantsTest` of OPSIN. The name
//! of the Java test is beside each case.

use super::ambiguities::refuse_wrong_cuts;
use super::locants::read_locants;
use super::sample::{
    Sample, group, listed, number, ring, root, skipping, substituent, suffix, texts, written,
};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::terms::{HydrocarbonRings, LocantStyle, StereoTerm, WrittenStereo};
use crate::tree::word_rules::{WordGroup, WordRule};

fn cut(parts: Vec<Node>) -> Result<(), Refusal> {
    let sample = substituent(parts);
    refuse_wrong_cuts(&sample.tree, sample.id(&[0]))
}

fn stem(count: u16) -> Node {
    Node::new(Part::AlkaneCount(count), "")
}

fn phen() -> Node {
    Node::new(Part::HydrocarbonRings(HydrocarbonRings::Aphene), "phen")
}

#[test]
fn chains_that_are_cut_well_are_kept() {
    // testCorrectlyTokenisedAlkane
    assert_eq!(cut(vec![stem(4), stem(10)]), Ok(()));
    // testCorrectlyTokenisedAlkane2
    assert_eq!(cut(vec![number("", 2), stem(10)]), Ok(()));
    // testCorrectlyTokenisedAlkane3: six hexanes
    assert_eq!(cut(vec![number("", 6), stem(6)]), Ok(()));
    // testLocantsIndicatingTokenizationIsCorrect
    assert_eq!(
        cut(vec![written("1,2,3,4"), number("", 4), stem(10)]),
        Ok(())
    );
}

#[test]
fn fourteen_is_not_four_times_ten() {
    // testMisTokenisedAlkane
    assert!(cut(vec![number("", 4), stem(10)]).is_err());
    // testLocantsIndicatingTokenizationIsIncorrect
    assert!(cut(vec![written("1"), number("", 4), stem(10)]).is_err());
}

#[test]
fn tetraphenyl_has_four_phenyl_groups() {
    let yl = || suffix("yl", SuffixName::Yl);
    // testTetraphenShouldBeTetra_Phen1
    assert!(cut(vec![number("", 4), phen(), yl()]).is_err());
    // testTetraphenShouldBeTetra_Phen2
    let oxy = suffix("oxy", SuffixName::Yl);
    assert!(cut(vec![number("", 4), phen(), oxy]).is_err());
    // testTetraphenShouldBeTetraphen1: tetrapheneyl
    assert_eq!(
        cut(vec![number("", 4), skipping(phen(), "e"), yl()]),
        Ok(())
    );
    // testTetraphenShouldBeTetraphen2: tetraphen-2-yl
    assert_eq!(cut(vec![number("", 4), phen(), written("2"), yl()]), Ok(()));
    // testTetraphenShouldBeTetraphen3: 2-tetraphenyl
    assert_eq!(cut(vec![written("2"), number("", 4), phen(), yl()]), Ok(()));
}

fn salt_part(text: &str) -> Node {
    group(
        GroupKind::SimpleGroup,
        GroupSubkind::SaltComponent,
        [text, "Cl"],
    )
}

/// `testRejectSingleComponentSaltComponent`
#[test]
fn a_part_of_a_salt_is_refused_alone() {
    let refused = root([salt_part("hydrate")]).clean().err();
    assert!(matches!(refused, Some(Refusal::Contradiction(_))));
}

/// `testNumericallyMultipliedSaltComponent`
#[test]
fn a_number_inside_a_part_of_a_salt_is_a_multiplier() {
    let mut sample = Sample::new(WordRule::Simple).with(Part::Root, [salt_part("2hcl")]);
    let words = WordGroup {
        rule: WordRule::Simple,
        amount: None,
    };
    let words = Node::added(Part::Words(words));
    sample.tree.append_new(Tree::root(), words).unwrap();
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["2", "hcl"]);
    assert_eq!(
        super::look::count(&sample.tree, sample.id(&[0, 0])),
        Some(2)
    );
}

/// Reads one list in front of a group.
fn read_one(text: &str) -> (Tree, NodeId) {
    let mut sample = substituent([written(text), ring()]);
    let holder = sample.id(&[0]);
    read_locants(&mut sample.tree, holder).unwrap_or_else(|refusal| panic!("{text}: {refusal}"));
    (sample.tree, holder)
}

fn is_list_with_hydrogen(tree: &Tree, node: NodeId) -> bool {
    matches!(
        tree.part(node),
        Part::Locants { style, .. } if *style == LocantStyle::AddedHydrogen
    )
}

#[test]
fn positions_have_one_spelling() {
    let cases = [
        ("testCardinalNumber", "1", "1"),
        ("testCardinalNumberWithHyphen", "1-", "1"),
        ("testElementSymbol", "N-", "N"),
        ("testAminoAcidStyleLocant", "N1-", "N1"),
        ("testCompoundLocant", "1(10)-", "1(10)"),
        ("testGreek", "alpha", "alpha"),
        ("testNotlowercase1", "AlPhA-", "alpha"),
        ("testNotlowercase2", "NAlPhA-", "Nalpha"),
        ("testIUPAC2004", "2-N-", "N2"),
        ("testSuperscript1", "N^(2)", "N2"),
        ("testSuperscript2", "N^2", "N2"),
        ("testSuperscript3", "N(2)", "N2"),
        ("testSuperscript4", "N~12~", "N12"),
        ("testSuperscript5", "N(alpha)", "Nalpha"),
        ("testSuperscript6", "N^alpha", "Nalpha"),
        ("testSuperscript7", "N*12*", "N12"),
        ("testMultipleCardinals", "2,3-", "2,3"),
    ];
    for (test, text, expected) in cases {
        let (tree, holder) = read_one(text);
        assert_eq!(texts(&tree, holder), [expected, "benzen"], "{test}");
    }
}

#[test]
fn hydrogens_beside_a_position_are_parts() {
    // testAddedHydrogen, testAddedHydrogen2
    for (text, hydrogens, at) in [
        ("3(5'H)", vec!["5'"], "3"),
        ("1,2(2H,7H)", vec!["2", "7"], "1,2"),
    ] {
        let (tree, holder) = read_one(text);
        let children = tree.children(holder);
        let (list, before) = children[..children.len() - 1].split_last().unwrap();
        assert!(is_list_with_hydrogen(&tree, *list), "{text}");
        assert_eq!(texts(&tree, holder)[before.len()], at);
        let found = before.iter().map(|id| {
            assert_eq!(tree.part(*id), &Part::AddedHydrogen);
            listed(&tree.node(*id).locants)
        });
        assert_eq!(found.collect::<Vec<_>>(), hydrogens);
    }
}

#[test]
fn a_configuration_beside_a_position_is_a_part() {
    // testStereochemistryInLocant1 to testStereochemistryInLocant6
    let cases = [
        ("5(R)", "(5R)", "5"),
        ("5-(S)", "(5S)", "5"),
        ("N(3)-(S)", "(N3S)", "N3"),
        ("5(RS)", "(5RS)", "5"),
        ("5(R,S)", "(5RS)", "5"),
        ("5(R/S)", "(5RS)", "5"),
    ];
    for (text, term, at) in cases {
        let (tree, holder) = read_one(text);
        assert_eq!(texts(&tree, holder), [term, at, "benzen"], "{text}");
        let bracket = StereoTerm::Written(WrittenStereo::Bracket);
        assert_eq!(tree.part(tree.children(holder)[0]), &Part::Stereo(bracket));
    }
}

/// `testMultipleTypesTogether`
#[test]
fn a_list_may_mix_all_spellings() {
    let (tree, holder) = read_one("2,N5,GaMMa,3-N,N^3,N(2),N~10~,4(5H),3-N(S),1(6)-");
    let list = "2,N5,gamma,N3,N3,N2,N10,4,N3,1(6)";
    assert_eq!(texts(&tree, holder), ["", "(N3S)", list, "benzen"]);
    let children = tree.children(holder);
    assert_eq!(tree.part(children[0]), &Part::AddedHydrogen);
    assert_eq!(listed(&tree.node(children[0]).locants), "5");
    assert!(is_list_with_hydrogen(&tree, children[2]));
}

#[test]
fn an_element_behind_a_number_belongs_to_each_position() {
    let read = |parts: Vec<Node>| {
        let mut sample = substituent(parts);
        let holder = sample.id(&[0]);
        read_locants(&mut sample.tree, holder).unwrap();
        sample.texts(&[0])
    };
    // testCarbohydrateStyleLocants
    let parts = vec![written("2,4,6"), number("tri", 3), written("O"), ring()];
    assert_eq!(read(parts), ["O2,O4,O6", "tri", "benzen"]);
    // testCarbohydrateStyleLocantsNoNumericComponent
    let parts = vec![number("tri", 3), written("O"), ring()];
    assert_eq!(read(parts), ["O,O',O''", "tri", "benzen"]);
    // testCarbohydrateStyleLocantsCounterExample
    let parts = vec![written("2,4,6"), number("tri", 3), written("2"), ring()];
    assert_eq!(read(parts), ["2,4,6", "tri", "2", "benzen"]);
}
