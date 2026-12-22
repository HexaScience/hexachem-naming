//! The cases of `StructureBuildingMethodsTest` of OPSIN, and drafts of whole names. The structures
//! of trivial and systematic names below follow from the IUPAC recommendations of 2013.

use super::samples::{CHAIN, ELEMENT, RING, Sample, describe, smiles};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::options::{Limits, Radicals};
use crate::reading::{Doubt, Limit, Refusal};
use crate::tree::arena::{InnerPositions, Node, NodeId, Tree};
use crate::tree::functions::{FunctionalClass, FunctionalGroupKind};
use crate::tree::groups::{GroupKind, GroupSubkind, OxidationStates};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::terms::{Fraction, Hydro, Subtraction};
use crate::tree::word_rules::{WordKind, WordRule};

const ACID: (GroupKind, GroupSubkind) = (GroupKind::AcidStem, GroupSubkind::None);

/// A name with one word.
fn simple(sample: &mut Sample) -> NodeId {
    let words = sample.words(WordRule::Simple);
    sample.word(words, WordKind::Full, "")
}

fn assert_contradiction(sample: Sample) {
    let refusal = sample.refusal();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal:?}");
}

/// `bracketedPrimeNotSpecialCase` and `bracketedPrimeSpecialCase1`
#[test]
fn primes_can_count_the_brackets_around_a_substituent() {
    let read = |origins: &[BracketOrigin], text: &str| {
        let mut sample = Sample::new();
        let mut parent = simple(&mut sample);
        for origin in origins {
            parent = sample.bracket(parent, *origin);
        }
        let unit = sample.part(parent, Part::Substituent, &[]);
        let locant = Locant::from_normal(text);
        let found = sample.draft.tree.without_bracket_primes(unit, &locant);
        found.map(|locant| locant.to_string())
    };
    let (written, implied) = (BracketOrigin::Written, BracketOrigin::Implied);
    let four = Some("4".to_owned());
    // The brackets, and the label with 0, 1 and 2 primes.
    let cases = [
        (vec![], [None, None, None]),
        (vec![written], [None, four.clone(), None]),
        (vec![implied], [None, None, None]),
        (vec![written, written], [None, None, four.clone()]),
        (vec![written, implied], [None, four, None]),
    ];
    for (origins, wanted) in cases {
        let found = ["4", "4'", "4''"].map(|text| read(&origins, text));
        assert_eq!(found, wanted, "{origins:?}");
    }
}

fn only_neighbour_outside(sample: &Sample, unit: NodeId) -> AtomId {
    let shop = &sample.draft.workshop;
    let fragment = sample.draft.fragment(sample.group(unit)).unwrap();
    let [link] = *shop.fragment(fragment).links() else {
        panic!("there is not one bond to the other group");
    };
    shop.bond(link)
        .other_end(shop.fragment(fragment).first_atom().unwrap())
}

/// `notPhosphoSubstitution`
#[test]
fn amino_binds_to_the_carbon_of_methanol() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let amino = sample.substituent(word, "-N");
    sample.root(word, CHAIN, "CO");
    sample.draft.join_parts(word, &mut sample.budget).unwrap();
    let target = only_neighbour_outside(&sample, amino);
    assert_eq!(sample.draft.workshop.atom(target).element, Element::CARBON);
}

/// `phosphoUnlocantedSubstitution`
#[test]
fn phospho_binds_to_the_oxygen_of_methanol() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let phospho = sample.phospho(word);
    sample.root(word, CHAIN, "CO");
    sample.draft.join_parts(word, &mut sample.budget).unwrap();
    let target = only_neighbour_outside(&sample, phospho);
    assert_eq!(sample.draft.workshop.atom(target).element, Element::OXYGEN);
}

/// `phosphoLocantedSubstitution`
#[test]
fn phospho_with_a_position_binds_to_the_oxygen_there() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let phospho = sample.phospho(word);
    sample.at(phospho, &["4"]);
    sample.root(word, CHAIN, "CCCCO");
    sample.draft.join_parts(word, &mut sample.budget).unwrap();
    let target = only_neighbour_outside(&sample, phospho);
    assert_eq!(sample.draft.workshop.atom(target).element, Element::OXYGEN);
}

#[test]
fn methylpropane_binds_at_its_position() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let methyl = sample.substituent(word, "-C");
    sample.at(methyl, &["2"]);
    sample.root(word, CHAIN, "CCC");
    assert_eq!(sample.structure(), smiles("CC(C)C"));
}

#[test]
fn chloroethanoic_acid_needs_no_position() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    sample.substituent(word, "-Cl");
    let acid = sample.root(word, CHAIN, "CC(=O)O");
    sample.acid(acid, &[3]);
    assert_eq!(sample.structure(), smiles("ClCC(=O)O"));
}

#[test]
fn methylpropane_without_a_position_is_doubtful() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    sample.substituent(word, "-C");
    sample.root(word, CHAIN, "CCC");
    let molecule = sample.finish(Radicals::Refuse).unwrap();
    assert_eq!(describe(&molecule), smiles("CCCC"));
    assert!(matches!(
        sample.draft.doubts.as_slice(),
        [Doubt::Ambiguous(_)]
    ));
}

#[test]
fn two_substituents_get_their_own_positions() {
    // 1,3-dichloropropane
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let chloro = sample.substituent(word, "-Cl");
    sample.at(chloro, &["1", "3"]);
    sample.times(chloro, 2);
    sample.root(word, CHAIN, "CCC");
    assert_eq!(sample.structure(), smiles("ClCCCCl"));
}

#[test]
fn hexachlorobenzene_fills_the_ring() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let chloro = sample.substituent(word, "-Cl");
    sample.times(chloro, 6);
    sample.root(word, RING, "c1ccccc1");
    let expected = smiles("Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl");
    assert_eq!(sample.structure(), expected);
}

#[test]
fn a_bracket_binds_with_its_last_group() {
    // 1-(chloromethyl)benzene
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let bracket = sample.bracket(word, BracketOrigin::Written);
    sample.substituent(bracket, "-Cl");
    sample.substituent(bracket, "-C");
    sample.at(bracket, &["1"]);
    sample.root(word, RING, "c1ccccc1");
    assert_eq!(sample.structure(), smiles("ClCc1ccccc1"));
}

#[test]
fn additive_groups_join_their_open_ends() {
    // methoxycarbonylbenzene, as (methyl-oxy-carbonyl)benzene
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let bracket = sample.bracket(word, BracketOrigin::Implied);
    sample.substituent(bracket, "-C");
    let oxy = sample.substituent(bracket, "-O-");
    let carbonyl = sample.substituent(bracket, "-C(=O)-");
    sample.joins_several(oxy);
    sample.joins_several(carbonyl);
    sample.root(word, RING, "c1ccccc1");
    assert_eq!(sample.structure(), smiles("COC(=O)c1ccccc1"));
}

#[test]
fn one_group_joins_two_equal_roots() {
    // 1,1'-methylenedibenzene
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let methylene = sample.substituent(word, "-C-");
    sample.joins_several(methylene);
    let benzene = sample.root(word, RING, "c1ccccc1");
    let places = ["1", "1'"].map(Locant::from_normal);
    sample.draft.tree.node_mut(benzene).inner = InnerPositions::Given(places.to_vec());
    sample.times(benzene, 2);
    assert_eq!(sample.structure(), smiles("c1ccccc1Cc1ccccc1"));
}

#[test]
fn features_change_their_own_group() {
    // but-1-ene, then with hydro and deoxy
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let root = sample.root(word, CHAIN, "CCCC");
    sample.part(root, Part::Unsaturation(BondOrder::Double), &["1"]);
    assert_eq!(sample.structure(), smiles("C=CCC"));

    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let root = sample.root(word, RING, "c1ccccc1");
    for place in ["1", "2"] {
        sample.part(root, Part::Hydro(Hydro::Hydro), &[place]);
    }
    assert_eq!(sample.structure(), smiles("C1CC=CC=C1"));

    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let root = sample.root(word, CHAIN, "C(O)CO");
    let deoxy = Part::Subtraction(Subtraction::Deoxy(Element::OXYGEN));
    sample.part(root, deoxy, &["1"]);
    assert_eq!(sample.structure(), smiles("CCO"));
}

#[test]
fn an_open_end_without_a_place_is_in_the_middle_only_with_a_position() {
    // propyl benzene: the end of the chain
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    sample.substituent(word, "-CCC");
    sample.root(word, RING, "c1ccccc1");
    assert_eq!(sample.structure(), smiles("CCCc1ccccc1"));
}

/// `ethyl ethanoate` and the like: the structure of the alcohol, then that of the acid.
fn ester(alcohols: &[&str], acid: &str, sites: &[usize]) -> Sample {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Ester);
    for alcohol in alcohols {
        let word = sample.word(words, WordKind::Substituent, "");
        sample.substituent(word, alcohol);
    }
    let word = sample.word(words, WordKind::Full, "");
    let root = sample.root(word, ACID, acid);
    sample.acid(root, sites);
    sample
}

#[test]
fn an_ester_uses_the_acid_sites() {
    let sample = ester(&["-CC"], "CC(=O)[O-]", &[3]);
    assert_eq!(sample.structure(), smiles("CCOC(=O)C"));
    // ethyl methyl propanedioate
    let sample = ester(&["-CC", "-C"], "C(C(=O)[O-])C(=O)[O-]", &[3, 6]);
    assert_eq!(sample.structure(), smiles("CCOC(=O)CC(=O)OC"));
    assert_contradiction(ester(&["-CC", "-C"], "CC(=O)[O-]", &[3]));
}

fn salt(rule: WordRule, metal: &str, states: Option<OxidationStates>, anion: &str) -> Sample {
    let mut sample = Sample::new();
    let words = sample.words(rule);
    let word = sample.word(words, WordKind::Full, "");
    let root = sample.root(word, ELEMENT, metal);
    let group = sample.group(root);
    let group = sample.draft.tree.node_mut(group).part.group_mut().unwrap();
    group.oxidation = states;
    let words = sample.words(rule);
    let word = sample.word(words, WordKind::Full, "");
    let root = sample.root(word, ACID, anion);
    let last = anion.matches('O').count() + anion.matches('C').count();
    if anion.contains("[O-]") {
        sample.acid(root, &[last - 1]);
    }
    sample
}

fn states(common: &[u8], highest: u8) -> OxidationStates {
    let common = common.to_vec();
    OxidationStates { common, highest }
}

#[test]
fn the_charges_of_a_salt_cancel() {
    // sodium ethanoate
    let sample = salt(WordRule::Simple, "[Na+]", None, "CC(=O)[O-]");
    assert_eq!(sample.structure(), smiles("[Na+].CC(=O)[O-]"));
    // sodium chloride, with the charge left to the rules
    let sample = salt(WordRule::Simple, "[Na]", Some(states(&[1], 1)), "[Cl-]");
    assert_eq!(sample.structure(), smiles("[Na+].[Cl-]"));
    // magnesium chloride
    let sample = salt(WordRule::Simple, "[Mg]", Some(states(&[2], 2)), "[Cl-]");
    assert_eq!(sample.structure(), smiles("[Mg+2].[Cl-].[Cl-]"));
    // aluminium oxide
    let sample = salt(WordRule::Simple, "[Al]", Some(states(&[3], 3)), "[O-2]");
    let expected = smiles("[Al+3].[Al+3].[O-2].[O-2].[O-2]");
    assert_eq!(sample.structure(), expected);
}

#[test]
fn an_acid_with_a_metal_and_the_word_salt_loses_its_hydrogen() {
    let mut sample = salt(WordRule::Simple, "[Na+]", None, "CC(=O)O");
    let root = sample.draft.tree.groups(Tree::root()).last().unwrap();
    let root = sample.draft.tree.parent(root).unwrap();
    sample.acid(root, &[3]);
    sample.draft.tree.node_mut(Tree::root()).part = Part::Name { is_salt: true };
    assert_eq!(sample.structure(), smiles("[Na+].CC(=O)[O-]"));
}

#[test]
fn a_hemihydrate_doubles_the_other_compound() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    sample.root(word, CHAIN, "CC");
    let word = simple(&mut sample);
    let half = Fraction {
        numerator: 1,
        denominator: 2,
    };
    sample.part(word, Part::Fraction(half), &[]);
    sample.root(word, CHAIN, "O");
    assert_eq!(sample.structure(), smiles("CC.CC.O"));
}

#[test]
fn an_ether_joins_two_groups() {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::DivalentGroup);
    for structure in ["-CC", "-C"] {
        let word = sample.word(words, WordKind::Substituent, "");
        sample.substituent(word, structure);
    }
    sample.function(words, FunctionalGroupKind::Divalent, "O", None);
    assert_eq!(sample.structure(), smiles("CCOC"));

    // methyl sulfoxide
    let mut sample = Sample::new();
    let words = sample.words(WordRule::DivalentGroup);
    let word = sample.word(words, WordKind::Substituent, "");
    sample.substituent(word, "-C");
    sample.function(words, FunctionalGroupKind::Divalent, "S=O", None);
    assert_eq!(sample.structure(), smiles("CS(=O)C"));
}

#[test]
fn an_acetal_replaces_the_oxygen_of_an_aldehyde() {
    let acetal = |alcohols: u16| {
        let mut sample = Sample::new();
        let words = sample.words(WordRule::Acetal);
        let word = sample.word(words, WordKind::Full, "");
        sample.root(word, CHAIN, "CC=O");
        for _ in 0..alcohols {
            let word = sample.word(words, WordKind::Substituent, "");
            sample.substituent(word, "-C");
        }
        let word = sample.word(words, WordKind::FunctionalTerm, "acetal");
        let class = FunctionalClass::Acetal([Element::OXYGEN; 2]);
        let class = Node::new(Part::FunctionalClass(class), "acetal");
        sample.draft.tree.append_new(word, class).unwrap();
        sample
    };
    assert_eq!(acetal(2).structure(), smiles("CC(OC)OC"));
    assert_contradiction(acetal(1));
}

#[test]
fn a_radical_is_given_only_when_asked_for() {
    let ethyl = || {
        let mut sample = Sample::new();
        let words = sample.words(WordRule::Substituent);
        let word = sample.word(words, WordKind::Substituent, "");
        sample.substituent(word, "-CC");
        sample
    };
    assert_eq!(ethyl().refusal(), Refusal::Radical);
    let molecule = ethyl().finish(Radicals::Accept).unwrap();
    let [free] = *molecule.free_valences() else {
        panic!("ethyl has one free valence");
    };
    assert_eq!(free.order, BondOrder::Single);
    assert_eq!(molecule.atoms()[free.atom.0].hydrogens, 2);
}

#[test]
fn functional_words_replace_and_add_atoms() {
    // acetone oxime
    let mut sample = Sample::new();
    let words = sample.words(WordRule::CarbonylDerivative);
    let word = sample.word(words, WordKind::Full, "");
    sample.root(word, CHAIN, "CC(=O)C");
    let kind = FunctionalGroupKind::CarbonylReplacement;
    sample.function(words, kind, "=NO", None);
    assert_eq!(sample.structure(), smiles("CC(=NO)C"));

    // acetic anhydride
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Anhydride);
    let word = sample.word(words, WordKind::Full, "");
    let acid = sample.root(word, ACID, "CC(=O)O");
    sample.acid(acid, &[3]);
    sample.function(words, FunctionalGroupKind::Anhydride, "O", None);
    assert_eq!(sample.structure(), smiles("CC(=O)OC(=O)C"));

    // phosphoric chloride, which is the trichloride
    let mut sample = Sample::new();
    let words = sample.words(WordRule::AcidHalide);
    let word = sample.word(words, WordKind::Full, "");
    let acid = sample.root(word, ACID, "P(=O)(O)(O)O");
    sample.acid(acid, &[2, 3, 4]);
    sample.function(words, FunctionalGroupKind::Monovalent, "Cl", None);
    assert_eq!(sample.structure(), smiles("P(=O)(Cl)(Cl)Cl"));

    // carbon tetrachloride
    let mut sample = Sample::new();
    let words = sample.words(WordRule::AdditionCompound);
    let word = sample.word(words, WordKind::Full, "");
    sample.root(word, ELEMENT, "C");
    sample.function(words, FunctionalGroupKind::Monovalent, "Cl", Some(4));
    assert_eq!(sample.structure(), smiles("ClC(Cl)(Cl)Cl"));

    // ethyl chloride
    let mut sample = Sample::new();
    let words = sample.words(WordRule::MonovalentGroup);
    let word = sample.word(words, WordKind::Substituent, "");
    sample.substituent(word, "-CC");
    sample.function(words, FunctionalGroupKind::Monovalent, "Cl", None);
    assert_eq!(sample.structure(), smiles("CCCl"));
}

#[test]
fn an_oxide_finds_its_place() {
    let oxide = |structure: &str| {
        let mut sample = Sample::new();
        let words = sample.words(WordRule::Oxide);
        let word = sample.word(words, WordKind::Full, "");
        sample.root(word, RING, structure);
        sample.function(words, FunctionalGroupKind::Chalcogenide, "O", None);
        sample.structure()
    };
    // pyridine oxide, ethene oxide and trimethylphosphane oxide
    assert_eq!(oxide("n1ccccc1"), smiles("[O-][n+]1ccccc1"));
    assert_eq!(oxide("C=C"), smiles("C1OC1"));
    assert_eq!(oxide("CP(C)C"), smiles("CP(=O)(C)C"));
}

#[test]
fn a_wrong_valence_and_a_lost_group_are_refused() {
    // 2,2,2-trichloropropane
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let chloro = sample.substituent(word, "-Cl");
    sample.at(chloro, &["2", "2", "2"]);
    sample.times(chloro, 3);
    sample.root(word, CHAIN, "CCC");
    assert_contradiction(sample);
    // 5-chloropropane
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let chloro = sample.substituent(word, "-Cl");
    sample.at(chloro, &["5"]);
    sample.root(word, CHAIN, "CCC");
    assert_contradiction(sample);
    // Two roots with no bond between them
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    sample.root(word, CHAIN, "CCC");
    sample.root(word, CHAIN, "CCC");
    assert_contradiction(sample);
}

#[test]
fn a_polymer_is_not_covered() {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Polymer);
    sample.word(words, WordKind::Polymer, "poly");
    assert!(matches!(sample.refusal(), Refusal::NotCovered(_)));
}

#[test]
fn deep_brackets_need_no_deep_stack() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let mut parent = word;
    for _ in 0..10_000 {
        parent = sample.bracket(parent, BracketOrigin::Written);
    }
    sample.substituent(parent, "-Cl");
    sample.root(word, CHAIN, "C");
    sample.budget = Budget::new(&Limits {
        max_work: u64::MAX,
        ..Limits::default()
    });
    let read = move || sample.structure();
    let thread = std::thread::Builder::new().stack_size(1 << 20);
    let found = thread.spawn(read).unwrap().join().unwrap();
    assert_eq!(found, smiles("CCl"));
}

#[test]
fn many_copies_reach_the_limit_on_atoms() {
    let mut sample = Sample::new();
    let word = simple(&mut sample);
    let chain = sample.substituent(word, "-CCCCCCCCCC");
    sample.times(chain, 1_000);
    sample.root(word, CHAIN, "CC");
    assert_eq!(sample.refusal(), Refusal::LimitReached(Limit::Atoms));
}
