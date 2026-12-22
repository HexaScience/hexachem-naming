//! One case for each way in which words go together that the other tests do not have. The names are
//! those that the comments of `StructureBuilder` and of the word rules give as examples.

use super::samples::{CHAIN, ELEMENT, RING, SUBSTITUENT, Sample, smiles};
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{InnerPositions, NodeId};
use crate::tree::functions::{FunctionalClass, FunctionalGroupKind};
use crate::tree::groups::{GroupKind, GroupSubkind, Notation, OxidationStates};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::word_rules::{WordKind, WordRule};

const ACID: (GroupKind, GroupSubkind) = (GroupKind::AcidStem, GroupSubkind::None);
const AMINO_ACID: (GroupKind, GroupSubkind) = (GroupKind::AminoAcid, GroupSubkind::None);

fn sample(rule: WordRule) -> (Sample, NodeId) {
    let mut sample = Sample::new();
    let words = sample.words(rule);
    (sample, words)
}

/// A word with one root.
fn full(sample: &mut Sample, words: NodeId, kind: (GroupKind, GroupSubkind), text: &str) -> NodeId {
    let word = sample.word(words, WordKind::Full, "");
    sample.root(word, kind, text)
}

/// A word with one substituent.
fn radical(sample: &mut Sample, words: NodeId, structure: &str) -> NodeId {
    let word = sample.word(words, WordKind::Substituent, "");
    sample.substituent(word, structure)
}

fn assert_contradiction(sample: Sample) {
    let refusal = sample.refusal();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal:?}");
}

#[test]
fn glycols_and_their_ethers() {
    // ethylene glycol, and ethylene chlorohydrin
    for (first, expected) in [("O", "OCCO"), ("Cl", "ClCCO")] {
        let (mut sample, words) = sample(WordRule::Glycol);
        radical(&mut sample, words, "-CC-");
        let class = FunctionalClass::Glycol(Notation::new(first));
        sample.class(words, class, "glycol");
        assert_eq!(sample.structure(), smiles(expected));
    }
    let (mut wrong, words) = sample(WordRule::Glycol);
    radical(&mut wrong, words, "-CC");
    let class = FunctionalClass::Glycol(Notation::new("O"));
    wrong.class(words, class, "glycol");
    assert_contradiction(wrong);
    // ethylene glycol ethyl methyl ether
    let (mut ether, words) = sample(WordRule::GlycolEther);
    full(&mut ether, words, CHAIN, "OCCO");
    radical(&mut ether, words, "-CC");
    radical(&mut ether, words, "-C");
    ether.word(words, WordKind::FunctionalTerm, "ether");
    assert_eq!(ether.structure(), smiles("CCOCCOC"));
}

#[test]
fn an_alcohol_and_an_acid_make_an_ester() {
    // ethanol acetate
    let (mut ester, words) = sample(WordRule::PotentialAlcoholEster);
    full(&mut ester, words, CHAIN, "CCO");
    let acid = full(&mut ester, words, ACID, "CC(=O)[O-]");
    ester.acid(acid, &[3]);
    assert_eq!(ester.structure(), smiles("CCOC(=O)C"));
    // acetic acid ethyl ester
    let (mut ester, words) = sample(WordRule::FunctionalClassEster);
    let acid = full(&mut ester, words, ACID, "CC(=O)O");
    ester.acid(acid, &[3]);
    radical(&mut ester, words, "-CC");
    ester.class(words, FunctionalClass::Ester, "ester");
    assert_eq!(ester.structure(), smiles("CCOC(=O)C"));
    // ethylene diacetate
    let (mut ester, words) = sample(WordRule::MultiEster);
    radical(&mut ester, words, "-CC-");
    for _ in 0..2 {
        let acid = full(&mut ester, words, ACID, "CC(=O)[O-]");
        ester.acid(acid, &[3]);
    }
    assert_eq!(ester.structure(), smiles("CC(=O)OCCOC(=O)C"));
}

#[test]
fn peptides_close_a_ring_and_amines_take_acids() {
    // cyclo(glycylglycyl)
    let (mut ring, words) = sample(WordRule::CyclicPeptide);
    ring.word(words, WordKind::FunctionalTerm, "cyclo");
    let word = ring.word(words, WordKind::Substituent, "");
    for _ in 0..2 {
        ring.unit(word, Part::Substituent, AMINO_ACID, "NCC(=O)-");
    }
    assert_eq!(ring.doubtful_structure().0, smiles("N1CC(=O)NCC1=O"));
    // glycine-N,N-diacetic acid
    let (mut amine, words) = sample(WordRule::AmineDiConjunctiveSuffix);
    let glycine = full(&mut amine, words, AMINO_ACID, "NCC(=O)O");
    let fragment = amine.draft.fragment(amine.group(glycine)).unwrap();
    let data = amine.draft.workshop.fragment_mut(fragment);
    data.entry = data.first_atom();
    for _ in 0..2 {
        full(&mut amine, words, ACID, "CC(=O)O");
    }
    let expected = smiles("OC(=O)CN(CC(=O)O)CC(=O)O");
    assert_eq!(amine.structure(), expected);
}

#[test]
fn carbonyls_lose_their_oxygen() {
    let kind = FunctionalGroupKind::CarbonylReplacement;
    // butane-2,3-dione dioxime
    let (mut oxime, words) = sample(WordRule::CarbonylDerivative);
    full(&mut oxime, words, CHAIN, "CC(=O)C(=O)C");
    oxime.function(words, kind, "=NO", Some(2));
    assert_eq!(oxime.structure(), smiles("CC(=NO)C(=NO)C"));
    // acetone phenylhydrazone
    let (mut hydrazone, words) = sample(WordRule::CarbonylDerivative);
    full(&mut hydrazone, words, CHAIN, "CC(=O)C");
    let word = hydrazone.word(words, WordKind::Full, "");
    hydrazone.substituent(word, "-c1ccccc1");
    hydrazone.root(word, CHAIN, "=NN");
    assert_eq!(hydrazone.structure(), smiles("CC(C)=NNc1ccccc1"));
    // propane oxime
    let (mut wrong, words) = sample(WordRule::CarbonylDerivative);
    full(&mut wrong, words, CHAIN, "CCC");
    wrong.function(words, kind, "=NO", None);
    assert_contradiction(wrong);
}

#[test]
fn a_functional_word_joins_two_ends() {
    let joined = |radicals: &[&str], linker: &str| {
        let (mut sample, words) = sample(WordRule::DivalentGroup);
        for structure in radicals {
            radical(&mut sample, words, structure);
        }
        sample.function(words, FunctionalGroupKind::Divalent, linker, None);
        sample
    };
    // tetramethylene sulfone, diethyl peroxide and carbonyl sulfide
    let found = joined(&["-CCCC-"], "S(=O)=O").structure();
    assert_eq!(found, smiles("C1CCCS1(=O)=O"));
    let found = joined(&["-CC", "-CC"], "OO-").structure();
    assert_eq!(found, smiles("CCOOCC"));
    let found = joined(&["-C(=O)-"], "S").structure();
    assert_eq!(found, smiles("O=C=S"));
    assert_contradiction(joined(&["-CC-C-", "-C"], "O"));
}

#[test]
fn halides_follow_the_number_of_places() {
    let kind = FunctionalGroupKind::Monovalent;
    // ethylene chloride and ethylene dichloride are the same, and a trichloride does not fit
    let halide = |count: Option<u16>| {
        let (mut sample, words) = sample(WordRule::MonovalentGroup);
        radical(&mut sample, words, "-CC-");
        sample.function(words, kind, "Cl", count);
        sample
    };
    assert_eq!(halide(None).structure(), smiles("ClCCCl"));
    assert_eq!(halide(Some(2)).structure(), smiles("ClCCCl"));
    assert_contradiction(halide(Some(3)));
    // silicon chloride, and carbon pentachloride
    let compound = |element: &str, count: Option<u16>| {
        let (mut sample, words) = sample(WordRule::AdditionCompound);
        full(&mut sample, words, ELEMENT, element);
        sample.function(words, kind, "Cl", count);
        sample
    };
    let found = compound("[Si]", None).structure();
    assert_eq!(found, smiles("Cl[Si](Cl)(Cl)Cl"));
    assert_contradiction(compound("C", Some(5)));
}

#[test]
fn an_anhydride_can_have_two_acids_or_a_ring() {
    let anhydride = |acids: &[(&str, &[usize])]| {
        let (mut sample, words) = sample(WordRule::Anhydride);
        for (structure, sites) in acids {
            let acid = full(&mut sample, words, ACID, structure);
            sample.acid(acid, sites);
        }
        sample.function(words, FunctionalGroupKind::Anhydride, "O", None);
        sample.structure()
    };
    // acetic propanoic anhydride
    let found = anhydride(&[("CC(=O)O", &[3]), ("CCC(=O)O", &[4])]);
    assert_eq!(found, smiles("CC(=O)OC(=O)CC"));
    // butanedioic anhydride
    let found = anhydride(&[("OC(=O)CCC(=O)O", &[0, 7])]);
    assert_eq!(found, smiles("O=C1CCC(=O)O1"));
}

#[test]
fn an_oxidation_number_gives_the_charge() {
    // iron(III) chloride
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Simple);
    let iron = full(&mut sample, words, ELEMENT, "[Fe]");
    let node = sample.group(iron);
    let group = sample.draft.tree.node_mut(node).part.group_mut().unwrap();
    let common = vec![2, 3];
    group.oxidation = Some(OxidationStates { common, highest: 6 });
    let fragment = sample.draft.fragment(node).unwrap();
    let shop = &mut sample.draft.workshop;
    let atom = shop.fragment(fragment).first_atom().unwrap();
    shop.atom_mut(atom).oxidation = Some(3);
    let words = sample.words(WordRule::Simple);
    full(&mut sample, words, ELEMENT, "[Cl-]");
    let expected = smiles("[Fe+3].[Cl-].[Cl-].[Cl-]");
    assert_eq!(sample.structure(), expected);
}

#[test]
fn a_metal_binds_up_to_its_usual_oxidation_state() {
    // tetramethyltin, and pentamethyltin
    let tin = |count: u16| {
        let (mut sample, words) = sample(WordRule::Simple);
        let word = sample.word(words, WordKind::Full, "");
        let methyl = sample.substituent(word, "-C");
        sample.times(methyl, count);
        let metal = sample.root(word, ELEMENT, "[Sn]");
        let fragment = sample.draft.fragment(sample.group(metal)).unwrap();
        let fragment = sample.draft.workshop.fragment_mut(fragment);
        fragment.usual_oxidation = Some(4);
        sample
    };
    assert_eq!(tin(4).structure(), smiles("C[Sn](C)(C)C"));
    assert_contradiction(tin(5));
}

#[test]
fn a_ratio_in_the_name_is_kept() {
    // ethane--water (1/2)
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Simple);
    full(&mut sample, words, CHAIN, "CC");
    let words = sample.words(WordRule::Simple);
    full(&mut sample, words, CHAIN, "O");
    let Part::Words(words) = &mut sample.draft.tree.node_mut(words).part else {
        panic!("this is a group of words");
    };
    words.amount = Some(2);
    assert_eq!(sample.structure(), smiles("CC.O.O"));
}

#[test]
fn oxido_depends_on_its_neighbour() {
    let oxido = |structure: &str, place: &str| {
        let (mut sample, words) = sample(WordRule::Simple);
        let word = sample.word(words, WordKind::Full, "");
        let kind = (SUBSTITUENT.0, GroupSubkind::OxidoLike);
        let unit = sample.unit(word, Part::Substituent, kind, "-[O-]");
        sample.at(unit, &[place]);
        sample.root(word, RING, structure);
        sample.structure()
    };
    assert_eq!(oxido("n1ccccc1", "1"), smiles("[O-][n+]1ccccc1"));
    assert_eq!(oxido("CP(C)C", "2"), smiles("CP(=O)(C)C"));
}

#[test]
fn a_joiner_binds_three_layers() {
    // 1,1'-[ethane-1,2-diylbis(oxy)]dibenzene
    let (mut sample, words) = sample(WordRule::Simple);
    let word = sample.word(words, WordKind::Full, "");
    let bracket = sample.bracket(word, BracketOrigin::Written);
    let ethylene = sample.substituent(bracket, "-CC-");
    sample.joins_several(ethylene);
    let oxy = sample.substituent(bracket, "-O-");
    sample.joins_several(oxy);
    sample.times(oxy, 2);
    let benzene = sample.root(word, RING, "c1ccccc1");
    let places = ["1", "1'"].map(crate::locant::Locant::from_normal);
    sample.draft.tree.node_mut(benzene).inner = InnerPositions::Given(places.to_vec());
    sample.times(benzene, 2);
    let expected = smiles("c1ccccc1OCCOc1ccccc1");
    assert_eq!(sample.structure(), expected);
}

#[test]
fn an_acid_can_carry_an_ester_of_another_element() {
    // thioacetic acid S-ethyl ester, and a position that no acid has
    let ester = |place: &str| {
        let (mut sample, words) = sample(WordRule::FunctionalClassEster);
        let acid = full(&mut sample, words, ACID, "CC(=O)S");
        sample.acid(acid, &[3]);
        let ethyl = radical(&mut sample, words, "-CC");
        let word = sample.draft.tree.parent(ethyl).unwrap();
        sample.at(word, &[place]);
        sample.class(words, FunctionalClass::Ester, "ester");
        sample
    };
    assert_eq!(ester("S").structure(), smiles("CC(=O)SCC"));
    assert_contradiction(ester("N"));
}

#[test]
fn a_dithioacetal_has_two_sulfur_atoms() {
    let (mut sample, words) = sample(WordRule::Acetal);
    full(&mut sample, words, CHAIN, "CC=O");
    radical(&mut sample, words, "-CC-");
    let class = FunctionalClass::Acetal([Element::SULFUR; 2]);
    sample.class(words, class, "dithioacetal");
    assert_eq!(sample.structure(), smiles("CC1SCCS1"));
}
