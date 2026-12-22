//! What the prefixes and endings of a group change on it. The structures follow from the IUPAC
//! recommendations of 2013, unless a test names a case of OPSIN.

use super::samples::{CHAIN, RING, SUBSTITUENT, Sample, smiles};
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::options::Radicals;
use crate::reading::Refusal;
use crate::tree::arena::{Node, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, Notation};
use crate::tree::part::Part;
use crate::tree::terms::{Heteroatom, Hydro, IsotopeSystem, Subtraction};
use crate::tree::word_rules::{WordKind, WordRule};

type Kind = (GroupKind, GroupSubkind);

/// A name of one root with these parts, each with its positions.
fn root_with(kind: Kind, structure: &str, parts: &[(Part, &[&str])]) -> Sample {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Simple);
    let word = sample.word(words, WordKind::Full, "");
    let root = sample.root(word, kind, structure);
    for (part, locants) in parts {
        sample.part(root, part.clone(), locants);
    }
    sample
}

fn structure(kind: Kind, text: &str, parts: &[(Part, &[&str])]) -> String {
    root_with(kind, text, parts).structure()
}

fn doubtful(kind: Kind, text: &str, parts: &[(Part, &[&str])]) -> (String, usize) {
    root_with(kind, text, parts).doubtful_structure()
}

fn assert_refused(kind: Kind, text: &str, parts: &[(Part, &[&str])]) {
    let refusal = root_with(kind, text, parts).refusal();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal:?}");
}

fn heteroatom(structure: &str, lambda: Option<u8>) -> Part {
    let structure = Notation::new(structure);
    Part::Heteroatom(Heteroatom { structure, lambda })
}

const HYDRO: Part = Part::Hydro(Hydro::Hydro);
const DEHYDRO: Part = Part::Subtraction(Subtraction::Dehydro);
const DOUBLE: Part = Part::Unsaturation(BondOrder::Double);
const TRIPLE: Part = Part::Unsaturation(BondOrder::Triple);
const BENZENE: &str = "c1ccccc1";

/// `HeteroAtomReplacementTest`: the charge, and the hydrogens that substituents can replace.
#[test]
fn a_heteroatom_brings_its_charge_and_hydrogens() {
    let cases = [
        ("S", 0, 2),
        ("[SH3+]", 1, 3),
        ("[SH+]", 1, 1),
        ("[SH-]", -1, 1),
        ("[SH3-]", -1, 3),
        ("[NH4+]", 1, 4),
    ];
    for (text, charge, hydrogens) in cases {
        let mut sample = root_with(CHAIN, "C", &[]);
        let group = sample.draft.tree.groups(Tree::root()).next();
        let fragment = sample.draft.fragment(group.unwrap()).unwrap();
        let structure = Notation::new(text);
        let new = Heteroatom {
            structure,
            lambda: None,
        };
        let place = Locant::from_normal("1");
        let budget = &mut sample.budget;
        sample
            .draft
            .replace_at(fragment, &place, &new, budget)
            .unwrap();
        let shop = &sample.draft.workshop;
        let atom = shop.fragment(fragment).first_atom().unwrap();
        assert_eq!(shop.atom(atom).charge, charge, "{text}");
        assert_eq!(shop.substitutable_hydrogens(atom), hydrogens, "{text}");
    }
}

#[test]
fn heteroatoms_replace_carbon() {
    let oxa = heteroatom("O", None);
    // 3-oxapentane, oxacyclohexane and 1,4-dioxacyclohexane
    let found = structure(CHAIN, "CCCCC", &[(oxa.clone(), &["3"])]);
    assert_eq!(found, smiles("CCOCC"));
    let found = structure(CHAIN, "C1CCCCC1", &[(oxa.clone(), &[])]);
    assert_eq!(found, smiles("O1CCCCC1"));
    let places: [(Part, &[&str]); 2] = [(oxa.clone(), &["1"]), (oxa.clone(), &["4"])];
    assert_eq!(structure(CHAIN, "C1CCCCC1", &places), smiles("O1CCOCC1"));
    // Oxapentane does not say where, and oxygen is not replaced by oxygen.
    let (_, doubts) = doubtful(CHAIN, "CCCCC", &[(oxa.clone(), &[])]);
    assert_eq!(doubts, 1);
    assert_refused(CHAIN, "COC", &[(oxa, &["2"])]);
    // 1-lambda6-thiacyclohexane
    let thia = heteroatom("S", Some(6));
    let mut sample = root_with(CHAIN, "C1CCCCC1", &[(thia, &["1"])]);
    let molecule = sample.finish(Radicals::Refuse).unwrap();
    let atoms = molecule.atoms().iter();
    let sulfur = atoms.filter(|atom| atom.element == Element::SULFUR);
    assert_eq!(sulfur.map(|atom| atom.hydrogens).collect::<Vec<_>>(), [4]);
}

#[test]
fn unsaturation_finds_its_bond() {
    assert_eq!(structure(CHAIN, "CC", &[(DOUBLE, &[])]), smiles("C=C"));
    assert_eq!(structure(CHAIN, "CC", &[(TRIPLE, &["1"])]), smiles("C#C"));
    let found = structure(CHAIN, "C1CCCCC1", &[(DOUBLE, &[])]);
    assert_eq!(found, smiles("C1=CCCCC1"));
    // buta-1,3-diene, and bicyclodecene with a double position
    let places: [(Part, &[&str]); 2] = [(DOUBLE, &["1"]), (DOUBLE, &["3"])];
    assert_eq!(structure(CHAIN, "CCCC", &places), smiles("C=CC=C"));
    let decalin = "C1CCCC2CCCCC12";
    let found = structure(CHAIN, decalin, &[(DOUBLE, &["5(10)"])]);
    assert_eq!(found, smiles("C1CCCC2=C1CCCC2"));
    let (_, doubts) = doubtful(CHAIN, "CCCCC", &[(DOUBLE, &[])]);
    assert_eq!(doubts, 1);
    assert_refused(CHAIN, "CC", &[(DOUBLE, &["2"])]);
    assert_refused(CHAIN, "C", &[(DOUBLE, &[])]);
}

#[test]
fn hydro_and_dehydro_change_the_double_bonds() {
    let perhydro = Part::Hydro(Hydro::Perhydro);
    let found = structure(RING, BENZENE, &[(perhydro.clone(), &[])]);
    assert_eq!(found, smiles("C1CCCCC1"));
    assert_refused(RING, BENZENE, &[(perhydro, &[]), (HYDRO, &[])]);
    // hexahydrobenzene, tetrahydrobenzene and dihydrobenzene
    let hydro: (Part, &[&str]) = (HYDRO, &[]);
    let found = structure(RING, BENZENE, &vec![hydro.clone(); 6]);
    assert_eq!(found, smiles("C1CCCCC1"));
    let (found, doubts) = doubtful(RING, BENZENE, &vec![hydro.clone(); 4]);
    assert_eq!((found, doubts), (smiles("C1CCCC=C1"), 1));
    assert_refused(RING, BENZENE, &vec![hydro; 7]);
    assert_refused(CHAIN, "CC", &[(HYDRO, &["1"])]);
    // 1,2-didehydrobenzene and 1,2-didehydrocyclohexane
    let places: [(Part, &[&str]); 2] = [(DEHYDRO, &["1"]), (DEHYDRO, &["2"])];
    assert_eq!(structure(RING, BENZENE, &places), smiles("C1#CC=CC=C1"));
    assert_eq!(structure(RING, "C1CCCCC1", &places), smiles("C1=CCCCC1"));
    assert_refused(RING, "C1CCCCC1", &places[..1]);
}

#[test]
fn subtraction_takes_atoms_away() {
    // 1,4-anhydro on butane-1,4-diol, with the oxygens as they stand in the text
    let anhydro = Part::Subtraction(Subtraction::Anhydro);
    let found = structure(CHAIN, "OCCCCO", &[(anhydro.clone(), &["2", "5"])]);
    assert_eq!(found, smiles("O1CCCC1"));
    assert_refused(CHAIN, "OCCCCO", &[(anhydro, &["2"])]);
    let deoxy = Part::Subtraction(Subtraction::Deoxy(Element::OXYGEN));
    let found = structure(CHAIN, "OCCO", &[(deoxy.clone(), &[])]);
    assert_eq!(found, smiles("CCO"));
    let (_, doubts) = doubtful(CHAIN, "OCCCC(O)C", &[(deoxy.clone(), &[])]);
    assert_eq!(doubts, 1);
    assert_refused(CHAIN, "CC", &[(deoxy, &["1"])]);
    // 1-deazapyridine
    let deaza = Part::Subtraction(Subtraction::Heteroatom(Element::NITROGEN));
    let found = structure(RING, "n1ccccc1", &[(deaza, &["1"])]);
    assert_eq!(found, smiles(BENZENE));
    // A sugar gets a ketone from one dehydro.
    let sugar = (GroupKind::Carbohydrate, GroupSubkind::None);
    let found = structure(sugar, "OCC(O)C", &[(DEHYDRO, &["3"])]);
    assert_eq!(found, smiles("OCC(=O)C"));
}

#[test]
fn isotopes_go_to_their_atoms() {
    let labelled = |structure: &str, text: &str, system: IsotopeSystem| {
        let mut sample = root_with(CHAIN, structure, &[]);
        let group = sample.draft.tree.groups(Tree::root()).next().unwrap();
        let root = sample.draft.tree.parent(group).unwrap();
        let term = Node::new(Part::WrittenIsotopes(system), text);
        sample.draft.tree.append_new(root, term).unwrap();
        sample
    };
    let iupac = IsotopeSystem::Iupac;
    let found = labelled("CCC", "2-14C", iupac).structure();
    assert_eq!(found, smiles("C[14CH2]C"));
    let found = labelled("CC", "1-2H1", iupac).structure();
    assert_eq!(found, smiles("[2H]CC"));
    let found = labelled("C", "-d4", IsotopeSystem::Boughton).structure();
    assert_eq!(found, smiles("[2H]C([2H])([2H])[2H]"));
    let refusal = labelled("CCC", "2-15N", iupac).refusal();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal:?}");
}

#[test]
fn a_bridge_binds_twice() {
    // 2,3-epoxybutane, and epoxyethane
    let epoxy = |structure: &str, locants: &[&str]| {
        let mut sample = Sample::new();
        let words = sample.words(WordRule::Simple);
        let word = sample.word(words, WordKind::Full, "");
        let kind = (SUBSTITUENT.0, GroupSubkind::EpoxyLike);
        let unit = sample.unit(word, Part::Substituent, kind, "-O-");
        let fragment = sample.draft.fragment(sample.group(unit)).unwrap();
        if let [first, second] = *locants {
            // The components give both positions to the ends, and the first one to the part too.
            sample.at(unit, &[first]);
            let bridge = sample.draft.workshop.fragment_mut(fragment);
            bridge.open_ends[0].locant = Some(Locant::from_normal(first));
            bridge.open_ends[1].locant = Some(Locant::from_normal(second));
        }
        sample.root(word, CHAIN, structure);
        sample
    };
    let found = epoxy("CCCC", &["2", "3"]).structure();
    assert_eq!(found, smiles("CC1OC1C"));
    assert_eq!(epoxy("CC", &[]).structure(), smiles("C1OC1"));
    let refusal = epoxy("C", &[]).refusal();
    assert!(matches!(refusal, Refusal::Contradiction(_)), "{refusal:?}");
}
