//! Whole names, from the draft that the components leave to the finished molecule. The structures
//! are those of the corpus, and the other cases are those of OPSIN's `StereochemistryTest`.
//!
//! The parts of each name are written by hand: the terms, the position and the atoms.

use std::collections::HashSet;

use super::finish;
use super::inchi::Published;
use crate::assembly::join;
use crate::assembly::samples::{CHAIN, RING, Sample};
use crate::locant::Locant;
use crate::molecule::{Molecule, Side, StereoGroup};
use crate::options::Radicals;
use crate::reading::{Doubt, Refusal};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::FaceAtom;
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{
    Axial, BridgeSide, Certainty, ChiralSymbol, CisTrans, DoubleBondSymbol, FaceSide, Handed,
    IsotopeSystem, StereoTerm, WrittenStereo,
};
use crate::tree::word_rules::{WordKind, WordRule};

/// The terms in front of a group, its position, and its atoms, which are numbered from 1. An
/// isotope term can follow the atoms.
type Unit<'a> = (&'a str, &'a str, &'a str);

/// What package F makes of `2R`, `RS`, `cis`, `(+)` and the like.
fn term(text: &str) -> Node {
    use Certainty::{Absolute, Racemic, Relative};
    use ChiralSymbol::{R, S};

    let word = text.trim_start_matches(|letter: char| letter.is_ascii_digit());
    let chiral = |symbol, certainty| StereoTerm::Chiral { symbol, certainty };
    let meaning = match word {
        "R" => chiral(R, Absolute),
        "S" => chiral(S, Absolute),
        "RS" => chiral(R, Racemic),
        "SR" => chiral(S, Racemic),
        "R*" => chiral(R, Relative),
        "S*" => chiral(S, Relative),
        "E" => StereoTerm::DoubleBond(DoubleBondSymbol::E),
        "Z" => StereoTerm::DoubleBond(DoubleBondSymbol::Z),
        "EZ" => StereoTerm::OpenDoubleBond,
        "rac" => StereoTerm::Racemic,
        "rel" => StereoTerm::Relative,
        "(+)" | "(+/-)" => StereoTerm::OpticalRotation,
        "r-1,t-2" => StereoTerm::Written(WrittenStereo::RelativeCisTrans),
        _ => {
            let cis_trans = CisTrans::from_table(word).map(StereoTerm::CisTrans);
            let face = || FaceSide::from_table(word).map(StereoTerm::Face);
            let bridge = || BridgeSide::from_table(word).map(StereoTerm::Bridge);
            let handed = || Handed::from_table(&word.to_lowercase()).map(StereoTerm::Handed);
            let certainty = Absolute;
            let axial = Axial::from_table(word);
            let axial = axial.map(|symbol| StereoTerm::Axial { symbol, certainty });
            let found = cis_trans.or_else(face).or_else(bridge).or(axial);
            found.or_else(handed).unwrap()
        }
    };
    let mut node = Node::new(Part::Stereo(meaning), text);
    let position = text.strip_suffix(word).unwrap();
    if !position.is_empty() {
        node.locants = vec![Locant::from_normal(position)];
    }
    node
}

fn add_terms(sample: &mut Sample, holder: NodeId, terms: &str) {
    for text in terms.split_whitespace().rev() {
        let node = sample.draft.tree.add(term(text));
        sample.draft.tree.prepend(holder, node).unwrap();
    }
}

fn add_unit(sample: &mut Sample, parent: NodeId, part: &Part, unit: Unit<'_>) -> NodeId {
    let (terms, position, atoms) = unit;
    let (atoms, isotopes) = atoms.split_once(' ').unwrap_or((atoms, ""));
    let node = if *part == Part::Substituent {
        sample.substituent(parent, atoms)
    } else {
        let kind = if atoms.contains('1') { RING } else { CHAIN };
        sample.root(parent, kind, atoms)
    };
    if !isotopes.is_empty() {
        let isotopes = Node::new(Part::WrittenIsotopes(IsotopeSystem::Iupac), isotopes);
        let isotopes = sample.draft.tree.add(isotopes);
        sample.draft.tree.prepend(node, isotopes).unwrap();
    }
    if !position.is_empty() {
        sample.at(node, &[position]);
    }
    add_terms(sample, node, terms);
    node
}

/// A word whose last part is the root.
fn add_compound(sample: &mut Sample, words: NodeId, units: &[Unit<'_>]) -> NodeId {
    let word = sample.word(words, WordKind::Full, "");
    let (root, substituents) = units.split_last().unwrap();
    for unit in substituents {
        add_unit(sample, word, &Part::Substituent, *unit);
    }
    add_unit(sample, word, &Part::Root, *root)
}

/// A name of one word.
fn simple(units: &[Unit<'_>]) -> Sample {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Simple);
    add_compound(&mut sample, words, units);
    sample
}

/// An ester of two words. The last atom of the acid is the one that binds.
fn ester(alkyl: Unit<'_>, acid: &[Unit<'_>]) -> Sample {
    let mut sample = Sample::new();
    let words = sample.words(WordRule::Ester);
    let word = sample.word(words, WordKind::Substituent, "");
    add_unit(&mut sample, word, &Part::Substituent, alkyl);
    let root = add_compound(&mut sample, words, acid);
    let fragment = sample.draft.fragment(sample.group(root)).unwrap();
    let last = sample.draft.workshop.fragment(fragment).atoms().len() - 1;
    sample.acid(root, &[last]);
    sample
}

fn read(sample: &mut Sample) -> Result<Molecule, Refusal> {
    join(&mut sample.draft, &mut sample.budget)?;
    finish(&mut sample.draft, Radicals::Refuse, &mut sample.budget)
}

#[track_caller]
fn certain(mut sample: Sample) -> Molecule {
    let molecule = read(&mut sample).unwrap();
    assert_eq!(sample.draft.doubts, []);
    molecule
}

#[track_caller]
fn assert_published(name: &str, sample: Sample) {
    let molecule = certain(sample);
    assert!(Published::of(name).is(&molecule), "{name}: {molecule:?}");
}

#[track_caller]
fn assert_all_published(cases: &[(&str, &[Unit<'_>])]) {
    for (name, units) in cases {
        assert_published(name, simple(units));
    }
}

const PHENYL: &str = "-c1ccccc1";

#[test]
fn d_and_l_are_for_a_centre_that_substitution_made() {
    let butyric = "C(CCC)(=O)O";
    let serine = [("D", "2", "-N"), ("", "3", "-O"), ("", "", "C(CC)(=O)O")];
    let proline = [("L", "", "N1C(CCC1=O)C(=O)O")];
    assert_all_published(&[
        ("D-2-amino-3-hydroxypropanoic acid", &serine),
        (
            "L-2-phenylglycine",
            &[("L", "2", PHENYL), ("", "", "C(CN)(=O)O")],
        ),
        (
            "L-2-Aminobutyric acid",
            &[("L", "2", "-N"), ("", "", butyric)],
        ),
        (
            "D-2-Aminobutyric acid",
            &[("D", "2", "-N"), ("", "", butyric)],
        ),
        ("L-5-oxopyrrolidine-2-carboxylic acid", &proline),
    ]);
}

#[test]
fn rings_have_the_configurations_of_the_corpus() {
    let ring = ("", "", "C1CCCCC1");
    let acid = ("", "", "C1(CC1)C(=O)O");
    assert_all_published(&[
        (
            "cis-(1R,2S)-cyclobutane-1,2-diol",
            &[("cis 1R 2S", "", "C1(C(CC1)O)O")],
        ),
        (
            "cis-(1R,2S)-cyclodecane-1,2-diol",
            &[("cis 1R 2S", "", "C1(C(CCCCCCCC1)O)O")],
        ),
        (
            "cis-(1R,3S)-cyclohexane-1,3-diol",
            &[("cis 1R 3S", "", "C1(CC(CCC1)O)O")],
        ),
        (
            "trans-(1R,2R)-cyclohexane-1,2-diol",
            &[("trans 1R 2R", "", "C1(C(CCCC1)O)O")],
        ),
        (
            "cis-(1S)-1,2-dimethylcyclohexane",
            &[("cis 1S", "1", "-C"), ("", "2", "-C"), ring],
        ),
        (
            "cis-1,2-dimethylcyclohexane",
            &[("cis", "1", "-C"), ("", "2", "-C"), ring],
        ),
        (
            "trans-(1S,2S)-1,2-dimethylcyclohexane",
            &[("trans 1S 2S", "1", "-C"), ("", "2", "-C"), ring],
        ),
        (
            "cis-(1S,2R)-2-phenylcyclopropane-1-carboxylic acid",
            &[("cis 1S 2R", "2", PHENYL), acid],
        ),
        (
            "trans-(1R,2R)-2-phenylcyclopropane-1-carboxylic acid",
            &[("trans 1R 2R", "2", PHENYL), acid],
        ),
        // One centre of the ring is known from the table.
        (
            "cis-4-hydroxy-L-proline",
            &[("cis", "6", "-O"), ("", "", "OC(=O)[C@@H]1CCCN1")],
        ),
    ]);
}

#[test]
fn terms_without_a_position_have_the_configurations_of_the_corpus() {
    let phosphino = "-P(c1ccccc1OC)c1ccccc1";
    let damascone = "C(C=CC)(=O)C1=C(C)CCCC1(C)C";
    assert_all_published(&[
        (
            "1,2-Bis((S)-(2-methoxyphenyl)(phenyl)phosphino)ethane",
            &[("S", "1", phosphino), ("S", "2", phosphino), ("", "", "CC")],
        ),
        ("(R)-limonene", &[("R", "", "CC1=CCC(CC1)C(C)=C")]),
        ("(S)-limonene", &[("S", "", "CC1=CCC(CC1)C(C)=C")]),
        ("(R)-muscone", &[("R", "", "C1(CC(CCCCCCCCCCCC1)C)=O")]),
        ("(E)-beta-damascone", &[("E", "", damascone)]),
        ("(Z)-beta-damascone", &[("Z", "", damascone)]),
    ]);
}

/// Isotopes are on their atoms before the terms are used.
#[test]
fn isotopes_and_open_centres_have_the_configurations_of_the_corpus() {
    assert_all_published(&[
        ("(2S)-(2-²H)butan-2-ol", &[("2S", "", "CC(CC)O 2-2H")]),
        (
            "(2E)-1-chloro(2-²H)but-2-ene",
            &[("2E", "1", "-Cl"), ("", "", "CC=CC 2-2H")],
        ),
        (
            "(2R,3R)-3-chloro(2-²H1)butan-2-ol",
            &[("2R 3R", "3", "-Cl"), ("", "", "CC(CC)O 2-2H1")],
        ),
    ]);
}

/// The comparison itself: a mirror image and a molecule that says less are different.
#[test]
fn another_configuration_is_not_the_one_of_the_corpus() {
    let d_acid = Published::of("D-2-Aminobutyric acid");
    let cis = Published::of("cis-(1R,3S)-cyclohexane-1,3-diol");
    for (terms, expected) in [("D", true), ("L", false), ("", false)] {
        let units = [(terms, "2", "-N"), ("", "", "C(CCC)(=O)O")];
        assert_eq!(d_acid.is(&certain(simple(&units))), expected, "{terms}");
    }
    for (terms, expected) in [("1R 3S", true), ("1S 3R", true), ("1R 3R", false)] {
        let diol = certain(simple(&[(terms, "", "C1(CC(CCC1)O)O")]));
        assert_eq!(cis.is(&diol), expected, "{terms}");
    }
    let damascone = certain(simple(&[("E", "", "C(C=CC)(=O)C1=C(C)CCCC1(C)C")]));
    assert!(!Published::of("(Z)-beta-damascone").is(&damascone));
}

fn sides(molecule: &Molecule) -> Vec<Side> {
    let bonds = molecule.double_bonds().iter();
    bonds.map(|bond| bond.side).collect()
}

#[test]
fn a_term_can_stand_in_the_word_before() {
    let phosphoryl = ("", "2", "-NP(=O)(Cl)Oc1ccccc1");
    let acid = [phosphoryl, ("", "", "C(CC)(=O)O")];
    assert_published(
        "(2S)-butyl 2-(chloro(phenoxy)phosphorylamino)propanoate",
        ester(("2S", "", "-CCCC"), &acid),
    );
    // Here it stands in the acid.
    let acid = [
        ("R", "1", "-N"),
        ("", "1", "-c1ccc(F)cc1"),
        ("", "", "CC(=O)O"),
    ];
    assert_published(
        "methyl(R)-amino-(4-fluorophenyl)-acetate",
        ester(("", "", "-C"), &acid),
    );
    // (E)-ethyl but-2-enoate and cis-ethyl but-2-enoate
    let cases = [
        ("E", Side::Opposite),
        ("2E", Side::Opposite),
        ("cis", Side::Same),
    ];
    for (terms, side) in cases {
        let acid = [("", "", "C(C=CC)(=O)O")];
        let crotonate = certain(ester((terms, "", "-CC"), &acid));
        assert_eq!(sides(&crotonate), [side], "{terms}");
    }
    // cis-ethyl 2-methylcyclopropanecarboxylate
    let acid = [("", "2", "-C"), ("", "", "C1(CC1)C(=O)O")];
    let ring = certain(ester(("cis", "", "-CC"), &acid));
    assert_eq!(ring.centres().len(), 2);
}

/// The number of racemic, relative and absolute centres. `assertEnhancedStereo`
fn groups(molecule: &Molecule) -> [usize; 3] {
    let mut counts = [0; 3];
    for centre in molecule.centres() {
        let kind = match centre.group {
            StereoGroup::Racemic(_) => 0,
            StereoGroup::Relative(_) => 1,
            StereoGroup::Absolute => 2,
        };
        counts[kind] += 1;
    }
    counts
}

#[test]
fn racemic_and_relative_centres_are_counted() {
    // 2-(methylamino)-1-phenylpropan-1-ol
    let cases = [
        (
            "1RS 2SR",
            [2, 0, 0],
            "applyStereochemistryLocantedRSracemic",
        ),
        ("1R* 2S*", [0, 2, 0], "applyStereochemistryLocantedRSrel"),
        (
            "1RS 2R",
            [1, 0, 1],
            "applyStereochemistryLocantedPartialRac",
        ),
        (
            "1R* 2R",
            [0, 1, 1],
            "applyStereochemistryLocantedPartialRel",
        ),
        ("R* S", [0, 1, 1], "applyStereochemistryMultipleBrackets"),
        ("1S 2R", [0, 0, 2], "applyStereochemistryLocantedRS"),
        ("rac 1S 2R", [2, 0, 0], "rac for what is known"),
        ("rel 1S 2R", [0, 2, 0], "rel for what is known"),
        ("rac 1S", [1, 0, 1], "rac for the only centre that is left"),
    ];
    for (terms, expected, test) in cases {
        let units = [(terms, "2", "-NC"), ("", "1", PHENYL), ("", "", "C(CC)O")];
        let molecule = certain(simple(&units));
        assert_eq!(groups(&molecule), expected, "{test}");
        let numbers = molecule.centres().iter().map(|centre| centre.group);
        let numbers: HashSet<_> = numbers.collect();
        let kinds = expected.iter().filter(|count| **count > 0).count();
        assert_eq!(numbers.len(), kinds, "one group of each kind: {test}");
    }
    // 1-phenylethan-1-ol
    let cases = [
        ("rac", [1, 0, 0], "applyStereochemistryRacemicUnlocanted"),
        ("rel", [0, 1, 0], "applyStereochemistryRelUnlocanted"),
        ("RS", [1, 0, 0], "prefixTakesPrecedence"),
        ("R*", [0, 1, 0], "prefixTakesPrecedence"),
        ("", [0, 0, 0], "no term"),
    ];
    for (terms, expected, test) in cases {
        let ethanol = simple(&[(terms, "1", PHENYL), ("", "", "C(C)O")]);
        assert_eq!(groups(&certain(ethanol)), expected, "{test}");
    }
}

#[test]
fn rac_is_about_its_part_and_the_words_behind() {
    // `onlyApplyRacToPostfix`: alanyl-rac-alanine
    let alanyl = ("", "1", "-C(=O)[C@H](C)N");
    let peptide = simple(&[alanyl, ("rac", "", "N[C@@H](C)C(=O)O")]);
    assert_eq!(groups(&certain(peptide)), [1, 0, 1]);
    // `remoteRacSpecification`, with a smaller acid
    let alaninate = [("", "", "C([C@H](C)N)(=O)O")];
    let remote = ester(("rac", "", "-C(C)(C)C"), &alaninate);
    assert_eq!(groups(&certain(remote)), [1, 0, 0]);
}

/// `avoidCollisionOfRacemicDefinitions`, with another amino acid
#[test]
fn a_dl_has_a_group_of_its_own() {
    // The ester of butan-2-ol and 2-phenylglycine, as one word
    let units = [
        ("RS", "5", "-C(C)CC"),
        ("DL", "2", PHENYL),
        ("", "", "C(CN)(=O)O"),
    ];
    let molecule = certain(simple(&units));
    assert_eq!(groups(&molecule), [2, 0, 0]);
    let [one, other] = molecule.centres() else {
        panic!("two centres");
    };
    assert_ne!(one.group, other.group);
}

/// The disabled `applyStereochemistryRacemicMultipleUnlocanted`, and terms that are about nothing.
#[test]
fn what_is_left_out_is_a_doubt() {
    let left_out = |terms: &str, root: &str| {
        let mut sample = simple(&[(terms, "", root)]);
        let molecule = read(&mut sample).unwrap();
        (molecule.centres().len(), sample.draft.doubts)
    };
    let doubt = |term: &str| vec![Doubt::StereoLeftOut(term.to_owned())];
    // Nobody knows how the two centres stand to each other.
    assert_eq!(left_out("rac", "CC(O)C(N)CC"), (0, doubt("rac")));
    assert_eq!(left_out("rel", "CCO"), (0, doubt("rel")));
    assert_eq!(left_out("(+)", "CC(O)CC"), (0, doubt("(+)")));
    assert_eq!(left_out("R (+)", "CC(O)CC"), (1, doubt("(+)")));
}

/// The structure is the one of the corpus, but it cannot say that the centre is unknown.
#[test]
fn an_unknown_configuration_is_a_doubt() {
    let mut threonine = simple(&[("2xi", "", "C[C@@H](O)[C@H](N)C(=O)O")]);
    let molecule = read(&mut threonine).unwrap();
    assert!(Published::of("(3xi)-threonine").is(&molecule));
    let doubt = Doubt::StereoLeftOut("2xi".to_owned());
    assert_eq!(threonine.draft.doubts, [doubt]);
}

/// `applyStereochemistryPlusMinus` and `applyStereochemistryRacCis`, on names of the corpus, and
/// the doubt of `testAmbiguousStereoTerm`
#[test]
fn a_racemate_of_a_ring_keeps_the_relation_of_its_centres() {
    let assert_racemate = |name: &str, word: &str, units: &[Unit<'_>]| {
        let mut sample = simple(units);
        let tree = &mut sample.draft.tree;
        let is_unit = |node: &NodeId| *tree.part(*node) == Part::Substituent;
        let first = tree.descendants(Tree::root()).find(is_unit).unwrap();
        // Package F puts `rac` in front of the sign, with the letters of the sign.
        let mut rac = term("rac");
        rac.text = "(+/-)".into();
        for node in [term(word), term("(+/-)"), rac] {
            let node = tree.add(node);
            tree.prepend(first, node).unwrap();
        }
        let molecule = read(&mut sample).unwrap();
        assert_eq!(groups(&molecule), [2, 0, 0], "{name}");
        assert!(Published::of(name).is(&molecule), "{name}: {molecule:?}");
        let doubts = sample.draft.doubts;
        assert!(
            matches!(doubts[..], [Doubt::Ambiguous(_)]),
            "the CIP rules chose the neighbours in {name}: {doubts:?}"
        );
    };
    assert_racemate(
        concat!(
            "(±)-cis-6-(3,5-Difluorophenyl)-3-(fluoromethyl)-3,4,6-trimethyl",
            "-1-(prop-2-en-1-yl)piperazin-2-one"
        ),
        "cis",
        &[
            ("", "6", "-c1cc(F)cc(F)c1"),
            ("", "3", "-CF"),
            ("", "3", "-C"),
            ("", "4", "-C"),
            ("", "6", "-C"),
            ("", "1", "-CC=C"),
            ("", "", "N1C(CNCC1)=O"),
        ],
    );
    assert_racemate(
        concat!(
            "(+-)-Trans-3-butyl-3-ethyl-2,3,4,5-tetrahydro-5-phenyl",
            "-1,4-benzothiazepine-4,8-diol"
        ),
        "trans",
        &[
            ("", "3", "-CCCC"),
            ("", "3", "-CC"),
            ("", "5", PHENYL),
            ("", "", "S1CCN(Cc2ccc(O)cc21)O"),
        ],
    );
}

/// `applyCisTransToAlkeneWithFullyDefinedRingSubstituent`
#[test]
fn a_word_goes_past_a_known_ring_to_the_double_bond() {
    for (word, side) in [("cis", Side::Same), ("trans", Side::Opposite)] {
        for ring in ["1R 2R", "1R 2S"] {
            let mut sample = Sample::new();
            let words = sample.words(WordRule::Simple);
            let compound = sample.word(words, WordKind::Full, "");
            let bracket = sample.bracket(compound, BracketOrigin::Written);
            sample.at(bracket, &["1"]);
            for unit in [(ring, "2", "-C"), ("", "", "-C1CCCCC1")] {
                add_unit(&mut sample, bracket, &Part::Substituent, unit);
            }
            add_terms(&mut sample, bracket, word);
            add_unit(&mut sample, compound, &Part::Root, ("", "", "C=CC"));
            let molecule = certain(sample);
            assert_eq!(groups(&molecule), [0, 0, 2]);
            assert_eq!(sides(&molecule), [side], "{word}-({ring})");
        }
    }
}

#[test]
fn an_open_double_bond_has_no_configuration() {
    let open = |terms: &str, root: &str| {
        let mut sample = simple(&[(terms, "", root)]);
        let molecule = read(&mut sample).unwrap();
        (sides(&molecule), sample.draft.doubts)
    };
    let doubt = |term: &str| vec![Doubt::StereoLeftOut(term.to_owned())];
    assert_eq!(open("2EZ", "CC=CC"), (vec![], doubt("2EZ")));
    // The first bond is used up, so the second term is about the other one.
    let diene = open("EZ E", "CC=CC=CC");
    assert_eq!(diene, (vec![Side::Opposite], doubt("EZ")));
    let refused = read(&mut simple(&[("EZ", "", "CC")]));
    assert!(
        matches!(refused, Err(Refusal::Contradiction(_))),
        "{refused:?}"
    );
}

/// `testChiralAtomWhichBecomesAchiral` and `testChiralBondWhichBecomesAchiral`
#[test]
fn what_the_tables_say_is_forgotten_when_it_no_longer_fits() {
    let amino_alanine = simple(&[("", "2", "-N"), ("", "", "C[C@H](N)C(=O)O")]);
    assert_eq!(certain(amino_alanine).centres(), []);
    let crotonic = ("", "", "C/C=C/C(=O)O");
    assert_eq!(sides(&certain(simple(&[crotonic]))), [Side::Opposite]);
    let methylcrotonic = simple(&[("", "2", "-C"), crotonic]);
    assert_eq!(sides(&certain(methylcrotonic)), []);
}

#[test]
fn faces_are_those_of_the_group_behind() {
    let ring = |[one, two]: [&str; 2]| {
        let units = [(one, "1", "-C"), (two, "2", "-C"), ("", "", "C1CCCCC1")];
        let mut sample = simple(&units);
        let tree = &mut sample.draft.tree;
        let root = tree.groups(Tree::root()).last().unwrap();
        let order = ["1", "2", "3", "4", "5", "6"].map(Locant::from_normal);
        let group = tree.node_mut(root).part.group_mut().unwrap();
        group.face_order = order.map(FaceAtom::Locant).to_vec();
        certain(sample)
    };
    let cis = Published::of("cis-1,2-dimethylcyclohexane");
    assert!(cis.is(&ring(["1alpha", "2alpha"])));
    assert!(cis.is(&ring(["1beta", "2beta"])));
    let trans = Published::of("trans-(1S,2S)-1,2-dimethylcyclohexane");
    let ways = [["1alpha", "2beta"], ["1beta", "2alpha"]];
    let mirrored = ways.map(|terms| trans.is(&ring(terms)));
    assert_ne!(mirrored[0], mirrored[1], "one of the two is (1S,2S)");
}

#[test]
fn what_no_rule_covers_is_refused() {
    let ring = "C1CC(O)C(O)CC1";
    // The axes are those of `testRacemicAndRelativeAxialStereoRejected`. The last terms lack a
    // position, have one too many, come twice, or have too many or too few centres to choose from.
    let not_covered = [
        "endo", "exo", "syn", "anti", "3endo", "r-1,t-2", "M", "P", "Ra", "Sa", "Rp", "Sp",
        "alpha", "3alpha", "3rac", "rac rac", "D", "S S S",
    ];
    for terms in not_covered {
        let refused = read(&mut simple(&[(terms, "", ring)]));
        assert!(
            matches!(refused, Err(Refusal::NotCovered(_))),
            "{terms}: {refused:?}"
        );
    }
    // The first two are `rejectMultipleCisTransDescriptorsForSameRingPair`.
    let contradictions = [
        "cis cis",
        "cis cis 3R 5S",
        "trans 3R 5S",
        "1R",
        "E",
        "3Z",
        "3cis",
    ];
    for terms in contradictions {
        let refused = read(&mut simple(&[(terms, "", ring)]));
        assert!(
            matches!(refused, Err(Refusal::Contradiction(_))),
            "{terms}: {refused:?}"
        );
    }
    let refused = read(&mut simple(&[("D", "", "CC(C)O")]));
    assert!(
        matches!(refused, Err(Refusal::Contradiction(_))),
        "{refused:?}"
    );
    let alanine = [("DG", "2", "-C"), ("", "", "C(CN)(=O)O")];
    let refused = read(&mut simple(&alanine));
    assert!(
        matches!(refused, Err(Refusal::NotCovered(_))),
        "{refused:?}"
    );
}

#[test]
fn a_radical_needs_the_permission_of_the_caller() {
    let finished = |radicals| {
        let mut sample = Sample::new();
        let words = sample.words(WordRule::Substituent);
        let word = sample.word(words, WordKind::Substituent, "");
        let propyl = ("2S", "", "-CC(O)C");
        add_unit(&mut sample, word, &Part::Substituent, propyl);
        join(&mut sample.draft, &mut sample.budget).unwrap();
        finish(&mut sample.draft, radicals, &mut sample.budget)
    };
    assert_eq!(finished(Radicals::Refuse), Err(Refusal::Radical));
    let molecule = finished(Radicals::Accept).unwrap();
    assert_eq!(molecule.free_valences().len(), 1);
    assert_eq!(molecule.centres().len(), 1);
}
