//! Every name of OPSIN's own tests keeps a tree.

use super::clean;
use super::sample::{VOCABULARY, budget};
use crate::grammar::Grammar;
use crate::options::{Limits, Radicals};
use crate::reading::Refusal;
use crate::text::prepare;
use crate::words::interpretations;

macro_rules! families {
    ($($name:literal,)+) => {
        [$(include_str!(concat!("../../../../naming-corpus/fixtures/names/", $name, ".txt")),)+]
    };
}

/// The files of the corpus.
const FAMILIES: [&str; 32] = families![
    "acetals",
    "additiveNomenclature",
    "alcoholEsters",
    "aminoAcids",
    "carbohydrates",
    "chargeBalancing",
    "conjunctiveNomenclature",
    "cyclicSuffixes",
    "detachablePrefixes",
    "epoxyLike",
    "flavonoids",
    "fragranceNames",
    "functionalClasses",
    "functionalReplacement",
    "fusedRings",
    "greekLactones",
    "hwRings",
    "implicitBracketting",
    "indirectLocants",
    "inorganics",
    "ions",
    "isotopes",
    "lettercasing",
    "miscellany",
    "multiplicativeNomenclature",
    "omittedSpaces",
    "organometallics",
    "phanes",
    "radicals",
    "spiro",
    "stereochemistry",
    "superfluousSpaces",
];

/// How many trees a name has, and what the first refusal says when none is left.
fn trees_left(name: &str, grammar: &Grammar) -> Result<usize, Refusal> {
    let text = prepare(name, &Limits::default())?;
    let trees = interpretations(&text, &VOCABULARY, grammar, Radicals::Accept, &mut budget())?;
    let mut left = 0;
    let mut reason = None;
    for mut tree in trees {
        match clean(&mut tree, &VOCABULARY, &mut budget()) {
            Ok(()) => left += 1,
            Err(refusal) => {
                reason.get_or_insert(refusal);
            }
        }
    }
    reason.filter(|_| left == 0).map_or(Ok(left), Err)
}

/// OPSIN reads all these names, so it refuses no tree that is the only one.
#[test]
fn every_name_of_the_corpus_keeps_a_tree() {
    let grammar = Grammar::new(VOCABULARY.rules()).unwrap();
    let lines = FAMILIES.iter().flat_map(|text| text.lines());
    let names = lines.filter_map(|line| Some(line.split_once('\t')?.0));
    let names: Vec<_> = names.filter(|name| !name.starts_with('#')).collect();
    assert_eq!(names.len(), 1_466);
    let mut without = Vec::new();
    for name in names {
        if let Err(refusal) = trees_left(name, &grammar) {
            without.push(format!("{name}: {refusal}"));
        }
    }
    assert!(
        without.is_empty(),
        "{}:\n{}",
        without.len(),
        without.join("\n")
    );
}
