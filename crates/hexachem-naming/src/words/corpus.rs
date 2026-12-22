//! Every name of OPSIN's own tests has a tree.

use super::samples::Tables;
use crate::options::{Limits, Radicals};
use crate::text::prepare;

macro_rules! families {
    ($($name:literal,)+) => {
        [$(include_str!(concat!("../../../naming-corpus/fixtures/names/", $name, ".txt")),)+]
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

#[test]
fn every_name_of_the_corpus_has_a_tree() {
    let tables = Tables::load();
    let lines = FAMILIES.iter().flat_map(|text| text.lines());
    let lines = lines.filter(|line| !line.starts_with('#'));
    let names: Vec<_> = lines
        .filter_map(|line| Some(line.split_once('\t')?.0))
        .collect();
    assert_eq!(names.len(), 1_466);
    let mut without = Vec::new();
    for name in names {
        let trees =
            prepare(name, &Limits::default()).and_then(|text| tables.read(&text, Radicals::Accept));
        if let Err(refusal) = trees {
            without.push(format!("{name}: {refusal}"));
        }
    }
    assert_eq!(without, Vec::<String>::new());
}
