//! The names of OPSIN's own tests, with the structure that each one must give.

/// The names that test one subject.
#[derive(Debug, Clone, Copy)]
pub struct Family {
    /// The file name in `fixtures/names/`, without its ending.
    pub name: &'static str,
    text: &'static str,
}

/// A name and the InChI text of its structure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Case {
    /// The chemical name.
    pub name: &'static str,
    /// The expected structure.
    pub inchi: &'static str,
}

macro_rules! family {
    ($name:literal) => {
        Family {
            name: $name,
            text: include_str!(concat!("../fixtures/names/", $name, ".txt")),
        }
    };
}

/// Every family, in alphabetical order.
pub const FAMILIES: &[Family] = &[
    family!("acetals"),
    family!("additiveNomenclature"),
    family!("alcoholEsters"),
    family!("aminoAcids"),
    family!("carbohydrates"),
    family!("chargeBalancing"),
    family!("conjunctiveNomenclature"),
    family!("cyclicSuffixes"),
    family!("detachablePrefixes"),
    family!("epoxyLike"),
    family!("flavonoids"),
    family!("fragranceNames"),
    family!("functionalClasses"),
    family!("functionalReplacement"),
    family!("fusedRings"),
    family!("greekLactones"),
    family!("hwRings"),
    family!("implicitBracketting"),
    family!("indirectLocants"),
    family!("inorganics"),
    family!("ions"),
    family!("isotopes"),
    family!("lettercasing"),
    family!("miscellany"),
    family!("multiplicativeNomenclature"),
    family!("omittedSpaces"),
    family!("organometallics"),
    family!("phanes"),
    family!("radicals"),
    family!("spiro"),
    family!("stereochemistry"),
    family!("superfluousSpaces"),
];

/// Names that must give a doubt, because they fit several structures.
pub const AMBIGUOUS: &str = include_str!("../fixtures/lists/ambiguous.txt");
/// Names that must not give that doubt.
pub const UNAMBIGUOUS: &str = include_str!("../fixtures/lists/unambiguous.txt");
/// Acids and an ester with the oxygen, sulfur, selenium and tellurium atoms at their ends, such as
/// `=O OH SH`, after a tab.
pub const CHALCOGEN_ACIDS: &str = include_str!("../fixtures/lists/chalcogenAcidLocants.txt");
/// Names that must be refused.
pub const UNINTERPRETABLE: &str = include_str!("../fixtures/lists/uninterpretable.txt");

impl Family {
    /// The cases of the file, without its comments.
    pub fn cases(&self) -> impl Iterator<Item = Case> + use<> {
        lines(self.text)
            .filter_map(|line| line.split_once('\t'))
            .map(|(name, inchi)| Case { name, inchi })
    }
}

/// The lines of a fixture that are neither empty nor a comment.
pub fn lines(text: &'static str) -> impl Iterator<Item = &'static str> {
    text.lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
}
