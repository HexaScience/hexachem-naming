//! Texts of the largest allowed length that try to keep the library busy.
//!
//! The tests read them on a small stack, and `make measure` says how long they take.

use hexachem_naming::Limits;

/// A text that is difficult to read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hostile {
    /// What makes it difficult.
    pub about: &'static str,
    /// The text.
    pub name: String,
}

/// What stands before the repeated part, the part, what closes it, and what stands behind.
/// The closing text is written as often as the part.
const PATTERNS: &[(&str, [&str; 4])] = &[
    ("nothing but opening brackets", ["", "(", "", ""]),
    ("brackets around one group", ["", "(", ")", "benzene"]),
    (
        "brackets around a methyl group",
        ["", "(", ")", "methylbenzene"],
    ),
    (
        "substituents in substituents",
        ["", "(", "methyl)", "benzene"],
    ),
    (
        "square and round brackets",
        ["", "[(", "methyl)methyl]", "benzene"],
    ),
    (
        "a tree of three branches",
        ["", "tris(", "methyl)", "methane"],
    ),
    (
        "a tree with positions",
        ["", "2,2,2-tris(", "ethyl)", "ethanol"],
    ),
    (
        "a tree of ten branches",
        ["", "decakis(", "decyl)", "decane"],
    ),
    ("a tree of silicon", ["", "tris(", "silyl)", "silane"]),
    ("a chain of methyl groups", ["", "methyl", "", "benzene"]),
    ("a chain of phenyl groups", ["", "phenyl", "", "benzene"]),
    ("a chain of chlorines", ["", "chloro", "", "methane"]),
    ("a chain of oxygens", ["", "oxy", "", "methane"]),
    ("a chain of ethers", ["methyl", "oxyethyl", "", "benzene"]),
    ("words that nothing joins", ["", "methyl ", "", "ether"]),
    ("a salt of many ions", ["", "sodium ", "", "chloride"]),
    (
        "a salt of many parts",
        ["sodium", ";sodium", "", ";chloride"],
    ),
    (
        "a salt of words with two meanings",
        ["", "disulfate;", "", "sodium"],
    ),
    ("many compounds", ["", "ethanol ", "", "hydrate"]),
    ("a peptide", ["", "alanyl", "", "glycine"]),
    ("a peptide with hyphens", ["", "L-seryl-", "", "L-serine"]),
    (
        "a polysaccharide",
        ["", "beta-D-glucopyranosyl-(1->4)-", "", "D-glucose"],
    ),
    ("a nucleic acid", ["", "adenylyl(3'->5')", "", "adenosine"]),
    ("multipliers in a row", ["", "di", "", "methylbenzene"]),
    (
        "large multipliers in a row",
        ["", "nonanonacontanonacta", "", "ne"],
    ),
    ("chain numbers in a row", ["", "hecta", "", "ne"]),
    ("a list of positions", ["", "1,", "", "2-methylbenzene"]),
    ("positions with primes", ["1", "'", "", "-methylbenzene"]),
    ("a long number", ["", "9", "", "-methylbenzene"]),
    ("letters behind a number", ["1", "a", "", "-methylbenzene"]),
    ("a list of configurations", ["(", "1R,", "", "2S)-butane"]),
    (
        "a configuration again and again",
        ["", "(R)-", "", "butan-2-ol"],
    ),
    (
        "double bond configurations",
        ["(", "2E,", "", "4Z)-hexa-2,4-diene"],
    ),
    ("isotopes", ["", "(2H)", "", "methane"]),
    ("suffixes", ["ethane", "-1-ol", "", ""]),
    ("double bonds", ["hexane", "-1-en", "", "e"]),
    ("hydro prefixes", ["", "1,2-dihydro", "", "naphthalene"]),
    ("replacement prefixes", ["", "1-oxa", "", "cyclohexane"]),
    ("fused benzo rings", ["", "benzo[a]", "", "pyrene"]),
    (
        "fused benzo rings without positions",
        ["", "benzo", "", "furan"],
    ),
    ("fused naphtho rings", ["", "naphtho[2,3-b]", "", "furan"]),
    (
        "fused components in one bracket",
        ["", "furo[2',3':4,5]", "", "furo[2,3-b]pyridine"],
    ),
    (
        "a long fusion bracket",
        ["furo[", "2,3-b:", "", "4,5-b']pyridine"],
    ),
    ("bridges", ["1,4-", "epoxy", "", "naphthalene"]),
    (
        "a von Baeyer descriptor",
        ["tricyclo[4.2.2", ".2^2,5", "", "]dodecane"],
    ),
    ("a spiro descriptor", ["spiro[4", ".5", "", "]decane"]),
    (
        "spiro components",
        ["spiro[", "cyclopentane-1,1'-", "", "indene]"],
    ),
    ("ring assemblies", ["", "bi", "", "phenyl"]),
    (
        "positions of a ring assembly",
        ["", "1,1':4',1''-ter", "", "phenyl"],
    ),
    ("alternating atoms", ["", "disiloxa", "", "ne"]),
    ("element prefixes", ["", "oxathia", "", "zole"]),
    ("tokens with many cuts", ["", "ox", "", "ol"]),
    ("endings of rings", ["", "inan", "", "e"]),
    ("sulfur in rows", ["", "thio", "", "phene"]),
    ("acids in a row", ["", "phospho", "", "ric acid"]),
    ("esters", ["", "ethyl hydrogen ", "", "phosphate"]),
    ("a phane", ["1", ",4(1,4)", "", "-dibenzenacyclohexaphane"]),
    ("a ratio", ["ethanol (1", ":1", "", ")"]),
    ("Greek letters", ["", "\u{3b1}", "", "-methylstyrene"]),
    (
        "letters that nobody writes in a name",
        ["", "\u{1f9ea}", "", "ethane"],
    ),
    ("signs that shrink", ["", "&alpha;", "", "-methylstyrene"]),
    ("index names", ["benzene, ", "1-chloro-, ", "", "2-methyl-"]),
    ("spaces", ["ethyl", " ", "", "acetate"]),
    ("commas", ["", ",", "", "ethane"]),
    ("hyphens", ["", "-", "", "ethane"]),
];

/// Names with few letters and a large structure.
const SHORT: &[(&str, &str)] = &[
    ("the longest chain", "nonanonacontanonactanonaliane"),
    (
        "many long chains",
        "decakis(nonanonacontanonactanonalianyl)decane",
    ),
    ("a large ring", "cyclononanonacontanonactanonaliane"),
    (
        "a large ring system",
        "bicyclo[2799.2799.2799]nonanonacontatrictaoctaliane",
    ),
    ("large numbers", "bicyclo[99999999999999999999.1.1]octane"),
    (
        "powers of ten",
        "decakis(decakis(decakis(decyl)decyl)decyl)decane",
    ),
    (
        "powers of three",
        "tris(tris(tris(tris(tris(tris(methyl)methyl)methyl)methyl)methyl)methyl)methane",
    ),
];

/// Every hostile text, none longer than the default limit.
#[must_use]
pub fn names() -> Vec<Hostile> {
    let limit = Limits::default().max_bytes;
    let long = PATTERNS.iter().map(|(about, [start, part, close, end])| {
        let room = limit.saturating_sub(start.len() + end.len());
        let count = room / (part.len() + close.len());
        Hostile {
            about,
            name: format!("{start}{}{}{end}", part.repeat(count), close.repeat(count)),
        }
    });
    let short = SHORT.iter().map(|(about, name)| Hostile {
        about,
        name: (*name).to_owned(),
    });
    long.chain(short).collect()
}
