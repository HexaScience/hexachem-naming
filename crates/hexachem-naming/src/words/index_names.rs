//! Names of the index of Chemical Abstracts, whose main part comes first, as in `Acetic acid,
//! 2-chloro-`. They are turned round before they are read.

use super::phrase::after_compound_phrase;
use super::spaces::{SplitWord, split_words};
use crate::reading::Refusal;
use crate::tokens::{Cut, Cutter};
use crate::tree::word_rules::WordKind;

/// Words before the first hyphen of a main part that need another hyphen in front of them.
const PREFIXES_WITH_HYPHEN: [&str; 55] = [
    // Configurations of sugars
    "glycero",
    "erythro",
    "threo",
    "ribo",
    "arabino",
    "xylo",
    "lyxo",
    "allo",
    "altro",
    "gluco",
    "manno",
    "gulo",
    "ido",
    "galacto",
    "talo",
    // Configurations of inositols and others
    "chiro",
    "epi",
    "muco",
    "myo",
    "neo",
    "scyllo",
    "meso",
    "cis",
    "trans",
    "endo",
    "exo",
    "syn",
    "anti",
    "rel",
    "rac",
    "rac.",
    "racem",
    "racem.",
    "racemic",
    "all-cis",
    "all-trans",
    // Other words that stand alone
    "apio",
    "ortho",
    "meta",
    "para",
    "sym",
    "asym",
    "uns",
    "unsym",
    "vic",
    "sec",
    "sec.",
    "secondary",
    "tert",
    "tert.",
    "tertiary",
    "normal",
    "aci",
    "active",
    "half",
];

/// Greek letters, which may stand before a sign or a number, as in `lambda5-`.
const GREEK: [&str; 24] = [
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa",
    "lambda", "mu", "nu", "xi", "omicron", "pi", "rho", "sigma", "tau", "upsilon", "phi", "chi",
    "psi", "omega",
];

/// The names of functional terms that a substituent may precede in the same word, without their
/// last `e`. The terms in `amid` have a rule of their own.
const TERMS_AFTER_SUBSTITUENT: [&str; 23] = [
    "anilid",
    "azetidid",
    "hydrazid",
    "oxim",
    "thioxim",
    "selenoxim",
    "telluroxim",
    "hydrazon",
    "semicarbazon",
    "thiosemicarbazon",
    "selenosemicarbazon",
    "tellurosemicarbazon",
    "isosemicarbazon",
    "isothiosemicarbazon",
    "isoselenosemicarbazon",
    "isotellurosemicarbazon",
    "imid",
    "imin",
    "morpholid",
    "piperazid",
    "piperidid",
    "pyrrolidid",
    "semioxamazon",
];

/// The amines that may precede `amide`, without their last `e`.
const AMINES: [&str; 11] = [
    "anilin",
    "1-anilin",
    "azetidin",
    "1-azetidin",
    "piperazin",
    "1-piperazin",
    "piperidin",
    "1-piperidin",
    "pyrrolidin",
    "1-pyrrolidin",
    "morpholin",
];

/// The ends of full words that may follow the main part as they are: other compounds.
const COMPOUND_ENDS: [&str; 7] = [
    "ate",
    "ite",
    "ium",
    "hydrofluoride",
    "hydrochloride",
    "hydrobromide",
    "hydroiodide",
];

/// The rest of a text after `start`, whose letters may be capitals.
pub(super) fn without_ignored_case<'text>(text: &'text str, start: &str) -> Option<&'text str> {
    let (found, rest) = text.split_at_checked(start.len())?;
    found.eq_ignore_ascii_case(start).then_some(rest)
}

fn without_end<'text>(text: &'text str, end: &str) -> Option<&'text str> {
    let (rest, found) = text.split_at_checked(text.len().checked_sub(end.len())?)?;
    found.eq_ignore_ascii_case(end).then_some(rest)
}

/// Whether a text only says which index a name comes from, as `9CI` or `(8CI,9CI)`.
/// `matchCasCollectiveIndex`
pub(super) fn is_collective_index(text: &str) -> bool {
    if index_number(text) == Some("") {
        return true;
    }
    let mut rest = text;
    while let Some(group) = rest.strip_prefix(['[', '(', '{']) {
        let Some(mut inside) = index_number(group) else {
            return false;
        };
        loop {
            inside = inside.strip_prefix([',', ' ']).unwrap_or(inside);
            match index_number(inside) {
                Some(after) => inside = after,
                None => break,
            }
        }
        let Some(after) = inside.strip_prefix([']', ')', '}']) else {
            return false;
        };
        rest = after;
    }
    rest.is_empty() && !text.is_empty()
}

/// The text after `9CI` and the like.
fn index_number(text: &str) -> Option<&str> {
    let rest = text.strip_prefix(|letter| matches!(letter, '1'..='9'))?;
    let rest = rest
        .strip_prefix(|letter: char| letter.is_ascii_digit())
        .unwrap_or(rest);
    without_ignored_case(rest, "ci")
}

/// The parts of a name while it is turned round.
#[derive(Debug, Default)]
struct Parts {
    /// With a hyphen at the end, to be joined to the main part.
    prefixes: Vec<String>,
    /// Words in front of the main part.
    words: Vec<String>,
    /// Words behind the main part.
    terms: Vec<String>,
    /// Whether the main part has got its missing closing bracket.
    is_closed: bool,
    is_ester: bool,
}

/// Turns the name round. Refused when it is not a name of the index. `CASTools.uninvertCASName`
pub(super) fn turn_round(name: &str, cutter: &mut Cutter<'_>) -> Result<String, Refusal> {
    let mut components = pieces(name, ", ").into_iter();
    let mut main = main_part(components.next().unwrap_or_default(), cutter)?;
    let mut parts = Parts::default();
    for component in components {
        let words = pieces(component, " ");
        if after_compound_phrase(component).is_some() {
            parts.terms.extend(words.into_iter().map(str::to_owned));
            continue;
        }
        let mut words = words.into_iter().peekable();
        while let Some(word) = words.next() {
            if word.ends_with('-') {
                if let Some(bracket) = missing_bracket(word) {
                    if parts.is_closed {
                        return Err(not_inverted("a second bracket is not closed"));
                    }
                    main.push(bracket);
                    parts.is_closed = true;
                }
                parts.prefixes.push(word.to_owned());
                continue;
            }
            let is_acid = words
                .peek()
                .is_some_and(|next| next.eq_ignore_ascii_case("acid"));
            if parts.add_word(&mut main, word, is_acid, cutter)? {
                parts.terms.extend(words.next().map(str::to_owned));
            }
        }
    }
    Ok(parts.join(&main))
}

/// The parts between the separators, without empty ones at the end. `String.split`
fn pieces<'text>(text: &'text str, separator: &str) -> Vec<&'text str> {
    let mut pieces: Vec<_> = text.split(separator).collect();
    while pieces.len() > 1 && pieces.last().is_some_and(|last| last.is_empty()) {
        pieces.pop();
    }
    pieces
}

/// Checks the words of the main part, and leaves out the number of the index.
fn main_part(text: &str, cutter: &mut Cutter<'_>) -> Result<String, Refusal> {
    let words = pieces(text, " ");
    if let Some((last, before)) = words.split_last()
        && !before.is_empty()
        && is_collective_index(last)
    {
        // OPSIN joins the words without a space.
        return Ok(before.concat());
    }
    for word in words.iter().skip(1) {
        let letters = word.trim_end_matches([']', ')', '}']);
        if !letters.eq_ignore_ascii_case("acid") && cutter.cut(word)?.ways.is_empty() {
            return Err(not_inverted("an unknown word follows the main part"));
        }
    }
    Ok(text.to_owned())
}

impl Parts {
    /// Finds the place of a word without a hyphen at its end. The result says whether the word
    /// `acid`, which follows, belongs to it.
    fn add_word(
        &mut self,
        main: &mut String,
        word: &str,
        is_acid: bool,
        cutter: &mut Cutter<'_>,
    ) -> Result<bool, Refusal> {
        let ways = cutter.cut(word)?.ways;
        if ways.is_empty() {
            return if is_collective_index(word) {
                Ok(false)
            } else {
                Err(not_inverted("a part of it is unknown"))
            };
        }
        let split = split_words(ways, word);
        let (kind, term) = match &*split {
            [only] => (kind_of(only)?, None),
            [first, term] if kind_of(first)? == WordKind::Substituent => {
                (kind_of(term)?, Some(term))
            }
            _ => return Err(not_inverted("a space is missing")),
        };
        // Such as `O-methyloxime`.
        if let Some(term) = term {
            if kind != WordKind::FunctionalTerm || !may_follow_substituent(&term.text) {
                return Err(not_inverted("a space is missing"));
            }
            self.terms.push(word.to_owned());
            return Ok(false);
        }
        match kind {
            WordKind::FunctionalTerm if word.eq_ignore_ascii_case("ester") => {
                if self.words.is_empty() || self.is_ester {
                    return Err(not_inverted("the word ester has no meaning"));
                }
                *main = ester_of(main)?;
                self.is_ester = true;
            }
            WordKind::FunctionalTerm => self.terms.push(word.to_owned()),
            WordKind::Substituent => self.words.push(word.to_owned()),
            WordKind::Full => {
                let is_acid = is_acid && without_end(word, "ic").is_some();
                let mut ends = COMPOUND_ENDS.iter();
                if !is_acid && !ends.any(|end| without_end(word, end).is_some()) {
                    return Err(not_inverted("it names a second compound"));
                }
                self.terms.push(word.to_owned());
                return Ok(is_acid);
            }
            WordKind::Polymer => return Err(not_inverted("it names a polymer")),
        }
        Ok(false)
    }

    /// The name in its usual order.
    fn join(self, main: &str) -> String {
        let mut name = String::new();
        for word in &self.words {
            name.push_str(word);
            name.push(' ');
        }
        // A configuration comes after the substituents and may belong to them.
        name.extend(self.prefixes.iter().rev().map(String::as_str));
        if name.ends_with('-') && joins_without_hyphen(main) {
            name.pop();
        }
        name.push_str(main);
        for term in &self.terms {
            name.push(' ');
            name.push_str(term);
        }
        name
    }
}

/// What a word is, when its cuts agree. A functional term wins over a full word.
fn kind_of(word: &SplitWord) -> Result<WordKind, Refusal> {
    let mut kinds = word.ways.iter().map(Cut::kind);
    let unclear = || not_inverted("a word has several meanings");
    let first = kinds.next().ok_or_else(unclear)?;
    let may_be_term = |kind| matches!(kind, WordKind::FunctionalTerm | WordKind::Full);
    kinds.try_fold(first, |kind, other| {
        if kind == other {
            Ok(kind)
        } else if may_be_term(kind) && may_be_term(other) {
            Ok(WordKind::FunctionalTerm)
        } else {
            Err(unclear())
        }
    })
}

/// `matchFunctionalTermAllowingSubstituentPrefix`
fn may_follow_substituent(term: &str) -> bool {
    let term = term.trim_end_matches([']', ')', '}']).to_ascii_lowercase();
    let term = term.strip_suffix('e').unwrap_or(&term);
    if TERMS_AFTER_SUBSTITUENT.contains(&term) {
        return true;
    }
    let Some(amine) = term.strip_suffix("amid") else {
        return false;
    };
    let name = amine.strip_suffix([' ', '-']).unwrap_or(amine);
    let name = name.strip_suffix('e').unwrap_or(name);
    // A sign or an `e` needs an amine before it.
    amine.is_empty() || name == "4-morpholin" || AMINES.contains(&name)
}

/// Whether the main part can follow a substituent directly. `matchParentStartsWithThreeLetters`
/// and `matchParentRequiringJoiningHyphen`
fn joins_without_hyphen(main: &str) -> bool {
    let start = main.as_bytes().get(..3);
    if !start.is_some_and(|start| start.iter().all(u8::is_ascii_alphabetic)) {
        return false;
    }
    let mut prefixes = PREFIXES_WITH_HYPHEN.iter();
    let has_prefix = prefixes
        .any(|prefix| without_ignored_case(main, prefix).is_some_and(|rest| rest.starts_with('-')));
    let has_greek = GREEK.iter().any(|letter| {
        let rest = without_ignored_case(main, letter);
        rest.is_some_and(|rest| rest.starts_with(|next: char| !next.is_ascii_alphabetic()))
    });
    !has_prefix && !has_greek
}

/// The closing bracket that a text needs, when exactly one is missing.
/// `missingCloseBracketCharIfApplicable`
fn missing_bracket(text: &str) -> Option<char> {
    let mut level = 0_usize;
    let mut missing = None;
    for letter in text.chars() {
        let closing = match letter {
            '(' => ')',
            '[' => ']',
            '{' => '}',
            ')' | ']' | '}' => {
                level = level.checked_sub(1)?;
                continue;
            }
            _ => continue,
        };
        level += 1;
        if level == 1 {
            missing = Some(closing);
        }
    }
    missing.filter(|_| level == 1)
}

/// The name of the acid as it stands in the name of its ester. `CASTools.uninvertEster`
fn ester_of(acid: &str) -> Result<String, Refusal> {
    let (open, bracket) = match acid.strip_suffix(')') {
        Some(open) => (open, ")"),
        None => (acid, ""),
    };
    let ester = if let Some(stem) = without_end(open, "ic acid") {
        format!("{stem}ate")
    } else if let Some(stem) = without_end(open, "ous acid") {
        format!("{stem}ite")
    } else if without_end(open, "ine").is_some() {
        // An amino acid
        let stem = open.get(..open.len() - 1).unwrap_or(open);
        format!("{stem}ate")
    } else {
        return Err(not_inverted("the main part of an ester is not an acid"));
    };
    Ok(ester + bracket)
}

/// OPSIN then reads the name as it is written, so nobody sees this reason.
fn not_inverted(reason: &str) -> Refusal {
    Refusal::Contradiction(format!("not a name of the CAS index: {reason}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::words::samples::Tables;

    /// Every name of `CASToolsTest` that is turned round.
    const TURNED: [(&str, &str); 36] = [
        ("Silane, chloromethyl-", "chloromethylSilane"),
        (
            "Acetic acid, 2-ethoxy-2-thioxo-",
            "2-ethoxy-2-thioxoAcetic acid",
        ),
        ("Silanol, 1,1'-methylenebis-", "1,1'-methylenebisSilanol"),
        (
            "Phosphonic acid, P,P'-(8-methylene-3,7,10,14-tetraoxo-4,6,11,13-tetraazahexadecane-1,16-diyl)-bis-, P,P,P',P'-tetramethyl ester",
            "P,P,P',P'-tetramethyl P,P'-(8-methylene-3,7,10,14-tetraoxo-4,6,11,13-tetraazahexadecane-1,16-diyl)-bisPhosphonate",
        ),
        (
            "Benzenamine, 3,3',3''-(1-ethenyl-2-ylidene)tris[6-methyl-",
            "3,3',3''-(1-ethenyl-2-ylidene)tris[6-methylBenzenamine]",
        ),
        (
            "Pyridine, 3,3'-thiobis[6-chloro-",
            "3,3'-thiobis[6-chloroPyridine]",
        ),
        (
            "1-Butanesulfonic acid, 2,4-diamino-3-chloro- 1-ethyl ester",
            "1-ethyl 2,4-diamino-3-chloro-1-Butanesulfonate",
        ),
        (
            "Benzenecarboximidamide, N'-(1E)-1-propen-1-yl-N-(1Z)-1-propen-1-yl-",
            "N'-(1E)-1-propen-1-yl-N-(1Z)-1-propen-1-ylBenzenecarboximidamide",
        ),
        (
            "Phosphoric acid, ethyl dimethyl ester",
            "ethyl dimethyl Phosphorate",
        ),
        ("2-Propanone, oxime", "2-Propanone oxime"),
        (
            "Disulfide, bis(2-chloroethyl)",
            "bis(2-chloroethyl) Disulfide",
        ),
        (
            "Ethanimidic acid, N-nitro-, (1Z)-",
            "(1Z)-N-nitroEthanimidic acid",
        ),
        (
            "2(1H)-Pyridinone, hydrazone, (2E)-",
            "(2E)-2(1H)-Pyridinone hydrazone",
        ),
        (
            "benzoic acid, 4,4'-methylenebis[2-chloro-",
            "4,4'-methylenebis[2-chlorobenzoic acid]",
        ),
        ("peroxide, ethyl methyl", "ethyl methyl peroxide"),
        (
            "Phosphonic diamide, P-phenyl- (8CI9CI)",
            "P-phenylPhosphonic diamide",
        ),
        (
            "piperazinium, 1,1-dimethyl-, 2,2,2-trifluoroacetate hydrochloride",
            "1,1-dimethylpiperazinium 2,2,2-trifluoroacetate hydrochloride",
        ),
        (
            "Acetamide, ethylenebis(((ethyl)amino)-",
            "ethylenebis(((ethyl)amino)Acetamide)",
        ),
        (
            "Benzenesulfonic acid, 4-amino-, 1-methylhydrazide",
            "4-aminoBenzenesulfonic acid 1-methylhydrazide",
        ),
        ("Acetaldehyde, O-methyloxime", "Acetaldehyde O-methyloxime"),
        (
            "Acetic acid, 2-amino-2-oxo-, 2-(phenylmethylene)hydrazide",
            "2-amino-2-oxoAcetic acid 2-(phenylmethylene)hydrazide",
        ),
        (
            "L-Alanine, N-carboxy-, 1-ethyl ester",
            "1-ethyl N-carboxy-L-Alaninate",
        ),
        (
            "Pyridine, 3-(tetrahydro-2H-pyran-2-yl)-, (S)-",
            "(S)-3-(tetrahydro-2H-pyran-2-yl)Pyridine",
        ),
        (
            "Pyrrolo[1,2-a]pyrimidinium, 1-[4-[(aminoiminomethyl)amino]butyl]-7-[[2-[(aminoiminomethyl)-amino]ethyl]thio]-6-(11-dodecenyl)-2,3,4,6,7,8-hexahydro-6-hydroxy-, chloride, dihydrochloride",
            "1-[4-[(aminoiminomethyl)amino]butyl]-7-[[2-[(aminoiminomethyl)-amino]ethyl]thio]-6-(11-dodecenyl)-2,3,4,6,7,8-hexahydro-6-hydroxyPyrrolo[1,2-a]pyrimidinium chloride dihydrochloride",
        ),
        ("acetic acid, sodium salt", "acetic acid sodium salt"),
        ("DL-Alanine, N-acetyl-", "N-acetyl-DL-Alanine"),
        ("scyllo-Inositol, 1-C-methyl-", "1-C-methyl-scyllo-Inositol"),
        (
            "neo-Inositol, 2-amino-2-deoxy-",
            "2-amino-2-deoxy-neo-Inositol",
        ),
        (
            "beta-D-Mannopyranoside, methyl 2-bromo-2-deoxy-",
            "methyl 2-bromo-2-deoxy-beta-D-Mannopyranoside",
        ),
        (
            "epsilon,epsilon-Carotene-2,3'-dione, 2'-methoxy-",
            "2'-methoxy-epsilon,epsilon-Carotene-2,3'-dione",
        ),
        (
            "1lambda5-1,2-Benziodoxole, 1,1,1-trifluoro-1,3-dihydro-3,3-dimethyl-",
            "1,1,1-trifluoro-1,3-dihydro-3,3-dimethyl-1lambda5-1,2-Benziodoxole",
        ),
        ("Acetic acid, 2-chloro-", "2-chloroAcetic acid"),
        (
            "benzamide, trifluoroacetic acid salt",
            "benzamide trifluoroacetic acid salt",
        ),
        ("propionic acid, piperidide", "propionic acid piperidide"),
        (
            "propionic acid, 4-methylpiperidide",
            "propionic acid 4-methylpiperidide",
        ),
        (
            "propionic acid, pyrrolidineamide",
            "propionic acid pyrrolidineamide",
        ),
    ];

    #[test]
    fn a_name_of_the_index_is_turned_round() {
        let tables = Tables::load();
        for (name, expected) in TURNED {
            let turned = tables.with_cutter(|cutter| turn_round(name, cutter));
            assert_eq!(turned.as_deref(), Ok(expected), "{name}");
        }
    }

    /// `CASToolsTest`: `notCas1` to `notCas3`.
    #[test]
    fn other_lists_of_words_stay() {
        let tables = Tables::load();
        for name in [
            "hexanamine, hexylamine",
            "cyclopropane-1,2-diyldicarbonyl diisocyanate, cyclopropane-1,2-diylbis(carbonyl)bisisocyanate",
            "benzoic acid, ester",
        ] {
            let turned = tables.with_cutter(|cutter| turn_round(name, cutter));
            assert!(matches!(turned, Err(Refusal::Contradiction(_))), "{name}");
        }
    }

    #[test]
    fn the_number_of_an_index_is_known() {
        for text in ["9CI", "8ci", "(9CI)", "(8CI,9CI)", "[8CI9CI]", "(8CI)(9CI)"] {
            assert!(is_collective_index(text), "{text}");
        }
        for text in ["", "CI", "0CI", "(9CI", "9CI)", "()", "9CI x", "(8CI, 9CI)"] {
            assert!(!is_collective_index(text), "{text}");
        }
    }

    #[test]
    fn some_terms_follow_a_substituent_in_one_word() {
        for term in [
            "oxime",
            "Amide)",
            "4-morpholine amide",
            "1-anilin-amid",
            "imin",
        ] {
            assert!(may_follow_substituent(term), "{term}");
        }
        for term in ["chloride", "eamide", "-amide", "4-anilinamide"] {
            assert!(!may_follow_substituent(term), "{term}");
        }
    }
}
