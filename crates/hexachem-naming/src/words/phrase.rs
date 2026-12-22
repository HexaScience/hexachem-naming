//! Splits a name into words.

use super::index_names::{is_collective_index, without_ignored_case};
use super::spaces::{SplitWord, close_brackets, split_words};
use crate::reading::Refusal;
use crate::tokens::{Cut, Cuts, Cutter};
use crate::tree::word_rules::WordKind;

/// What to do with a space that no rule explains.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Spaces {
    Keep,
    /// Try the name without it.
    Remove,
}

/// `TokenizationResult`
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Phrase {
    Words(Vec<SplitWord>),
    Stuck(Stuck),
}

/// Where the reading stops. Each text ends where the name ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Stuck {
    /// From the first word that is not read.
    pub(super) unread: String,
    /// From the end of the last complete word.
    pub(super) incomplete: String,
    /// From the first letter that no token explains.
    pub(super) unknown: String,
}

impl Stuck {
    /// The reason for the caller, about the shortest text that says something.
    pub(super) fn refusal(self) -> Refusal {
        let texts = [self.unknown, self.incomplete, self.unread];
        let rest = texts.into_iter().find(|text| !text.trim().is_empty());
        Refusal::Unknown {
            rest: rest.unwrap_or_default(),
        }
    }
}

/// Phrases that separate two compounds, as in `methanol compound with benzene`.
const BETWEEN_COMPOUNDS: [&str; 3] = ["compd. with ", "compound with ", "and "];

/// The text behind a phrase that separates two compounds.
pub(super) fn after_compound_phrase(text: &str) -> Option<&str> {
    let mut phrases = BETWEEN_COMPOUNDS.iter();
    phrases.find_map(|phrase| without_ignored_case(text, phrase))
}

/// Splits a name into words. `Tokeniser.tokenize`
pub(super) fn split(
    name: &str,
    spaces: Spaces,
    cutter: &mut Cutter<'_>,
) -> Result<Phrase, Refusal> {
    let mut words = Vec::new();
    let mut unread = match spaces {
        Spaces::Keep => name.to_owned(),
        Spaces::Remove => close_brackets(name)?,
    };
    // The first failure since the last word that was read, which is about the spaces as written.
    let mut stuck = None;
    // Each round makes the rest of the name shorter.
    while !unread.is_empty() {
        let Cuts {
            ways,
            read,
            farthest,
        } = cutter.cut(&unread)?;
        let (word, rest) = unread.split_at_checked(read).unwrap_or(("", &unread));
        if let Some((after, ends_component)) = next_word(&ways, rest) {
            words.extend(split_words(ways, word));
            if let Some(last) = words.last_mut() {
                last.ends_component |= ends_component;
            }
            stuck = None;
            unread = after.to_owned();
            continue;
        }
        let here = || Stuck {
            unread: unread.clone(),
            incomplete: rest.to_owned(),
            unknown: unread.get(farthest..).unwrap_or_default().to_owned(),
        };
        let failure = stuck.get_or_insert_with(here).clone();
        match repair(&mut words, (word, rest), spaces, cutter)? {
            Some(repaired) => unread = repaired,
            None => return Ok(Phrase::Stuck(failure)),
        }
    }
    Ok(Phrase::Words(words))
}

/// The text of the next word, when the letters before `rest` are a word and `rest` starts like
/// the space between two words. The second value says that another compound starts there.
/// `Tokeniser.parseWord`
fn next_word<'text>(ways: &[Cut], rest: &'text str) -> Option<(&'text str, bool)> {
    if ways.is_empty() {
        return None;
    }
    if rest.is_empty() {
        return Some(("", false));
    }
    let new_compound = rest.strip_prefix("; ").or_else(|| {
        let after = rest.strip_prefix(" - ")?;
        (!after.is_empty()).then_some(after)
    });
    match new_compound {
        Some(after) => stands_alone(ways).then_some((after, true)),
        None => Some((rest.strip_prefix([' ', '-'])?, false)),
    }
}

/// Whether a word may be a compound or a functional term, and not only a part of a compound.
/// `Tokeniser.hasFullOrFunctionalTermParse`
fn stands_alone(ways: &[Cut]) -> bool {
    ways.iter()
        .any(|way| matches!(way.kind(), WordKind::Full | WordKind::FunctionalTerm))
}

/// The rest of the name in another spelling, after a word that cannot be read. `None` when
/// nothing is left to try. `Tokeniser.fixWord`
fn repair(
    words: &mut Vec<SplitWord>,
    (word, rest): (&str, &str),
    spaces: Spaces,
    cutter: &mut Cutter<'_>,
) -> Result<Option<String>, Refusal> {
    if let Some(after) = after_compound_phrase(rest)
        && let Some(last) = words.last_mut()
        && stands_alone(&last.ways)
    {
        last.ends_component = true;
        return Ok(Some(format!("{word}{after}")));
    }
    if is_collective_index(rest) {
        return Ok(Some(word.to_owned()));
    }
    if spaces == Spaces::Keep {
        return Ok(None);
    }
    // Behind a substituent this is a usual hyphen, and not the space between two compounds.
    if let Some(after) = rest.strip_prefix(" - ") {
        return Ok(Some(format!("{word}-{after}")));
    }
    if let Some(after) = join_last(words, &format!("{word}{rest}"), cutter)? {
        return Ok(Some(after));
    }
    let joined = rest.split_once(' ');
    Ok(joined.map(|(start, end)| format!("{word}{start}{end}")))
}

/// Reads the last word again without the space behind it, as for `benzene sulfonamide`. Gives the
/// text after the new word. `Tokeniser.reverseSpaceRemoval`
fn join_last(
    words: &mut Vec<SplitWord>,
    unread: &str,
    cutter: &mut Cutter<'_>,
) -> Result<Option<String>, Refusal> {
    let Some(last) = words.last().filter(|last| !last.ends_component) else {
        return Ok(None);
    };
    let text = format!("{}{unread}", last.text);
    let Cuts { ways, read, .. } = cutter.cut(&text)?;
    let (word, rest) = text.split_at_checked(read).unwrap_or(("", &text));
    if word.len() <= last.text.len() || ways.is_empty() {
        return Ok(None);
    }
    let after = if rest.is_empty() {
        rest
    } else if let Some(after) = rest.strip_prefix([' ', '-']) {
        after
    } else {
        return Ok(None);
    };
    words.pop();
    words.extend(split_words(ways, word));
    Ok(Some(after.to_owned()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::words::samples::Tables;

    fn read(tables: &Tables, name: &str, spaces: Spaces) -> Phrase {
        tables
            .with_cutter(|cutter| split(name, spaces, cutter))
            .unwrap()
    }

    #[track_caller]
    fn words(tables: &Tables, name: &str, spaces: Spaces) -> Vec<SplitWord> {
        match read(tables, name, spaces) {
            Phrase::Words(words) => words,
            Phrase::Stuck(stuck) => panic!("{name}: {stuck:?}"),
        }
    }

    /// The words of `TokenizerTest` with their only cut: `hexane`, `hexachlorohexane`,
    /// `ethylChloride`, `bracketedHexachlorohexane`, `methyl`, `aceticacid` and `CCCP`.
    #[test]
    fn names_are_split_into_words_and_tokens() {
        let tables = Tables::load();
        let cases: [(&str, &[&str]); 8] = [
            ("hexane", &["hex|ane|"]),
            ("hexachlorohexane", &["hex|a|chloro||hex|ane|"]),
            ("ethyl chloride", &["eth|yl|", "chloride|"]),
            ("ethylchloride", &["eth|yl|", "chloride|"]),
            ("(hexachloro)hexane", &["(|hex|a|chloro|)||hex|ane|"]),
            ("methyl", &["meth|yl|"]),
            ("acetic acid", &["acet|ic acid|"]),
            (
                "Carbonyl cyanide m-chlorophenyl oxime",
                &["carbon|yl|", "cyanide|", "m-|chloro||phenyl|", "oxime|"],
            ),
        ];
        for (name, expected) in cases {
            let found = words(&tables, name, Spaces::Remove);
            let texts = found.iter().map(|word| {
                assert_eq!(word.ways.len(), 1, "{name}");
                let pieces: Vec<_> = word.ways[0].parts().flatten().map(|p| &*p.text).collect();
                pieces.join("|")
            });
            assert_eq!(texts.collect::<Vec<_>>(), expected, "{name}");
        }
    }

    /// `TokenizerTest`: `acceptableInterWordBreaks`, `semicolonAfterSubstituentIsInvalid`,
    /// `hexachlorohexaneeeeeee`, `compoundWithValidUse` and the two of its invalid uses.
    #[test]
    fn only_some_signs_stand_between_words() {
        use Spaces::{Keep, Remove};

        let tables = Tables::load();
        let cases = [
            ("methane ethane", Keep, true),
            ("methane-ethane", Keep, true),
            ("methane - ethane", Keep, true),
            ("methane -ethane", Keep, false),
            ("methane - ", Keep, false),
            ("ethyl; benzene", Keep, false),
            ("ethyl; benzene", Remove, false),
            ("hexachlorohexaneeeeeee", Remove, false),
            ("benzene compound with toluene", Remove, true),
            ("benzene and toluene", Remove, true),
            ("ethyl and toluene", Remove, false),
            ("and benzene", Remove, false),
        ];
        for (name, spaces, expected) in cases {
            let phrase = read(&tables, name, spaces);
            assert_eq!(matches!(phrase, Phrase::Words(_)), expected, "{name}");
        }
    }

    /// `TokenizerTest`: the tests of `ethyl - benzene` and `assertMethanolBenzeneComponentBoundary`.
    #[test]
    fn a_spaced_hyphen_separates_compounds_only() {
        let tables = Tables::load();
        let phrase = read(&tables, "ethyl - benzene", Spaces::Keep);
        assert!(matches!(phrase, Phrase::Stuck(stuck) if stuck.unread == "ethyl - benzene"));
        let [word] = &*words(&tables, "ethyl - benzene", Spaces::Remove) else {
            panic!("one word");
        };
        assert_eq!(word.text, "ethyl-benzene");
        assert!(!word.ends_component);
        for name in ["methanol; benzene", "methanol - benzene"] {
            for spaces in [Spaces::Keep, Spaces::Remove] {
                let found = words(&tables, name, spaces);
                let found = found.iter().map(|word| (&*word.text, word.ends_component));
                let expected = [("methanol", true), ("benzene", false)];
                assert_eq!(found.collect::<Vec<_>>(), expected);
            }
        }
    }

    #[test]
    fn a_space_too_much_is_removed() {
        let tables = Tables::load();
        let cases = [
            ("benzene sulfonamide", "benzenesulfonamide"),
            ("eth yl benzene", "ethyl/benzene"),
            ("benzene 9CI", "benzene"),
        ];
        for (name, expected) in cases {
            let found = words(&tables, name, Spaces::Remove);
            let texts: Vec<_> = found.iter().map(|word| &*word.text).collect();
            assert_eq!(texts.join("/"), expected);
        }
    }

    /// `TokenizerTest`: `partiallyInterpretatableLR` and the tests `tokenizePreservesSpaces...LR`.
    #[test]
    fn the_failure_is_about_the_name_as_written() {
        let tables = Tables::load();
        let cases = [
            (
                "ethyl-2H-foo|ene",
                ["ethyl-2H-foo|ene", "2H-foo|ene", "foo|ene"],
            ),
            (
                "ethyl acet|foo toluene",
                ["acet|foo toluene", "acet|foo toluene", "|foo toluene"],
            ),
            (
                "eth yl acet|foo toluene",
                ["acet|foo toluene", "acet|foo toluene", "|foo toluene"],
            ),
        ];
        for (name, expected) in cases {
            let Phrase::Stuck(stuck) = read(&tables, name, Spaces::Remove) else {
                panic!("{name} is read");
            };
            let found = [&*stuck.unread, &*stuck.incomplete, &*stuck.unknown];
            assert_eq!(found, expected, "{name}");
            let rest = expected[2].to_owned();
            assert_eq!(stuck.refusal(), Refusal::Unknown { rest });
        }
        // Every letter of an incomplete word can be known.
        let Phrase::Stuck(stuck) = read(&tables, "eth", Spaces::Remove) else {
            panic!("it is read");
        };
        let rest = "eth".to_owned();
        assert_eq!(stuck.refusal(), Refusal::Unknown { rest });
    }
}
