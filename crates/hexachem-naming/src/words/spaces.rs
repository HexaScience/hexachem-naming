//! Spaces that are missing in a name, and spaces that are too much.

use crate::reading::Refusal;
use crate::tokens::{Cut, Piece};
use crate::tree::word_rules::WordKind;

/// A word with every way to cut it. `ParseWord`
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct SplitWord {
    pub(super) text: String,
    pub(super) ways: Vec<Cut>,
    /// Whether the name says that the next word belongs to another compound, as `;` does.
    pub(super) ends_component: bool,
}

impl SplitWord {
    fn new(text: String, ways: Vec<Cut>) -> Self {
        Self {
            text,
            ways,
            ends_component: false,
        }
    }
}

/// Makes one word of the letters, or several when each way to cut them needs a missing space, as
/// in `ethylchloride`.
///
/// The fewest words are the best, then the longest functional term: `ethylthiocyanate` is `ethyl
/// thiocyanate` and not `ethylthio cyanate`. `WordTools.splitIntoParseWords`
pub(super) fn split_words(ways: Vec<Cut>, text: &str) -> Vec<SplitWord> {
    let (missing, usual): (Vec<_>, Vec<_>) = ways.into_iter().partition(misses_space);
    if !usual.is_empty() {
        return vec![SplitWord::new(text.to_owned(), usual)];
    }
    let mut rows: Vec<Vec<Cut>> = missing.iter().map(split_way).collect();
    let fewest = rows.iter().map(Vec::len).min().unwrap_or(0);
    rows.retain(|row| row.len() == fewest);
    let term_length = |row: &Vec<Cut>| {
        let mut words = row.iter().rev();
        let term = words.find(|cut| cut.kind() == WordKind::FunctionalTerm);
        term.map_or(0, |term| term.text().len())
    };
    let longest = rows.iter().map(term_length).max().unwrap_or(0);
    rows.retain(|row| term_length(row) == longest);
    let words = (0..fewest).map(|place| {
        let mut ways: Vec<Cut> = Vec::new();
        for cut in rows.iter().filter_map(|row| row.get(place)) {
            // A word that is cut in one way only stays certain.
            if !ways.contains(cut) {
                ways.push(cut.clone());
            }
        }
        SplitWord::new(ways.first().map(Cut::text).unwrap_or_default(), ways)
    });
    words.collect()
}

/// Whether a functional term stands beside something else.
fn misses_space(cut: &Cut) -> bool {
    let is_term = |part: &[Piece]| end(part) == Some(WordKind::FunctionalTerm);
    cut.parts().count() > 1 && cut.parts().any(is_term)
}

fn end(part: &[Piece]) -> Option<WordKind> {
    part.last()?.ends
}

/// The words of one way to cut the letters.
fn split_way(cut: &Cut) -> Vec<Cut> {
    let mut words = Vec::new();
    let mut open = Vec::new();
    let mut close = |open: &mut Vec<Piece>| words.extend(Cut::new(std::mem::take(open)));
    for part in cut.parts() {
        let kind = end(part);
        if kind == Some(WordKind::FunctionalTerm) {
            close(&mut open);
        }
        open.extend_from_slice(part);
        if matches!(kind, Some(WordKind::FunctionalTerm | WordKind::Full)) {
            close(&mut open);
        }
    }
    close(&mut open);
    words
}

/// Refuses `(ethyl]benzene`, which OPSIN reads. A bracket without a partner is for
/// [`close_brackets`].
pub(super) fn match_brackets(name: &str) -> Result<(), Refusal> {
    let mut open = Vec::new();
    for (at, letter) in name.char_indices() {
        let partner = match letter {
            '(' => ')',
            '[' => ']',
            '{' => '}',
            ')' | ']' | '}' => {
                if open.pop().is_some_and(|partner| partner != letter) {
                    let start = name.get(..=at).unwrap_or(name);
                    let reason = format!("the last two brackets of \"{start}\" do not match");
                    return Err(Refusal::Contradiction(reason));
                }
                continue;
            }
            _ => continue,
        };
        open.push(partner);
    }
    Ok(())
}

/// Removes the spaces inside brackets. Refused when a bracket has no partner.
/// `WordTools.removeWhiteSpaceIfBracketsAreUnbalanced`
pub(super) fn close_brackets(name: &str) -> Result<String, Refusal> {
    let mut level = 0_i32;
    let mut text = String::with_capacity(name.len());
    for letter in name.chars() {
        match letter {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            ' ' if level > 0 => continue,
            _ => {}
        }
        text.push(letter);
    }
    if level == 0 {
        Ok(text)
    } else {
        let side = if level > 0 { "closing" } else { "opening" };
        let reason = format!("a {side} bracket is missing in \"{name}\"");
        Err(Refusal::Contradiction(reason))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tokens::Cuts;
    use crate::words::samples::Tables;

    /// Makes cuts from texts: `poly_ foo.` is a functional term and a main part. `=` ends a
    /// substituent. The capital letter says which of two kinds of token it is.
    fn cut(tables: &Tables, text: &str) -> Cut {
        let Cuts { ways, .. } = tables.cut("hexane");
        let token = ways[0].parts().next().unwrap()[0].token;
        let symbols = tables.vocabulary.symbols();
        let mut pieces = Vec::new();
        for part in text.split(' ') {
            let (letters, end) = part.split_at(part.len() - 1);
            let end = match end {
                "=" => '\u{e9}',
                "." => '\u{e2}',
                _ => '\u{fb}',
            };
            let kind = if letters.starts_with('F') { 'b' } else { 'a' };
            for (text, letter) in [(letters, kind), ("", end)] {
                let symbol = symbols.get(letter).unwrap();
                let ends = symbols.ending(symbol);
                pieces.push(Piece {
                    symbol,
                    token,
                    text: text.into(),
                    ends,
                });
            }
        }
        Cut::new(pieces).unwrap()
    }

    /// The cases of `WordToolsTest`.
    #[test]
    fn a_missing_space_gives_two_words() {
        let tables = Tables::load();
        let cases: [(&[&str], &[&[&str]]); 9] = [
            (&["fooane."], &[&["fooane."]]),
            (&["fooyl= fooane."], &[&["fooyl= fooane."]]),
            (&["functionalfoo_"], &[&["functionalfoo_"]]),
            (&["fooane.", "Fooane."], &[&["fooane.", "Fooane."]]),
            (&["poly_ foo="], &[&["poly_"], &["foo="]]),
            (&["poly_ foo."], &[&["poly_"], &["foo."]]),
            (
                &["fooyl= functionalfoo_"],
                &[&["fooyl="], &["functionalfoo_"]],
            ),
            (
                &["fooyl= functionalfoo_", "Fooyl= functionalfoo_"],
                &[&["fooyl=", "Fooyl="], &["functionalfoo_"]],
            ),
            (
                &["fooyl= functionalfoo_", "fooylfunc= tionalfoo_"],
                &[&["fooyl="], &["functionalfoo_"]],
            ),
        ];
        let cuts = |texts: &[&str]| -> Vec<_> { texts.iter().map(|t| cut(&tables, t)).collect() };
        for (ways, expected) in cases {
            let ways = cuts(ways);
            let text = ways[0].text();
            let words = split_words(ways, &text);
            let found: Vec<_> = words.iter().map(|word| word.ways.clone()).collect();
            let expected: Vec<_> = expected.iter().map(|texts| cuts(texts)).collect();
            assert_eq!(found, expected, "{text}");
            let texts: String = words.iter().map(|word| &*word.text).collect();
            assert_eq!(texts, text);
        }
    }

    #[test]
    fn a_bracket_and_its_partner_are_of_one_kind() {
        for name in ["(ethyl)benzene", "{[a(b)]c}", "bicyclo[2.2.1]x", "(a", "a)"] {
            match_brackets(name).unwrap();
        }
        for name in [
            "(ethyl]benzene",
            "[a(b])",
            "{a)",
            "x (1:2]",
            "bicyclo[2.2.1)x",
        ] {
            match_brackets(name).unwrap_err();
        }
    }

    #[test]
    fn brackets_need_a_partner() {
        let closed = close_brackets("(2- chloro ethyl) [a b] c");
        assert_eq!(closed.as_deref(), Ok("(2-chloroethyl) [ab] c"));
        close_brackets("(ethyl benzene").unwrap_err();
        close_brackets("ethyl) benzene").unwrap_err();
    }
}
