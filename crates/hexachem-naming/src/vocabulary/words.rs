//! The tokens that are given by their letters, and the search for them.

use super::symbols::Symbol;

/// The place of a token in the list of the vocabulary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) struct TokenId(pub(super) usize);

/// A text of the tables with its kind and its token.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Entry {
    pub(super) text: Box<str>,
    pub(super) symbol: Symbol,
    pub(super) token: TokenId,
}

/// All entries, sorted by their text and then by their kind.
///
/// The texts that start with the same letters stand together, and the shortest is the first. So
/// the search needs no tree of letters: each letter of the name makes the range smaller.
#[derive(Debug)]
pub(super) struct Words(Vec<Entry>);

impl Words {
    pub(super) fn new(mut entries: Vec<Entry>) -> Self {
        // When two entries have the same text and kind, OPSIN keeps the last one. The sort keeps
        // the order of equals.
        entries.reverse();
        entries.sort_by(|a, b| (&a.text, a.symbol).cmp(&(&b.text, b.symbol)));
        entries.dedup_by(|a, b| (&a.text, a.symbol) == (&b.text, b.symbol));
        entries.shrink_to_fit();
        Self(entries)
    }

    #[cfg(test)]
    pub(super) fn entries(&self) -> &[Entry] {
        &self.0
    }

    /// The entries that `text` starts with, the shortest first. An empty text of the tables is
    /// one of them.
    pub(super) fn starting(&self, text: &[u8]) -> impl Iterator<Item = &Entry> {
        let mut range = self.0.as_slice();
        (0..=text.len())
            .map_while(move |length| {
                if let Some(place) = length.checked_sub(1) {
                    let letter = text.get(place);
                    let letter_of = |entry: &Entry| entry.text.as_bytes().get(place).copied();
                    let start = range.partition_point(|e| letter_of(e).as_ref() < letter);
                    range = range.get(start..)?;
                    let end = range.partition_point(|e| letter_of(e).as_ref() == letter);
                    range = range.get(..end)?;
                }
                let complete = range.partition_point(|entry| entry.text.len() == length);
                let found = range.get(..complete)?;
                (!range.is_empty()).then_some(found)
            })
            .flatten()
    }

    /// The token with exactly this text and kind.
    pub(super) fn exactly(&self, text: &str, symbol: Symbol) -> Option<TokenId> {
        let order = |entry: &Entry| (entry.text.as_ref(), entry.symbol).cmp(&(text, symbol));
        let place = self.0.binary_search_by(order).ok()?;
        self.0.get(place).map(|entry| entry.token)
    }
}

#[cfg(test)]
mod tests {
    use super::super::symbols::Symbols;
    use super::*;

    fn words(texts: &[&str]) -> Words {
        let symbol = Symbols::new("éâû".chars().collect()).unwrap().get('é');
        let entries = texts.iter().enumerate().map(|(place, text)| Entry {
            text: (*text).into(),
            symbol: symbol.unwrap(),
            token: TokenId(place),
        });
        Words::new(entries.collect())
    }

    /// The cases of `RadixTrieTest` of OPSIN that read from left to right.
    #[test]
    fn every_start_of_the_text_is_found() {
        let cases: [(&[&str], &str, &[usize]); 7] = [
            (&["benzene"], "benzene", &[7]),
            (&["phenyl"], "phenylbenzene", &[6]),
            (&["pyridinyl", "phenyl"], "phenylbenzene", &[6]),
            (&[""], "phenylbenzene", &[0]),
            (&["methyl", "methylidene"], "methylidene", &[6, 11]),
            (&["abcdef", "a", "", "acd", "ab", "abcf"], "abc", &[0, 1, 2]),
            (&["benzene"], "", &[]),
        ];
        for (texts, name, expected) in cases {
            let words = words(texts);
            let found = words.starting(name.as_bytes());
            let ends: Vec<_> = found.map(|entry| entry.text.len()).collect();
            assert_eq!(ends, expected, "{texts:?} in {name}");
        }
    }

    #[test]
    fn the_last_of_two_equal_entries_wins() {
        let words = words(&["ol", "ene", "ol"]);
        let symbol = words.entries()[0].symbol;
        assert_eq!(words.entries().len(), 2);
        assert_eq!(words.exactly("ol", symbol), Some(TokenId(2)));
        assert_eq!(words.exactly("o", symbol), None);
    }
}
