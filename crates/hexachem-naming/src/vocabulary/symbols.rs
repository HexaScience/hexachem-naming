//! The kinds of token, as the rules of the grammar see them.

use std::collections::BTreeSet;

use super::tables::{GRAMMAR, wrong};
use crate::reading::LoadError;
use crate::tree::word_rules::WordKind;

/// A kind of token. OPSIN writes it as one letter and calls it an annotation.
///
/// The order is the order of these letters, in which the search has to try the kinds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct Symbol(u8);

/// The number of 64-bit words that have a bit for every [`Symbol`].
const WORDS: usize = 4;

/// A set of kinds.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub(crate) struct SymbolSet([u64; WORDS]);

impl SymbolSet {
    pub(crate) fn insert(&mut self, symbol: Symbol) {
        for (word, bits) in self.0.iter_mut().zip(symbol.bits()) {
            *word |= bits;
        }
    }

    pub(crate) fn contains(&self, symbol: Symbol) -> bool {
        let bits = self.0.iter().zip(symbol.bits());
        bits.into_iter().any(|(word, bit)| word & bit != 0)
    }
}

impl FromIterator<Symbol> for SymbolSet {
    fn from_iter<I: IntoIterator<Item = Symbol>>(symbols: I) -> Self {
        let mut set = Self::default();
        for symbol in symbols {
            set.insert(symbol);
        }
        set
    }
}

impl Symbol {
    /// The set that holds only this kind.
    fn bits(self) -> [u64; WORDS] {
        let mut words = [0; WORDS];
        if let Some(word) = words.get_mut(usize::from(self.0 / 64)) {
            *word = 1 << (self.0 % 64);
        }
        words
    }
}

/// Every kind that the grammar speaks about.
#[derive(Debug)]
pub(crate) struct Symbols {
    /// The letters of the tables in ascending order. The place of a letter is its symbol.
    letters: Vec<char>,
    /// The kinds that end a part of a word.
    endings: [(Symbol, WordKind); 3],
}

impl Symbols {
    pub(super) fn new(letters: BTreeSet<char>) -> Result<Self, LoadError> {
        let letters: Vec<_> = letters.into_iter().collect();
        let ending = |letter, kind| {
            let symbol = find(&letters, letter);
            let symbol = symbol.ok_or_else(|| wrong(GRAMMAR, format!("no symbol {letter}")))?;
            Ok((symbol, kind))
        };
        let endings = [
            ending('é', WordKind::Substituent)?,
            ending('â', WordKind::Full)?,
            ending('û', WordKind::FunctionalTerm)?,
        ];
        if u8::try_from(letters.len()).is_err() {
            return Err(wrong(GRAMMAR, "more than 255 symbols"));
        }
        Ok(Self { letters, endings })
    }

    /// The kind that the tables write as `letter`.
    pub(crate) fn get(&self, letter: char) -> Option<Symbol> {
        find(&self.letters, letter)
    }

    /// The letter of the tables, for a message.
    pub(crate) fn letter(&self, symbol: Symbol) -> Option<char> {
        self.letters.get(usize::from(symbol.0)).copied()
    }

    /// What a word is when this token is its last one. A word with several parts has such a token
    /// at the end of each part. `None` for every other kind.
    pub(crate) fn ending(&self, symbol: Symbol) -> Option<WordKind> {
        let ending = self.endings.iter().find(|(end, _)| *end == symbol);
        ending.map(|(_, kind)| *kind)
    }
}

fn find(letters: &[char], letter: char) -> Option<Symbol> {
    let place = letters.binary_search(&letter).ok()?;
    u8::try_from(place).ok().map(Symbol)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbols_keep_the_order_of_their_letters() {
        let symbols = Symbols::new("éZâaûĊA".chars().collect()).unwrap();
        let ordered = ['A', 'Z', 'a', 'â', 'é', 'û', 'Ċ'];
        let found = ordered.map(|letter| symbols.get(letter).unwrap());
        assert!(found.is_sorted());
        assert_eq!(found.map(|symbol| symbols.letter(symbol).unwrap()), ordered);
        assert_eq!(symbols.get('B'), None);
        assert_eq!(symbols.ending(found[4]), Some(WordKind::Substituent));
        assert_eq!(symbols.ending(found[0]), None);
    }

    #[test]
    fn a_set_holds_what_was_put_in() {
        let all: Vec<_> = (0..=u8::MAX).map(Symbol).collect();
        let odd: SymbolSet = all.iter().copied().filter(|s| s.0 % 2 == 1).collect();
        for symbol in all {
            assert_eq!(odd.contains(symbol), symbol.0 % 2 == 1, "{symbol:?}");
        }
    }
}
