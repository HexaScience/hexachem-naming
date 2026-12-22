//! The tokens that are given by an expression, such as positions and stereochemical terms.

use std::collections::HashMap;
use std::sync::Mutex;

use regex_automata::hybrid::dfa::{Cache, DFA};
use regex_automata::nfa::thompson::{self, WhichCaptures};
use regex_automata::util::syntax;
use regex_automata::{Anchored, Input, MatchKind};

use super::tables::Row;
use crate::reading::LoadError;

/// The most memory that the states of one expression may take, in bytes. Over it the automaton
/// forgets its states and works them out again.
const MAX_CACHE: usize = 256 * 1024;

/// What finds the end of a token.
#[derive(Debug)]
pub(super) enum Pattern {
    /// The longest text that an expression accepts.
    Longest(Box<Longest>),
    /// An empty token that does not stand after a letter.
    NotAfterLetter,
    /// An empty token that does not stand before a letter.
    NotBeforeLetter,
}

/// An automaton that works out its states when a text needs them. All states of all expressions
/// take 240 ms to work out, and a name needs few of them.
#[derive(Debug)]
pub(super) struct Longest {
    automaton: DFA,
    cache: Mutex<Cache>,
}

impl Pattern {
    /// Reads an expression of the tables whose macros are replaced.
    pub(super) fn new(row: &Row<'_>, expression: &str) -> Result<Self, LoadError> {
        // The only two expressions that look at a neighbour. An automaton cannot.
        match expression {
            "(?<![A-Za-z])" => return Ok(Self::NotAfterLetter),
            "(?![A-Za-z])" => return Ok(Self::NotBeforeLetter),
            _ => {}
        }
        // The tables escape these two signs without need, and `\<` is the start of a word here.
        let expression = expression.replace(r"\<", "<").replace(r"\>", ">");
        let automaton = DFA::builder()
            .configure(
                DFA::config()
                    // The longest match, as the automata of OPSIN give it.
                    .match_kind(MatchKind::All)
                    .cache_capacity(MAX_CACHE)
                    // It may forget its states as often as it has to, and never gives up.
                    .minimum_cache_clear_count(None),
            )
            .thompson(
                thompson::Config::new()
                    .utf8(false)
                    .which_captures(WhichCaptures::None),
            )
            .syntax(syntax::Config::new().unicode(false).utf8(false))
            .build(&expression)
            .map_err(|error| row.wrong(error))?;
        let cache = Mutex::new(automaton.create_cache());
        Ok(Self::Longest(Box::new(Longest { automaton, cache })))
    }

    /// The end of the token that starts at `at`.
    pub(super) fn end(&self, text: &str, at: usize) -> Option<usize> {
        let text = text.as_bytes();
        let is_letter = |place: Option<usize>| {
            let letter = place.and_then(|place| text.get(place));
            letter.is_some_and(u8::is_ascii_alphabetic)
        };
        match self {
            Self::Longest(longest) => Some(at + longest.length(text.get(at..)?)?),
            Self::NotAfterLetter => (!is_letter(at.checked_sub(1))).then_some(at),
            Self::NotBeforeLetter => (!is_letter(Some(at))).then_some(at),
        }
    }
}

impl Longest {
    /// The length of the longest match at the start of a text.
    fn length(&self, text: &[u8]) -> Option<usize> {
        let input = Input::new(text).anchored(Anchored::Yes);
        // The search fails only when it gives up, which this automaton never does.
        let found = if let Ok(mut cache) = self.cache.lock() {
            self.automaton.try_search_fwd(&mut cache, &input)
        } else {
            // Another thread stopped in the middle of a search. A new cache is slower, and right.
            let mut cache = self.automaton.create_cache();
            self.automaton.try_search_fwd(&mut cache, &input)
        };
        Some(found.ok()??.offset())
    }
}

/// Texts with a name, which stands between two `%` where an expression uses them.
#[derive(Debug, Default)]
pub(super) struct Macros<'table>(HashMap<&'table str, String>);

impl<'table> Macros<'table> {
    pub(super) fn insert(&mut self, name: &'table str, text: String) {
        self.0.insert(name, text);
    }

    /// The expression of a row, with the text of each macro in the place of its name.
    pub(super) fn replace(&self, row: &Row<'_>) -> Result<String, LoadError> {
        let mut rest = row.needed("regex")?;
        let mut expression = String::new();
        while let Some((before, from)) = rest.split_once('%') {
            let (name, after) = from
                .split_once('%')
                .ok_or_else(|| row.wrong("a % without its partner"))?;
            let name = format!("%{name}%");
            let text = self.0.get(name.as_str());
            let text = text.ok_or_else(|| row.wrong(format_args!("{name} is not above")))?;
            expression.push_str(before);
            expression.push_str(text);
            rest = after;
        }
        expression.push_str(rest);
        Ok(expression)
    }
}
