//! Says which tokens may follow each other, from the rules in `resources/regexes.xml`.
//!
//! The grammar reads kinds of token, not letters: [`crate::vocabulary::Vocabulary::tokens_at`]
//! finds the tokens of a word. A search goes like this, once for each way to cut the word:
//!
//! ```text
//! let mut walk = grammar.walk()?;
//! let state = walk.start();
//! for found in vocabulary.tokens_at(word, at, &walk.follow(state)) {
//!     walk.step(state, found.symbol, budget)?   // the state at found.end
//! }
//! ```

pub(crate) mod cache;
mod network;
#[cfg(test)]
mod search;
pub(crate) mod walk;

pub(crate) use walk::Grammar;
