//! Walks through the grammar, one token after the other.

use std::mem;
use std::sync::Mutex;

use super::cache::{Cache, State};
use super::network::Network;
use crate::budget::Budget;
use crate::reading::{LoadError, Refusal};
use crate::vocabulary::rules::Rules;
use crate::vocabulary::symbols::{Symbol, SymbolSet};

/// How many caches wait for the next name. More threads may read at the same time, but the caches
/// of the others are thrown away.
pub(super) const SPARE_CACHES: usize = 2;
/// A cache with more spots than this is thrown away after the name. It is about 6 MB, and all the
/// names of the corpus together need 4 MB.
const MAX_SPOTS: usize = 400_000;

/// The rules, and the states that were worked out for earlier names.
#[derive(Debug)]
pub(crate) struct Grammar {
    pub(super) network: Network,
    pub(super) spare: Mutex<Vec<Cache>>,
    /// [`MAX_SPOTS`], and less in a test.
    pub(super) max_spots: usize,
}

impl Grammar {
    pub(crate) fn new(rules: &Rules) -> Result<Self, LoadError> {
        Ok(Self {
            network: Network::new(rules)?,
            spare: Mutex::default(),
            max_spots: MAX_SPOTS,
        })
    }

    /// Starts to read a name. One walk serves all its words and all the ways to cut them.
    pub(crate) fn walk(&self) -> Result<Walk<'_>, Refusal> {
        // Without a spare cache the walk is slower, and gives the same states.
        let spare = self.spare.lock().ok().and_then(|mut spare| spare.pop());
        let mut cache = spare.unwrap_or_default();
        let start = cache.start(&self.network)?;
        Ok(Walk {
            grammar: self,
            cache,
            start,
        })
    }
}

/// The grammar while one name is read. It keeps the states that it works out for the next name.
#[derive(Debug)]
pub(crate) struct Walk<'grammar> {
    grammar: &'grammar Grammar,
    cache: Cache,
    start: State,
}

impl Walk<'_> {
    /// The state before the first token of a word.
    pub(crate) const fn start(&self) -> State {
        self.start
    }

    /// The kinds of token that may come next.
    pub(crate) fn follow(&self, state: State) -> SymbolSet {
        self.cache.follow(state)
    }

    /// Whether the tokens up to here are a complete word.
    pub(crate) fn accepts(&self, state: State) -> bool {
        self.cache.accepts(state)
    }

    /// The state after one more token. `None` when a token of this kind may not follow.
    ///
    /// The price is the size of the new state, which is the work that a new cache would need. It
    /// does not depend on what the cache holds, so a name is never refused because of the names
    /// before it.
    pub(crate) fn step(
        &mut self,
        state: State,
        symbol: Symbol,
        budget: &mut Budget,
    ) -> Result<Option<State>, Refusal> {
        let next = self.cache.step(&self.grammar.network, state, symbol)?;
        budget.spend(next.map_or(1, |next| self.cache.size(next)))?;
        Ok(next)
    }
}

impl Drop for Walk<'_> {
    fn drop(&mut self) {
        if self.cache.spots() > self.grammar.max_spots {
            return;
        }
        if let Ok(mut spare) = self.grammar.spare.lock()
            && spare.len() < SPARE_CACHES
        {
            spare.push(mem::take(&mut self.cache));
        }
    }
}
