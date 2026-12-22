//! The states of the grammar that are known already.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use super::network::{Network, Node, NodeId};
use crate::reading::{Limit, Refusal};
use crate::vocabulary::symbols::{Symbol, SymbolSet};

/// Where the grammar is after some tokens. It has a meaning only in the walk that gave it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) struct State(u32);

/// The rules that wait for the one that is read now. The number 0 is the empty list.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct CallerId(u32);

/// A rule that waits: where it goes on, and what waits for it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Caller {
    back: NodeId,
    above: CallerId,
}

/// A token that may come now, and the place that it leads to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Spot {
    symbol: Symbol,
    next: NodeId,
    caller: CallerId,
}

/// All that decides what may follow. Two rows of tokens that lead to equal places are one state.
#[derive(Debug, PartialEq, Eq, Hash)]
struct Place {
    /// Whether the word may end here.
    accepts: bool,
    /// Sorted, each one once.
    spots: Box<[Spot]>,
}

#[derive(Debug)]
struct Known {
    place: Arc<Place>,
    follow: SymbolSet,
    /// The states behind this one that were asked for.
    next: Vec<(Symbol, State)>,
}

/// The states that were worked out. A state is worked out once, from the network alone, so the
/// states that are in here already never change an answer.
#[derive(Debug, Default)]
pub(super) struct Cache {
    callers: Vec<Caller>,
    caller_ids: HashMap<Caller, CallerId>,
    states: Vec<Known>,
    state_ids: HashMap<Arc<Place>, State>,
    /// The number of spots of all states, which is what takes the memory.
    spots: usize,
    /// Kept from one state to the next to save their memory.
    open: Vec<(NodeId, CallerId)>,
    seen: HashSet<(NodeId, CallerId)>,
}

/// The list of waiting rules is empty.
const NOBODY: CallerId = CallerId(0);

impl Cache {
    /// The state before the first token.
    pub(super) fn start(&mut self, network: &Network) -> Result<State, Refusal> {
        if self.states.is_empty() {
            self.open.push((network.start(), NOBODY));
            self.work_out(network)
        } else {
            Ok(State(0))
        }
    }

    pub(super) const fn spots(&self) -> usize {
        self.spots
    }

    /// The kinds of token that may follow.
    pub(super) fn follow(&self, state: State) -> SymbolSet {
        self.known(state)
            .map(|known| known.follow)
            .unwrap_or_default()
    }

    /// Whether the word may end here.
    pub(super) fn accepts(&self, state: State) -> bool {
        self.known(state).is_some_and(|known| known.place.accepts)
    }

    /// The number of places in the rules that a state stands for, and one for the state.
    pub(super) fn size(&self, state: State) -> u64 {
        let spots = self.known(state).map(|known| known.place.spots.len());
        spots
            .and_then(|spots| u64::try_from(spots).ok())
            .unwrap_or_default()
            + 1
    }

    /// The state after one more token. `None` when a token of this kind may not follow.
    pub(super) fn step(
        &mut self,
        network: &Network,
        state: State,
        symbol: Symbol,
    ) -> Result<Option<State>, Refusal> {
        let Some(known) = self.known(state) else {
            return Ok(None);
        };
        if !known.follow.contains(symbol) {
            return Ok(None);
        }
        if let Some((_, next)) = known.next.iter().find(|(kind, _)| *kind == symbol) {
            return Ok(Some(*next));
        }
        let place = Arc::clone(&known.place);
        let start = place.spots.partition_point(|spot| spot.symbol < symbol);
        let after = place.spots.iter().skip(start);
        let after = after.take_while(|spot| spot.symbol == symbol);
        self.open.extend(after.map(|spot| (spot.next, spot.caller)));
        let next = self.work_out(network)?;
        let place = usize::try_from(state.0).ok();
        if let Some(known) = place.and_then(|place| self.states.get_mut(place)) {
            known.next.push((symbol, next));
        }
        Ok(Some(next))
    }

    fn known(&self, state: State) -> Option<&Known> {
        self.states.get(usize::try_from(state.0).ok()?)
    }

    /// The state for the places in `open`: follows every way that needs no token.
    fn work_out(&mut self, network: &Network) -> Result<State, Refusal> {
        let mut accepts = false;
        let mut spots = Vec::new();
        self.seen.clear();
        while let Some((node, caller)) = self.open.pop() {
            if !self.seen.insert((node, caller)) {
                continue;
            }
            match network.node(node) {
                Node::Symbol(symbol, next) => spots.push(Spot {
                    symbol,
                    next,
                    caller,
                }),
                Node::Fork(one, other) => self.open.extend([(one, caller), (other, caller)]),
                // The last call of a rule has nothing to come back to.
                Node::Call { rule, back } if back == Network::END => {
                    self.open.push((rule, caller));
                }
                Node::Call { rule, back } => {
                    let caller = self.caller(Caller {
                        back,
                        above: caller,
                    })?;
                    self.open.push((rule, caller));
                }
                Node::End => {
                    let above = usize::try_from(caller.0).ok();
                    let above = above.and_then(|place| self.callers.get(place.checked_sub(1)?));
                    if let Some(waiting) = above {
                        self.open.push((waiting.back, waiting.above));
                    } else {
                        accepts = true;
                    }
                }
            }
        }
        spots.sort_unstable();
        spots.dedup();
        let place = Place {
            accepts,
            spots: spots.into(),
        };
        if let Some(state) = self.state_ids.get(&place) {
            return Ok(*state);
        }
        let state = State(next_number(self.states.len())?);
        let place = Arc::new(place);
        self.spots += place.spots.len();
        self.states.push(Known {
            follow: place.spots.iter().map(|spot| spot.symbol).collect(),
            place: Arc::clone(&place),
            next: Vec::new(),
        });
        self.state_ids.insert(place, state);
        Ok(state)
    }

    fn caller(&mut self, caller: Caller) -> Result<CallerId, Refusal> {
        if let Some(known) = self.caller_ids.get(&caller) {
            return Ok(*known);
        }
        self.callers.push(caller);
        // One more than the place in the list, because 0 is nobody.
        let id = CallerId(next_number(self.callers.len())?);
        self.caller_ids.insert(caller, id);
        Ok(id)
    }
}

/// The grammar has about 40,000 states and 60,000 lists of callers, so the numbers never run out.
fn next_number(count: usize) -> Result<u32, Refusal> {
    u32::try_from(count)
        .ok()
        .ok_or(Refusal::LimitReached(Limit::Work))
}
