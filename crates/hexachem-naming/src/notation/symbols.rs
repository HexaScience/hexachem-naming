//! Cuts a text into its symbols.

use thiserror::Error;

use super::atom_text::AtomText;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// Why a text gives no fragment.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub(super) enum Problem {
    /// The text breaks a rule of the notation.
    #[error("{0}")]
    Wrong(&'static str),
    /// The workshop or the budget said no.
    #[error(transparent)]
    Refused(#[from] Refusal),
}

/// One symbol of a text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Symbol {
    Atom(AtomText),
    Order(BondOrder),
    Slash(Slash),
    /// The number of a ring bond, at its first or second end.
    Ring(u8),
    BranchStart,
    BranchEnd,
    /// The dot between two parts that are not joined.
    Gap,
}

/// The direction of a bond beside a double bond, read from its first atom to its second one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Slash {
    /// The second atom is higher: `/`.
    Up,
    /// The second atom is lower: `\`.
    Down,
}

/// What is left of a text.
#[derive(Debug, Clone, Copy)]
pub(super) struct Cursor<'text> {
    rest: &'text str,
}

impl<'text> Cursor<'text> {
    pub(super) const fn new(text: &'text str) -> Self {
        Self { rest: text }
    }

    pub(super) fn next_char(&mut self) -> Option<char> {
        let mut chars = self.rest.chars();
        let next = chars.next()?;
        self.rest = chars.as_str();
        Some(next)
    }

    /// Passes over this letter when it is the next one.
    pub(super) fn eat(&mut self, wanted: char) -> bool {
        self.next_if(|next| next == wanted).is_some()
    }

    pub(super) fn next_if(&mut self, accepted: impl Fn(char) -> bool) -> Option<char> {
        let next = self.rest.chars().next().filter(|next| accepted(*next))?;
        self.next_char();
        Some(next)
    }

    /// The digits that come next, which may be none.
    pub(super) fn digits(&mut self) -> &'text str {
        let rest = self
            .rest
            .trim_start_matches(|next: char| next.is_ascii_digit());
        let digits = self.rest.strip_suffix(rest).unwrap_or_default();
        self.rest = rest;
        digits
    }

    /// The next symbol, or `None` at the end.
    pub(super) fn next_symbol(&mut self) -> Result<Option<Symbol>, Problem> {
        let Some(next) = self.next_char() else {
            return Ok(None);
        };
        let symbol = match next {
            '(' => Symbol::BranchStart,
            ')' => Symbol::BranchEnd,
            '.' => Symbol::Gap,
            '/' => Symbol::Slash(Slash::Up),
            '\\' => Symbol::Slash(Slash::Down),
            '%' => Symbol::Ring(self.long_ring_number()?),
            '[' => {
                let (inside, rest) = self
                    .rest
                    .split_once(']')
                    .ok_or(Problem::Wrong("a bracket is not closed"))?;
                self.rest = rest;
                Symbol::Atom(AtomText::in_brackets(inside)?)
            }
            _ => {
                if let Some(order) = bond_order(next) {
                    Symbol::Order(order)
                } else if let Some(number) = next.to_digit(10) {
                    Symbol::Ring(small(number)?)
                } else {
                    Symbol::Atom(AtomText::bare(next, self)?)
                }
            }
        };
        Ok(Some(symbol))
    }

    /// Exactly two digits: `%100` is the ring 10 and the ring 0.
    fn long_ring_number(&mut self) -> Result<u8, Problem> {
        let mut digit = || self.next_char().and_then(|next| next.to_digit(10));
        let (Some(tens), Some(ones)) = (digit(), digit()) else {
            return Err(Problem::Wrong("the ring number after % needs two digits"));
        };
        small(10 * tens + ones)
    }
}

/// The order that `-`, `=` or `#` stands for.
pub(super) const fn bond_order(symbol: char) -> Option<BondOrder> {
    match symbol {
        '-' => Some(BondOrder::Single),
        '=' => Some(BondOrder::Double),
        '#' => Some(BondOrder::Triple),
        _ => None,
    }
}

/// A number that has to fit in a small type.
pub(super) fn small<N, T: TryFrom<N>>(number: N) -> Result<T, Problem> {
    T::try_from(number).ok().ok_or(TOO_LARGE)
}

pub(super) const TOO_LARGE: Problem = Problem::Wrong("a number is too large");
