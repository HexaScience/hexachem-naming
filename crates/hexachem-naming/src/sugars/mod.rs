//! Closes the rings of carbohydrates and sets their configurations.
//!
//! The entries, in the order in which they are due:
//!
//! 1. [`series::apply`] for `D` and `L`, before anything else.
//! 2. [`stems::settle`] for the chain, its ring and alpha or beta, before the meaning of the other
//!    positions is looked for.
//! 3. [`linkages::apply`] for `(1->4)`, when the suffixes are done.
//! 4. [`prefixes::apply`] for `gluco` and the like, when all fragments are joined, because
//!    `deoxy` and others take centres away.

mod anomers;
mod carbonyls;
pub(crate) mod linkages;
mod parts;
pub(crate) mod prefixes;
mod ring_closure;
pub(crate) mod series;
pub(crate) mod stems;
#[cfg(test)]
mod tests;
