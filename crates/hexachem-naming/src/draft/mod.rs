//! One reading of a name while its structure is being built, and the questions about it: which
//! atoms a substituent can bind to, whether a choice is clear, and what a part changes on its own
//! group.
//!
//! `rings` and `components` ask them before `assembly` does.

pub(crate) mod bridge;
pub(crate) mod choose;
pub(crate) mod doubt;
mod hydrogens;
pub(crate) mod isotopes;
pub(crate) mod open_ends;
mod ownership;
pub(crate) mod scope;
mod subtraction;
pub(crate) mod terminal;
pub(crate) mod titles;
pub(crate) mod unsaturation;

pub(crate) use ownership::Draft;
