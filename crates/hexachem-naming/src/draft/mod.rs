//! One reading of a name while its structure is being built: how far its parts reach, which atoms
//! their open ends mean, and what a part changes on its own group. Which atoms can bind, and
//! whether that is clear, is in `fragment`.
//! `rings` and `components` ask them before `assembly` does.

mod acid_sites;
pub(crate) mod bridge;
mod hydrogens;
pub(crate) mod isotopes;
pub(crate) mod open_compounds;
pub(crate) mod open_ends;
mod ownership;
pub(crate) mod scope;
mod subtraction;
pub(crate) mod titles;
pub(crate) mod unsaturation;

pub(crate) use ownership::{Draft, Sites};
