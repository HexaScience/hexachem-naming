//! Applies suffixes such as `-ol` and `-oic acid`, from the rules in `resources/suffixRules.xml`.
//!
//! It happens in two parts, because prefixes such as `thio` change the atoms of a suffix before
//! they are joined to the group:
//!
//! 1. [`sites`] chooses the atoms of the suffixes of a trivial name, [`make`] gives each suffix
//!    its fragment, and `replacement` changes these fragments.
//! 2. When the rings are numbered and the positions are known, [`attach`] joins the fragments to
//!    the group and makes the open ends and the charges.

mod acids;
pub(crate) mod attach;
pub(crate) mod capacity;
mod charge;
mod closing;
mod isotopes;
pub(crate) mod make;
pub(crate) mod parts;
#[cfg(test)]
pub(crate) mod samples;
pub(crate) mod sites;
#[cfg(test)]
mod tests;
