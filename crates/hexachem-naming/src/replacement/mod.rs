//! Replaces oxygen in acids and other groups, as `thio` and `amide` ask for.
//!
//! The name can say it in three places: in a word behind the acid, as in `phosphoric acid
//! triamide` ([`words`]), in a prefix, as in `thioacetic acid` ([`prefixes`]), and inside the
//! suffix, as in `ethanethioic acid` ([`preparation`]). The words come first and the suffixes
//! next, so that a prefix finds the oxygens that are left.

mod exchange;
mod infixes;
mod on_acids;
mod oxygens;
pub(crate) mod prefixes;
pub(crate) mod preparation;
#[cfg(test)]
mod tests;
pub(crate) mod words;
