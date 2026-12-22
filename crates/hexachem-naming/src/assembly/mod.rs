//! Joins the fragments of a tree, following its word rules, and makes the finished molecule.

mod acetal;
mod acid_sites;
mod additive;
mod alcohol_ester;
mod anhydride;
mod bonds;
mod carbonyl;
mod charges;
mod double_bonds;
mod ester;
#[cfg(test)]
mod feature_cases;
mod functional;
mod glycol;
mod halides;
mod join;
mod multiplicative;
mod multiply;
pub(crate) mod output;
mod oxide;
mod parts;
mod peptide;
mod results;
#[cfg(test)]
pub(crate) mod samples;
mod special;
mod stoichiometry;
mod substitution;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod word_rule_cases;
mod words;

pub(crate) use join::join;
