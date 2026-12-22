//! The parts of a name and how they are nested.
//!
//! The nodes live in one list and are named by number. The stages move, copy and remove nodes, and
//! the order of the children is the order in the name. What a part means is a [`Part`], never a
//! text to compare: the vocabulary turns the tables into these types once.

pub(crate) mod arena;
pub(crate) mod functions;
pub(crate) mod groups;
pub(crate) mod isotopes;
pub(crate) mod part;
pub(crate) mod suffix_names;
pub(crate) mod suffixes;
pub(crate) mod table_enum;
#[cfg(test)]
mod table_values;
pub(crate) mod terms;
mod walk;
pub(crate) mod word_rules;
