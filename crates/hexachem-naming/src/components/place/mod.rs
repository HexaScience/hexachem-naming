//! Gives groups their atoms, and says what positions, multipliers and brackets are about.

pub(super) mod additions;
pub(super) mod alkyls;
pub(super) mod amino_acids;
pub(super) mod brackets;
pub(super) mod conjunctive;
pub(super) mod direct;
mod esters;
pub(super) mod greek;
pub(super) mod groups;
pub(super) mod handed;
pub(super) mod implied;
mod implied_start;
pub(super) mod indirect;
pub(super) mod irregular;
#[cfg(test)]
mod java_cases;
pub(super) mod meaning;
pub(super) mod moved_prefixes;
pub(super) mod multipliers;
pub(super) mod omitted_spaces;
pub(super) mod open_ends;
pub(super) mod outer_positions;
mod pair;
pub(super) mod parts;
pub(super) mod phenones;
mod porphyrin;
pub(super) mod reach;
pub(super) mod rings;
pub(super) mod silanes;
pub(super) mod special_uses;
pub(super) mod suffix_atoms;
#[cfg(test)]
mod tests;
pub(super) mod word_level;
