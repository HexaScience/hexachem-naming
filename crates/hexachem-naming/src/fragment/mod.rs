//! Fragments that are still being built and joined.
//!
//! All atoms live in one [`Workshop`] and are named by number, so moving an atom to another
//! fragment changes one field. Numbers are never used twice. The order in which atoms, bonds and
//! open ends are added is part of the result: the rules take "the first atom that can bind".

pub(crate) mod ambiguity;
pub(crate) mod atoms;
pub(crate) mod characteristic;
pub(crate) mod copy;
mod double_bonds;
mod element_labels;
pub(crate) mod elements;
pub(crate) mod fragments;
mod lookup;
mod merge;
mod odd_rings;
mod pairing;
mod paths;
pub(crate) mod replace;
pub(crate) mod rings;
#[cfg(test)]
mod samples;
pub(crate) mod substitution;
pub(crate) mod symmetry;
pub(crate) mod turns;
mod unsaturation;
pub(crate) mod valence;
pub(crate) mod valence_table;
pub(crate) mod workshop;
