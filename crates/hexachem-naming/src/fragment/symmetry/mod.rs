//! Which atoms cannot be told apart, where a configuration is possible, and which neighbour comes
//! first by the CIP rules.
//!
//! These questions are asked while a name is still being built, for a substituent without a
//! position, and again at the end for the configurations. So they stand here and not in `stereo`.

mod branches;
pub(crate) mod centres;
mod digraph;
#[cfg(test)]
pub(crate) mod drawings;
mod environments;
mod kekule;
pub(crate) mod picture;
pub(crate) mod ranking;
#[cfg(test)]
mod ranking_tests;
pub(crate) mod surroundings;
