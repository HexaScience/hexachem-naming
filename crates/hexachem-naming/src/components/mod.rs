//! Turns the parts of a tree into fragments.
//!
//! [`steps`] says what happens to a word, in order. The steps of this package are in [`place`]:
//! which atoms a group has, which part each position is about, and where a bracket is missing.
//! Which groups make one ring system is found in [`ring_systems`].
//! [`pending`] holds the calls to the steps that other modules do.

mod clean;
mod pending;
mod place;
mod ring_systems;
#[cfg(test)]
mod samples;
mod steps;

pub(crate) use steps::resolve;
