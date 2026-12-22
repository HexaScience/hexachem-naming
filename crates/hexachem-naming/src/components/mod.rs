//! Turns the parts of a tree into fragments.
//!
//! [`steps`] says what happens to a word, in order. The steps of this package are in [`place`]:
//! which atoms a group has, which part each position is about, and where a bracket is missing.
//! Which groups make one ring system is found in [`ring_systems`].

mod clean;
mod place;
mod ring_systems;
#[cfg(test)]
mod samples;
mod steps;

pub(crate) use steps::resolve;
