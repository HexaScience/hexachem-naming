//! Builds and numbers rings: fused, bridged, spiro, chains of rings and phanes.
//!
//! Everything here works on fragments that are already drawn. Which parts of the name belong to
//! which step is for `components` to say.

pub(crate) mod assemblies;
pub(crate) mod bridges;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the skeleton of a phane needs it")
)]
pub(crate) mod chains;
pub(crate) mod fusion;
pub(crate) mod hantzsch_widman;
pub(crate) mod hydrocarbons;
pub(crate) mod numbering;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "components/pending.rs refuses phanes for now")
)]
pub(crate) mod phanes;
pub(crate) mod positions;
#[cfg(test)]
mod samples;
pub(crate) mod spiro;
