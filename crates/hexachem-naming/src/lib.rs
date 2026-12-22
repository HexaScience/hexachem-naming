//! Reads an English chemical name, such as `2-methylpropane`, and gives its structure.
//!
//! The rules come from OPSIN, the name reader written in Java by Daniel Lowe and others (see
//! `NOTICE`). This crate is written again in Rust from that source.
//!
//! **State: skeleton.** The types and the order of the stages are here, and every name is refused
//! with [`Refusal::NotBuilt`]. `docs/PLAN.md` says what comes next.
//!
//! A wrong structure is worse than a refusal, so a [`Reading`] has three outcomes and the caller
//! has to look at them:
//!
//! ```
//! use hexachem_naming::{NameReader, Options, Reading};
//!
//! let reader = NameReader::new()?;
//! match reader.read("2-methylpropane", &Options::default()) {
//!     Reading::Certain(molecule) => println!("{} atoms", molecule.atoms().len()),
//!     Reading::Doubtful { doubts, .. } => println!("not sure: {doubts:?}"),
//!     Reading::Refused(reason) => println!("refused: {reason}"),
//! }
//! # Ok::<(), hexachem_naming::LoadError>(())
//! ```
//!
//! The library reads no file, opens no connection, starts no thread and looks at no clock.

// The order of these modules is the order in which they may use each other. `make arch` checks it
// against MODULES in scripts/structure/layers.py.
mod molecule;
mod reading;

mod options;

mod budget;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the packages of docs/PLAN.md use it")
)]
mod draft;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod fragment;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod locant;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod tree;

#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod grammar;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod vocabulary;

mod text;
mod tokens;
mod words;

mod components;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod notation;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the packages of docs/PLAN.md use it")
)]
mod replacement;
#[expect(dead_code, reason = "the packages of docs/PLAN.md use it")]
mod rings;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the packages of docs/PLAN.md use it")
)]
mod suffixes;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the packages of docs/PLAN.md use it")
)]
mod sugars;

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "the packages of docs/PLAN.md use it")
)]
mod assembly;
mod stereo;

mod reader;

pub use molecule::{
    Atom, AtomIndex, Bond, BondOrder, Centre, DoubleBond, Element, FreeValence, InvalidMolecule,
    Molecule, Neighbour, Parts, Side, StereoGroup, Turn,
};
pub use options::{Limits, Options, Radicals};
pub use reader::NameReader;
pub use reading::{Doubt, Limit, LoadError, Reading, Refusal, Stage};
