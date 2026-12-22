//! Reads an English chemical name, such as `2-methylpropane`, and gives its structure.
//!
//! The rules come from OPSIN, the name reader written in Java by Daniel Lowe and others (see
//! `NOTICE`). This crate is written again in Rust from that source.
//!
//! **State: in development.** Every stage is written, and the interface can still change before
//! version 1.0. `docs/PLAN.md` says what is left out.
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
//! # Salts
//!
//! A semicolon without a space behind it separates the parts of a salt, as `PubChem` writes them.
//! The parts are taken as written: an amine beside `hydrochloride` stays neutral.
//!
//! ```
//! use hexachem_naming::{Doubt, NameReader, Options, Reading, Refusal};
//!
//! let reader = NameReader::new()?;
//! let read = |name| reader.read(name, &Options::default());
//! assert!(matches!(read("disodium;sulfate"), Reading::Certain(_)));
//! assert!(matches!(read("methanamine;hydrochloride"), Reading::Certain(_)));
//! assert_eq!(read("ethane;toluene"), Reading::Refused(Refusal::Mixture));
//! let Reading::Doubtful { doubts, .. } = read("calcium;chloride") else {
//!     panic!("one chloride is missing");
//! };
//! assert_eq!(doubts, [Doubt::ChargeLeft(1)]);
//! # Ok::<(), hexachem_naming::LoadError>(())
//! ```
//!
//! # Use it in a program
//!
//! - Make one [`NameReader`] and keep it, for example in a [`std::sync::LazyLock`]. Loading the
//!   tables takes about a tenth of a second, a name far less than a hundredth. Several threads can
//!   use the same reader.
//! - Show the doubts of [`Reading::Doubtful`] before anybody uses its structure, or refuse it.
//! - A text from outside needs no other protection: [`Limits`] ends the reading of a hostile one,
//!   and a stack of 1 MiB is enough. The reason of a refusal can repeat the text, so shorten it
//!   before you show it.
//! - [`Molecule::to_smiles`] gives the structure to a program that reads SMILES. It is an error
//!   when SMILES cannot say everything, for example that a centre is racemic.
//!
//! The library reads no file, opens no connection, starts no thread and looks at no clock.

// The order of these modules is the order in which they may use each other. `make arch` checks it
// against MODULES in scripts/structure/layers.py.
mod molecule;
mod reading;

mod options;

mod budget;
mod draft;
mod fragment;
mod locant;
mod tree;

mod grammar;
mod vocabulary;

mod text;
mod tokens;
mod words;

mod components;
mod notation;
mod replacement;
mod rings;
mod suffixes;
mod sugars;

mod assembly;
mod stereo;

mod salts;

mod reader;

pub use molecule::{
    Atom, AtomIndex, Bond, BondOrder, Centre, DoubleBond, Element, FreeValence, InvalidMolecule,
    Molecule, Neighbour, NotInSmiles, Parts, Side, StereoGroup, Turn,
};
pub use options::{Limits, Options, Radicals};
pub use reader::NameReader;
pub use reading::{Doubt, Limit, LoadError, Reading, Refusal};
