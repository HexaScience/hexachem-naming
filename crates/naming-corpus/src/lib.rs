//! Compares the structures that `hexachem-naming` gives with those of OPSIN's own tests.
//!
//! Two structures are equal when the IUPAC InChI library writes the same text for both, as in
//! OPSIN's tests. InChI does not tell two tautomers apart, so an equal text does not prove that a
//! mobile hydrogen is in the right place.
//!
//! Run it with `make corpus`.

pub mod fixtures;
pub mod hostile;
pub mod identifier;
pub mod measure;
pub mod report;
