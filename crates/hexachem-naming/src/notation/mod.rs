//! Reads the SMILES texts of the tables. It is not a reader for any SMILES.
//!
//! The texts have additions of OPSIN:
//!
//! - `[P|5]` gives the valence, as the lambda convention does.
//! - `[SeH?]` has the hydrogens that the usual valence asks for, as `O` without brackets.
//! - `[*]` is a place for the atom of another fragment.
//! - `[si]`, `[sb]` and `[te]` can be conjugated.
//! - `-`, `=` or `#` at the start is an open end on the first atom, and at the end one on the last
//!   atom outside of branches.

mod apply;
mod atom_text;
mod centres;
mod double_bonds;
pub(crate) mod draw;
mod heteroatoms;
mod hydrogens;
pub(crate) mod labels;
#[cfg(test)]
mod opsin_cases;
mod symbols;
#[cfg(test)]
mod table_cases;
