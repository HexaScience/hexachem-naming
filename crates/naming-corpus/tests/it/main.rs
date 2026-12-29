//! Tests of the corpus and of the comparison, built as one program.
//!
//! Each file of this folder is a module: add a `mod` line below for a new one.

#![allow(
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used,
    reason = "a test stops at the first surprise"
)]

mod chalcogen_acids;
mod comparison;
mod corpus;
mod forbidden_calls;
mod hostile;
mod hydrogens;
mod misread_names;
mod open_structures;
mod salt_or_ester;
mod salts;
mod unclear_names;
mod written_hydrogens;
