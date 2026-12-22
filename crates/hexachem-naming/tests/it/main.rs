//! Tests of the library through its public functions, built as one program.
//!
//! Each file of this folder is a module: add a `mod` line below for a new one.

#![allow(
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used,
    reason = "a test stops at the first surprise"
)]

mod molecule;
mod refusals;
mod salts;
mod simple_names;
mod smiles;
