//! Salts whose parts stand between semicolons, as `PubChem` writes them: `disodium;sulfate`.
//!
//! Each part is a molecule already. Decision 0007 has the rules: the parts are put side by side as
//! the name gives them. No part is added or multiplied, no proton moves and no bond is made. A
//! metal without a charge in the name is the only thing that changes, as `sodium` does.
//!
//! A name with spaces comes here for its doubts only: an ester may be a salt, and compounds side by
//! side may be bound to each other.

mod counted;
mod metals;
mod open_compounds;
mod piece;
mod rule;
mod salt;
mod split;

pub(crate) use counted::counted;
pub(crate) use open_compounds::doubt_compounds;
pub(crate) use salt::{Meaning, Salt};
pub(crate) use split::split;
