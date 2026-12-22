//! The numbers of a fused ring system, by the rules FR-5.1 to FR-5.4 of IUPAC.
//!
//! The rings are laid out as hexagons are on paper, and the best orientation of that drawing
//! decides where the numbers start and which way they run:
//!
//! 1. `system`: the rings, all turned the same way, and which ones share a bond.
//! 2. `directions`: to which side of a ring the next ring stands.
//! 3. `tables`: every way to lay the rings out, without the ones that are more distorted.
//! 4. `drawing`: the rings on a grid, and the orientations that FR-5.2 prefers.
//! 5. `periphery`: the walk around the outside.
//! 6. `choice`: the walk that gives the heteroatoms and the fused atoms low numbers.
//!
//! `FusedRingNumberer`

pub(crate) mod choice;
mod directions;
mod drawing;
#[cfg(test)]
mod opsin_cases;
mod periphery;
mod system;
mod tables;
pub(crate) mod unsure;
