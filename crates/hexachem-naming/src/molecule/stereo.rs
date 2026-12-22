//! Configurations, written with the atoms around them and not with R, S, E or Z.

use super::graph::AtomIndex;

/// What stands at one of the four places around a stereocentre.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Neighbour {
    /// An atom of the molecule.
    Atom(AtomIndex),
    /// A hydrogen that is only counted in [`super::Atom::hydrogens`], or a lone pair.
    Implicit,
}

/// How the last three neighbours of a centre follow each other, seen from the first one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Turn {
    /// They turn like the hands of a clock.
    Clockwise,
    /// They turn the other way.
    Anticlockwise,
}

/// What the name says about the configuration of a centre compared with the others.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StereoGroup {
    /// The configuration is the one that is written.
    Absolute,
    /// The compound holds equal parts of this group and of its mirror image. The number tells the
    /// groups of one molecule apart.
    Racemic(u16),
    /// The centres of this group are known relative to each other only.
    Relative(u16),
}

/// The configuration of a tetrahedral centre.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Centre {
    /// The atom in the middle.
    pub atom: AtomIndex,
    /// What stands around it.
    pub neighbours: [Neighbour; 4],
    /// The turn of the last three neighbours seen from the first.
    pub turn: Turn,
    /// What the turn is worth.
    pub group: StereoGroup,
}

/// Where two neighbours of a double bond stand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// On the same side of the bond.
    Same,
    /// On opposite sides of the bond.
    Opposite,
}

/// The configuration of a double bond `a=b`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DoubleBond {
    /// A neighbour of `a`, then `a`, then `b`, then a neighbour of `b`.
    pub path: [AtomIndex; 4],
    /// Where the first and the last atom of `path` stand.
    pub side: Side,
}
