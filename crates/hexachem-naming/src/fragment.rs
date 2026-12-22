//! Fragments that are still being built and joined.
//!
//! All atoms live in one [`Workshop`] and are named by number, so moving an atom to another
//! fragment changes one field. Numbers are never used twice. The order in which atoms, bonds and
//! open ends are added is part of the result: the rules take "the first atom that can bind".

use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};

/// An atom of the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct AtomId(u32);

/// A fragment of the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct FragmentId(u32);

/// Every atom, bond and fragment of one interpretation.
#[derive(Debug, Default)]
pub(crate) struct Workshop {
    atoms: Vec<WorkAtom>,
    bonds: Vec<WorkBond>,
    fragments: Vec<Fragment>,
}

/// An atom whose bonds are not final.
#[derive(Debug)]
pub(crate) struct WorkAtom {
    pub(crate) element: Element,
    pub(crate) fragment: FragmentId,
    pub(crate) charge: i8,
    pub(crate) isotope: Option<u16>,
    /// The labels of the position. An atom may have several.
    pub(crate) locants: Vec<Locant>,
    /// Whether the atom still has to take part in one double bond of a conjugated system. The
    /// double bonds are placed at the end, when it is known which atoms lost theirs.
    pub(crate) conjugation: Conjugation,
    pub(crate) valence: Valence,
}

/// Whether an atom waits for a double bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Conjugation {
    /// No double bond is due.
    None,
    /// One double bond to a neighbour in the same state is due.
    Pending,
}

/// What a name says about the valence of an atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Valence {
    /// The usual one of the element.
    Usual,
    /// At least this one, from the table of groups.
    AtLeast(u8),
    /// Exactly this one, from the lambda convention.
    Exactly(u8),
}

/// A bond of the workshop.
#[derive(Debug, Clone, Copy)]
pub(crate) struct WorkBond {
    pub(crate) ends: [AtomId; 2],
    pub(crate) order: BondOrder,
}

/// A set of atoms that comes from one part of the name.
#[derive(Debug, Default)]
pub(crate) struct Fragment {
    pub(crate) atoms: Vec<AtomId>,
    /// Where the fragment binds to others, in the order in which the ends are used.
    pub(crate) open_ends: Vec<OpenEnd>,
    /// The acid oxygens and the like, which an ester or a salt changes.
    pub(crate) acid_sites: Vec<AtomId>,
    /// The atom that receives a substituent when the name gives no position.
    pub(crate) entry: Option<AtomId>,
}

/// A place where a bond to another fragment is due.
#[derive(Debug, Clone)]
pub(crate) struct OpenEnd {
    pub(crate) atom: AtomId,
    pub(crate) order: BondOrder,
    pub(crate) origin: EndOrigin,
}

/// How sure the place of an open end is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EndOrigin {
    /// The name gives the position, as in `propan-2-yl`.
    Named,
    /// The usual position was taken, as in `propyl`. A later rule may move it.
    Assumed,
}
