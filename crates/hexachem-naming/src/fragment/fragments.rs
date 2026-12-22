//! A fragment and its open ends.

use std::collections::HashMap;

use super::atoms::{AtomId, BondId};
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::tree::groups::{GroupKind, GroupSubkind};

/// A fragment of the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct FragmentId(pub(super) usize);

impl FragmentId {
    /// The fragment of an atom that was not added yet. No list is that long.
    pub(super) const NOWHERE: Self = Self(usize::MAX);
}

/// A set of atoms that comes from one part of the name.
#[derive(Debug, Clone)]
pub(crate) struct Fragment {
    /// The group that gave the fragment. The tree may change its group later without this one.
    pub(crate) kind: FragmentKind,
    /// Where the fragment binds to others, in the order in which the ends are used.
    ///
    /// Removing or replacing an atom does not touch this list, because a rule may want to move the
    /// end to another atom. An end that is left on a removed atom cannot be joined.
    pub(crate) open_ends: Vec<OpenEnd>,
    /// The acid oxygens and the like, which an ester or a salt changes. As for the open ends,
    /// removing an atom does not touch it.
    pub(crate) acid_sites: Vec<AtomId>,
    /// The atom that receives a substituent when the name gives no position.
    pub(crate) entry: Option<AtomId>,
    /// The atoms that a name such as `1H-indole` gives a hydrogen.
    pub(crate) indicated_hydrogens: Vec<AtomId>,
    /// The highest common oxidation state of the element, for a group such as `iron`.
    pub(crate) usual_oxidation: Option<u8>,
    pub(super) atoms: Vec<AtomId>,
    /// The bonds between two atoms of the fragment.
    pub(super) bonds: Vec<BondId>,
    /// The bonds to other fragments.
    pub(super) links: Vec<BondId>,
    /// The atom of each label. Nobody walks through it, because it has no order.
    pub(super) positions: HashMap<Locant, AtomId>,
    pub(super) removed: bool,
}

/// What a fragment was made for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FragmentKind {
    /// Something without a group of its own, such as the oxygen of an ether.
    Other,
    /// A suffix. The [`super::AtomRole`] of its atoms is `Suffix`.
    Suffix,
    /// A group of the tree.
    Group(GroupKind, GroupSubkind),
}

/// A place where a bond to another fragment is due.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OpenEnd {
    pub(crate) atom: AtomId,
    pub(crate) order: BondOrder,
    pub(crate) origin: EndOrigin,
    /// The position that the name gives for the end, when it is not on the atom.
    pub(crate) locant: Option<Locant>,
}

/// How sure the place of an open end is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EndOrigin {
    /// The place is known, as in `propan-2-yl`. The end counts as a bond of its atom.
    Named,
    /// The usual position was taken, as in `propyl`. A later rule may move it, so it does not
    /// count as a bond yet.
    Assumed,
}

impl OpenEnd {
    pub(crate) const fn new(atom: AtomId, order: BondOrder, origin: EndOrigin) -> Self {
        Self {
            atom,
            order,
            origin,
            locant: None,
        }
    }
}

impl Fragment {
    pub(super) fn new(kind: FragmentKind) -> Self {
        Self {
            kind,
            open_ends: Vec::new(),
            acid_sites: Vec::new(),
            entry: None,
            indicated_hydrogens: Vec::new(),
            usual_oxidation: None,
            atoms: Vec::new(),
            bonds: Vec::new(),
            links: Vec::new(),
            positions: HashMap::new(),
            removed: false,
        }
    }

    /// The atoms. Their order decides which atom a rule takes first.
    pub(crate) fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    pub(crate) fn first_atom(&self) -> Option<AtomId> {
        self.atoms.first().copied()
    }

    /// The atom that receives a substituent: [`Fragment::entry`], or else the first one.
    pub(crate) fn entry_or_first(&self) -> Option<AtomId> {
        self.entry.or_else(|| self.first_atom())
    }

    /// The bonds between two atoms of the fragment, in the order in which they came in.
    pub(crate) fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// The bonds to other fragments, in the order in which they were made.
    pub(crate) fn links(&self) -> &[BondId] {
        &self.links
    }
}
