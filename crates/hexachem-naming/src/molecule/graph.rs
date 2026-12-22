//! Atoms, bonds and the molecule that holds them.

use thiserror::Error;

use super::element::Element;
use super::stereo::{Centre, DoubleBond, Neighbour, StereoGroup};

/// The place of an atom in [`Molecule::atoms`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomIndex(pub usize);

/// An atom and everything that belongs to it alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Atom {
    /// The element.
    pub element: Element,
    /// The charge.
    pub charge: i8,
    /// The mass number, when the name gives one.
    pub isotope: Option<u16>,
    /// The hydrogens that are not atoms of the molecule. Only a hydrogen that the name treats on
    /// its own, such as deuterium, is an atom.
    pub hydrogens: u8,
}

/// How many pairs of electrons a bond shares.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BondOrder {
    /// One pair.
    Single,
    /// Two pairs.
    Double,
    /// Three pairs.
    Triple,
}

/// A bond between two atoms. Aromatic rings have alternating single and double bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Bond {
    /// The two atoms.
    pub ends: [AtomIndex; 2],
    /// The order.
    pub order: BondOrder,
}

/// A bond of an atom that leads nowhere, because the name describes a part of a molecule.
///
/// `ethyl` has one of order [`BondOrder::Single`], and `ethylidene` one of order
/// [`BondOrder::Double`]. The atom does not count them as hydrogens.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FreeValence {
    /// The atom.
    pub atom: AtomIndex,
    /// The order of the missing bond.
    pub order: BondOrder,
}

/// What a [`Molecule`] is made of.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Parts {
    /// The atoms.
    pub atoms: Vec<Atom>,
    /// The bonds, each one once.
    pub bonds: Vec<Bond>,
    /// The centres whose configuration is known.
    pub centres: Vec<Centre>,
    /// The double bonds whose configuration is known.
    pub double_bonds: Vec<DoubleBond>,
    /// The free valences, in the order in which the name gives them. A molecule has none.
    pub free_valences: Vec<FreeValence>,
}

/// Why [`Parts`] do not make a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum InvalidMolecule {
    /// A bond, a configuration or a free valence names an atom that is not there.
    #[error("the molecule has no atom {}", .0.0)]
    NoSuchAtom(AtomIndex),
    /// A bond has the same atom at both ends.
    #[error("a bond joins atom {} to itself", .0.0)]
    BondToItself(AtomIndex),
}

/// A structure whose parts agree with each other.
///
/// It may hold several separate compounds, as a salt does.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Molecule {
    parts: Parts,
}

impl Molecule {
    /// Checks the parts and puts them together.
    ///
    /// # Errors
    ///
    /// When a bond, a configuration or a free valence names an atom that is not there, or a bond
    /// joins an atom to itself. The valence is not checked here.
    pub fn new(parts: Parts) -> Result<Self, InvalidMolecule> {
        let ends = parts.bonds.iter().flat_map(|bond| bond.ends);
        let paths = parts.double_bonds.iter().flat_map(|bond| bond.path);
        let around = parts.centres.iter().flat_map(|centre| {
            let neighbours = centre
                .neighbours
                .into_iter()
                .filter_map(|place| match place {
                    Neighbour::Atom(atom) => Some(atom),
                    Neighbour::Implicit => None,
                });
            neighbours.chain([centre.atom])
        });
        let open = parts.free_valences.iter().map(|free| free.atom);
        if let Some(gone) = ends
            .chain(paths)
            .chain(around)
            .chain(open)
            .find(|atom| atom.0 >= parts.atoms.len())
        {
            return Err(InvalidMolecule::NoSuchAtom(gone));
        }
        if let Some(bond) = parts.bonds.iter().find(|bond| bond.ends[0] == bond.ends[1]) {
            return Err(InvalidMolecule::BondToItself(bond.ends[0]));
        }
        Ok(Self { parts })
    }

    /// The atoms, whose data may change. The bonds and the number of atoms stay.
    pub(crate) fn atoms_mut(&mut self) -> &mut [Atom] {
        &mut self.parts.atoms
    }

    /// Puts another molecule behind this one, without a bond between them.
    pub(crate) fn add(&mut self, other: Self) {
        let shift = self.parts.atoms.len();
        let atom = |AtomIndex(place)| AtomIndex(place + shift);
        let numbers = self.parts.centres.iter().map(|centre| match centre.group {
            StereoGroup::Absolute => 0,
            StereoGroup::Racemic(number) | StereoGroup::Relative(number) => number + 1,
        });
        let groups = numbers.max().unwrap_or_default();
        let group = |group| match group {
            StereoGroup::Absolute => StereoGroup::Absolute,
            StereoGroup::Racemic(number) => StereoGroup::Racemic(number + groups),
            StereoGroup::Relative(number) => StereoGroup::Relative(number + groups),
        };
        let parts = other.parts;
        self.parts.atoms.extend(parts.atoms);
        self.parts.bonds.extend(parts.bonds.iter().map(|bond| Bond {
            ends: bond.ends.map(atom),
            order: bond.order,
        }));
        let centres = parts.centres.iter().map(|centre| Centre {
            atom: atom(centre.atom),
            neighbours: centre.neighbours.map(|place| match place {
                Neighbour::Atom(neighbour) => Neighbour::Atom(atom(neighbour)),
                Neighbour::Implicit => Neighbour::Implicit,
            }),
            turn: centre.turn,
            group: group(centre.group),
        });
        self.parts.centres.extend(centres);
        let double_bonds = parts.double_bonds.iter().map(|bond| DoubleBond {
            path: bond.path.map(atom),
            side: bond.side,
        });
        self.parts.double_bonds.extend(double_bonds);
        let free = parts.free_valences.iter().map(|free| FreeValence {
            atom: atom(free.atom),
            order: free.order,
        });
        self.parts.free_valences.extend(free);
    }

    /// The atoms, in the order in which the name builds them.
    #[must_use]
    pub fn atoms(&self) -> &[Atom] {
        &self.parts.atoms
    }

    /// The bonds.
    #[must_use]
    pub fn bonds(&self) -> &[Bond] {
        &self.parts.bonds
    }

    /// The centres whose configuration is known.
    #[must_use]
    pub fn centres(&self) -> &[Centre] {
        &self.parts.centres
    }

    /// The double bonds whose configuration is known.
    #[must_use]
    pub fn double_bonds(&self) -> &[DoubleBond] {
        &self.parts.double_bonds
    }

    /// The free valences, in the order in which the name gives them. They are there only with
    /// [`crate::Radicals::Accept`].
    #[must_use]
    pub fn free_valences(&self) -> &[FreeValence] {
        &self.parts.free_valences
    }
}
