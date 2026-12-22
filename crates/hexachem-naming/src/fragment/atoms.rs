//! An atom and a bond of the workshop.

use super::fragments::FragmentId;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element, Side, StereoGroup, Turn};

/// An atom of the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct AtomId(pub(super) usize);

/// A bond of the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct BondId(pub(super) usize);

/// What an atom is while it is in the workshop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum WorkElement {
    /// A place for the atom of another fragment, written `[*]` in the tables. It has to be
    /// replaced before the end, because a molecule has no such atom.
    Any,
    Known(Element),
}

/// An atom whose bonds are not final.
///
/// The labels, the bonds and the fragment change through the [`super::Workshop`], which keeps the
/// lists of the fragment in step.
#[derive(Debug)]
pub(crate) struct WorkAtom {
    pub(crate) element: WorkElement,
    pub(crate) charge: i8,
    /// The hydrogens that came or went with the charge, as +1 for `-ium` and -1 for `-ide`. Zero
    /// for a charge that changes no hydrogen, as that of a metal.
    pub(crate) protons: i8,
    pub(crate) isotope: Option<u16>,
    /// The oxidation state that the name gives.
    pub(crate) oxidation: Option<u8>,
    /// Whether the atom still has to take part in one double bond of a conjugated system. The
    /// double bonds are placed at the end, when it is known which atoms lost theirs.
    pub(crate) conjugation: Conjugation,
    pub(crate) valence: Valence,
    pub(crate) hydrogens: Hydrogens,
    pub(crate) role: AtomRole,
    /// Whether the atom was in a ring when [`super::Workshop::find_ring_atoms`] last ran.
    pub(crate) in_ring: bool,
    pub(crate) marks: Vec<AtomMark>,
    pub(crate) configuration: Option<Configuration>,
    pub(super) fragment: FragmentId,
    pub(super) locants: Vec<Locant>,
    pub(super) bonds: Vec<BondId>,
    /// The place in `Workshop::alike` of the atoms that this one can be exchanged with.
    pub(super) alike: Option<usize>,
    pub(super) removed: bool,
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

/// Whether an atom fills its valence with hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Hydrogens {
    /// It does, as `C` in a SMILES text.
    Implied,
    /// It has those that are written, as a metal.
    AsWritten,
}

/// The part of the group that an atom was made for. It stays when fragments are merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AtomRole {
    /// The group itself.
    Main,
    /// A suffix. Its atoms are not found by a number, and come last in a sorted ring.
    Suffix,
}

/// What a table or a rule says about an atom, for later rules.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AtomMark {
    /// The carbon of an aldehyde that a suffix made.
    Aldehyde,
    /// The carbon that alpha and beta are about.
    Anomeric,
    /// Phosphorus of phosphonate and the like: its table draws more bonds than are usual.
    HigherValence,
    /// The name puts a hydrogen here, as at 4 and 5 of `4,5-dihydro`.
    HydroAtPosition,
    /// A hydrogen came here for a prefix without positions, as in `tetrahydropyran`.
    HydroSomewhere,
    /// The name writes an indicated hydrogen here, as in `1H-indole`.
    IndicatedInName,
    /// The ring waited for a double bond here before the groups of the name were counted.
    Conjugated,
}

impl AtomMark {
    pub(crate) fn is_about_hydrogens(self) -> bool {
        match self {
            Self::HydroAtPosition
            | Self::HydroSomewhere
            | Self::IndicatedInName
            | Self::Conjugated => true,
            Self::Aldehyde | Self::Anomeric | Self::HigherValence => false,
        }
    }
}

/// The configuration of an atom, with the meaning of [`crate::Centre`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Configuration {
    pub(crate) neighbours: [Place; 4],
    /// The turn of the last three neighbours seen from the first.
    pub(crate) turn: Turn,
    pub(crate) group: StereoGroup,
}

/// What stands at one of the four places of a [`Configuration`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Place {
    Atom(AtomId),
    /// A hydrogen that is not an atom of the workshop.
    Hydrogen,
    /// The hydrogen that took the place of a hydroxy group, as in `2-deoxy`. When the atom has two
    /// new neighbours, this place goes to the one of higher priority.
    DeoxyHydrogen,
    LonePair,
}

/// The configuration of a double bond, with the meaning of [`crate::DoubleBond`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct DoubleBondSides {
    /// A neighbour of the first end, the two ends, a neighbour of the second end.
    pub(crate) path: [AtomId; 4],
    pub(crate) side: Side,
}

/// A bond of the workshop. Its order and its configuration can change, its ends cannot.
#[derive(Debug, Clone, Copy)]
pub(crate) struct WorkBond {
    pub(crate) order: BondOrder,
    pub(crate) configuration: Option<DoubleBondSides>,
    /// Between two rings of a row such as bipyridine. It takes no double bond of the rings.
    pub(crate) joins_rings: bool,
    pub(super) ends: [AtomId; 2],
}

impl WorkElement {
    /// The element, or `None` for a place.
    pub(crate) const fn known(self) -> Option<Element> {
        match self {
            Self::Any => None,
            Self::Known(element) => Some(element),
        }
    }

    /// Oxygen, sulfur, selenium or tellurium.
    pub(crate) fn is_chalcogen(self) -> bool {
        let chalcogens = [
            Element::OXYGEN,
            Element::SULFUR,
            Element::SELENIUM,
            Element::TELLURIUM,
        ];
        chalcogens.iter().any(|element| self == *element)
    }
}

impl From<Element> for WorkElement {
    fn from(element: Element) -> Self {
        Self::Known(element)
    }
}

impl PartialEq<Element> for WorkElement {
    fn eq(&self, other: &Element) -> bool {
        self.known() == Some(*other)
    }
}

impl WorkAtom {
    /// An atom without charge, label or bond. [`super::Workshop::add_atom`] puts it in a fragment.
    pub(crate) fn new(element: impl Into<WorkElement>) -> Self {
        Self {
            element: element.into(),
            charge: 0,
            protons: 0,
            isotope: None,
            oxidation: None,
            conjugation: Conjugation::None,
            valence: Valence::Usual,
            hydrogens: Hydrogens::Implied,
            role: AtomRole::Main,
            in_ring: false,
            marks: Vec::new(),
            configuration: None,
            fragment: FragmentId::NOWHERE,
            locants: Vec::new(),
            bonds: Vec::new(),
            alike: None,
            removed: false,
        }
    }

    /// The fragment that holds the atom. After a merge it is the one that took the atom.
    pub(crate) const fn fragment(&self) -> FragmentId {
        self.fragment
    }

    /// The labels, in the order in which they were given.
    pub(crate) fn locants(&self) -> &[Locant] {
        &self.locants
    }

    /// The bonds, in the order in which they were made.
    pub(crate) fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    pub(crate) fn has(&self, mark: AtomMark) -> bool {
        self.marks.contains(&mark)
    }

    /// Changes the charge together with the hydrogens that bring the change.
    pub(crate) fn add_charge(&mut self, charge: i8, protons: i8) {
        self.charge = self.charge.saturating_add(charge);
        self.protons = self.protons.saturating_add(protons);
    }

    pub(crate) fn neutralise(&mut self) {
        self.charge = 0;
        self.protons = 0;
    }
}

impl WorkBond {
    /// The two atoms, in the order in which the bond was made.
    pub(crate) const fn ends(&self) -> [AtomId; 2] {
        self.ends
    }

    /// The other atom, for one of the two.
    pub(crate) fn other_end(&self, atom: AtomId) -> AtomId {
        let [from, to] = self.ends;
        if from == atom { to } else { from }
    }
}
