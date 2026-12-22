//! What the name can still say about the configurations of a structure.

use std::collections::BTreeSet;

use super::settle::settle;
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::symmetry::ranking::{Ranking, Unranked};
use crate::fragment::symmetry::surroundings::Surroundings;
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::reading::Refusal;

/// The centres and double bonds of a structure, and those that no term was used for yet.
///
/// The atoms and bonds have to be final: the double bonds are placed and every fragment is
/// joined. The fragments must not be merged yet, because a term looks for its atom in the
/// fragment of a group. `StereochemistryHandler`
#[derive(Debug)]
pub(crate) struct Survey {
    pub(super) surroundings: Surroundings,
    /// Every atom that can have a configuration.
    pub(super) centres: BTreeSet<AtomId>,
    /// Every double bond that can have one, without those of small rings.
    pub(super) double_bonds: BTreeSet<BondId>,
    /// `notExplicitlyDefinedStereoCentreMap`
    pub(super) open_centres: BTreeSet<AtomId>,
    /// `notExplicitlyDefinedStereoBondMap`
    pub(super) open_double_bonds: BTreeSet<BondId>,
    /// The pairs of ring atoms that `cis` or `trans` was used for, the older atom first.
    pub(super) related: BTreeSet<[AtomId; 2]>,
    /// What had a configuration from the tables.
    from_tables: (Vec<AtomId>, Vec<BondId>),
}

impl Survey {
    /// Looks at everything in the workshop. The configurations of the tables are brought up to
    /// date first.
    pub(crate) fn new(shop: &mut Workshop, budget: &mut Budget) -> Result<Self, Refusal> {
        let fragments: Vec<_> = shop.fragments().collect();
        for fragment in &fragments {
            shop.find_ring_atoms(*fragment, budget)?;
        }
        let atoms: Vec<_> = fragments
            .iter()
            .flat_map(|fragment| shop.fragment(*fragment).atoms())
            .copied()
            .collect();
        let surroundings = Surroundings::new(shop, atoms.iter().copied(), budget)?;
        settle(shop, &surroundings, &atoms, budget)?;
        let centres = surroundings.centres(budget)?.into_iter();
        let centres: BTreeSet<_> = centres.map(|centre| centre.atom).collect();
        let bonds = atoms.iter().flat_map(|atom| shop.atom(*atom).bonds());
        let bonds: BTreeSet<_> = bonds.copied().collect();
        let mut double_bonds = BTreeSet::new();
        for bond in &bonds {
            let ends = shop.bond(*bond).ends();
            if surroundings.has_sides(shop, *bond)
                && !surroundings.picture().in_small_ring(ends, budget)?
            {
                double_bonds.insert(*bond);
            }
        }
        let configured = |atom: &AtomId| shop.atom(*atom).configuration.is_some();
        let sided = |bond: &BondId| shop.bond(*bond).configuration.is_some();
        let from_tables = (
            atoms.iter().copied().filter(configured).collect(),
            bonds.iter().copied().filter(sided).collect(),
        );
        Ok(Self {
            surroundings,
            open_centres: centres.clone(),
            open_double_bonds: double_bonds.clone(),
            centres,
            double_bonds,
            related: BTreeSet::new(),
            from_tables,
        })
    }

    /// Takes away the configurations of the tables where nothing can have one any more, as in
    /// `3-methylcrotonic acid`. It comes after the terms of the name.
    /// `StereochemistryHandler.removeRedundantStereoCentres`
    pub(crate) fn remove_redundant(&self, shop: &mut Workshop) {
        let (atoms, bonds) = &self.from_tables;
        for atom in atoms.iter().filter(|atom| !self.centres.contains(*atom)) {
            shop.atom_mut(*atom).configuration = None;
        }
        let gone = |bond: &&BondId| !self.double_bonds.contains(*bond);
        for bond in bonds.iter().filter(gone) {
            shop.bond_mut(*bond).configuration = None;
        }
    }

    /// The neighbours of an atom by the CIP rules, the highest first. Refused when rules 1 and 2
    /// do not order them.
    pub(super) fn sorted(
        &self,
        shop: &Workshop,
        atom: AtomId,
        leave_out: Option<AtomId>,
        budget: &mut Budget,
    ) -> Result<Vec<Place>, Refusal> {
        match self.surroundings.rank(atom, leave_out, budget)? {
            Ranking::Sorted(places) => Ok(places),
            Ranking::Open(reason) => Err(no_order(shop, atom, reason)),
        }
    }
}

/// The refusal for neighbours without an order.
pub(super) fn no_order(shop: &Workshop, atom: AtomId, reason: Unranked) -> Refusal {
    let reason = match reason {
        Unranked::LaterRules => "needs one of the CIP rules 3 to 5",
        Unranked::Drawing => {
            "changes with the double bonds that an aromatic ring is drawn with, and the CIP rules \
             take their mean"
        }
        Unranked::MassNumber => "compares an isotope with an element of about the same mass",
    };
    let atom = describe(shop, atom);
    Refusal::NotCovered(format!("the order of the neighbours of {atom} {reason}"))
}

/// An atom in a message: `C at 2`, or `C` without a label.
pub(super) fn describe(shop: &Workshop, atom: AtomId) -> String {
    let data = shop.atom(atom);
    let symbol = data.element.known().map_or("an atom", Element::symbol);
    match data.locants().first() {
        Some(locant) => format!("{symbol} at {locant}"),
        None => symbol.to_owned(),
    }
}

/// Whether an atom belongs to a fragment.
pub(super) fn is_inside(shop: &Workshop, fragment: FragmentId, atom: AtomId) -> bool {
    shop.atom(atom).fragment() == fragment
}

pub(super) fn is_hydrogen(shop: &Workshop, place: Place) -> bool {
    match place {
        Place::Atom(atom) => shop.atom(atom).element == Element::HYDROGEN,
        Place::Hydrogen | Place::DeoxyHydrogen => true,
        Place::LonePair => false,
    }
}
