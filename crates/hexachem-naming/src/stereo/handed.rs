//! `D` and `L` for an amino acid that has its centre only now, such as `L-2-phenylglycine`.
//!
//! Package G uses the terms in front of an amino acid or a sugar that has its configuration from
//! the tables. The others stay in the tree until all parts are joined.

use super::survey::{Survey, is_hydrogen};
use crate::fragment::atoms::{AtomId, Configuration, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence::pairs;
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;

/// A centre, and what stands around it: the acid, the side chain, the nitrogen or oxygen, the
/// hydrogen. They turn clockwise in the D series.
#[derive(Debug, Clone, Copy)]
pub(super) struct Handedness {
    pub(super) atom: AtomId,
    pub(super) neighbours: [Place; 4],
}

impl Survey {
    /// The centres of a fragment that no term was used for and that are built like the one of an
    /// amino acid or of glyceraldehyde. OPSIN takes the first one, also when there are several.
    /// `StereochemistryHandler.attemptAssignmentOfDlStereoToFragment`
    pub(super) fn handed_centres(&self, shop: &Workshop, fragment: FragmentId) -> Vec<Handedness> {
        let atoms = shop.fragment(fragment).atoms().iter().copied();
        let open = atoms.filter(|atom| self.open_centres.contains(atom));
        let found = open.filter_map(|atom| {
            let neighbours = self.handed_places(shop, atom)?;
            Some(Handedness { atom, neighbours })
        });
        found.collect()
    }

    fn handed_places(&self, shop: &Workshop, centre: AtomId) -> Option<[Place; 4]> {
        let mut carbons = Vec::new();
        let mut heteroatom = None;
        let mut hydrogen = None;
        let around = self.surroundings.picture().around(centre);
        for place in &around {
            if is_hydrogen(shop, *place) {
                hydrogen = Some(*place);
            } else if let Place::Atom(atom) = *place {
                let element = shop.atom(atom).element;
                if element == Element::CARBON {
                    carbons.push((oxygen_bonds(shop, atom, centre), atom));
                } else if element == Element::OXYGEN || element == Element::NITROGEN {
                    heteroatom = Some(*place);
                }
            }
        }
        // The acid is the carbon with more bonds to oxygen and the like.
        carbons.sort_unstable_by_key(|(bonds, _)| *bonds);
        let [(fewer, side_chain), (more, acid)] = carbons[..] else {
            return None;
        };
        let is_whole = around.len() == 4 && more > fewer;
        let [acid, side_chain] = [acid, side_chain].map(Place::Atom);
        is_whole.then_some([acid, side_chain, heteroatom?, hydrogen?])
    }

    pub(super) fn set_handed(
        &mut self,
        shop: &mut Workshop,
        atom: AtomId,
        configuration: Configuration,
    ) {
        shop.atom_mut(atom).configuration = Some(configuration);
        self.open_centres.remove(&atom);
    }
}

fn oxygen_bonds(shop: &Workshop, carbon: AtomId, centre: AtomId) -> i32 {
    let bonds = shop
        .atom(carbon)
        .bonds()
        .iter()
        .map(|bond| shop.bond(*bond));
    let to_chalcogens = bonds.filter(|bond| {
        let other = bond.other_end(carbon);
        other != centre && shop.atom(other).element.is_chalcogen()
    });
    to_chalcogens.map(|bond| pairs(bond.order)).sum()
}
