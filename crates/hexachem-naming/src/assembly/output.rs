//! The finished molecule.

use std::collections::BTreeMap;

use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::EndOrigin;
use crate::fragment::workshop::Workshop;
use crate::molecule::{
    Atom, AtomIndex, Bond, Centre, DoubleBond, FreeValence, InvalidMolecule, Molecule, Parts,
};
use crate::options::Radicals;
use crate::reading::Refusal;

/// The place of each atom in the finished molecule: fragment after fragment, the oldest first.
#[derive(Debug)]
pub(crate) struct Numbering {
    order: Vec<AtomId>,
    places: BTreeMap<AtomId, AtomIndex>,
}

/// What `stereo` found, in the numbers of a [`Numbering`].
#[derive(Debug, Default)]
pub(crate) struct Placed {
    pub(crate) centres: Vec<Centre>,
    pub(crate) double_bonds: Vec<DoubleBond>,
}

impl Numbering {
    pub(crate) fn new(shop: &Workshop) -> Self {
        let fragments = shop.fragments();
        let atoms = fragments.flat_map(|fragment| shop.fragment(fragment).atoms());
        let order: Vec<_> = atoms.copied().collect();
        let places = order.iter().enumerate();
        Self {
            places: places
                .map(|(place, atom)| (*atom, AtomIndex(place)))
                .collect(),
            order,
        }
    }

    /// The place of an atom, or `None` for one that was removed.
    pub(crate) fn place(&self, atom: AtomId) -> Option<AtomIndex> {
        self.places.get(&atom).copied()
    }

    fn known(&self, atom: AtomId) -> Result<AtomIndex, Refusal> {
        let place = self.place(atom);
        place.ok_or_else(|| refused("a bond leads to an atom that was removed"))
    }
}

/// Whether bonds lead from the first atom to every other one.
fn is_one_piece(parts: &Parts) -> bool {
    let mut neighbours = vec![Vec::new(); parts.atoms.len()];
    for bond in &parts.bonds {
        let [first, second] = bond.ends;
        for (from, to) in [(first, second), (second, first)] {
            if let Some(list) = neighbours.get_mut(from.0) {
                list.push(to);
            }
        }
    }
    let mut is_seen = vec![false; parts.atoms.len()];
    let mut waiting = vec![AtomIndex(0)];
    while let Some(atom) = waiting.pop() {
        if let (Some(seen @ false), Some(list)) = (is_seen.get_mut(atom.0), neighbours.get(atom.0))
        {
            *seen = true;
            waiting.extend(list);
        }
    }
    !is_seen.contains(&false)
}

/// Makes the molecule of what the workshop holds. The fragments may still be apart.
///
/// Nothing is repaired here. An atom with too many bonds, a double bond without a place and an open
/// end that no radical explains are refused.
pub(crate) fn molecule(
    shop: &Workshop,
    numbering: &Numbering,
    placed: Placed,
    radicals: Radicals,
) -> Result<Molecule, Refusal> {
    let mut parts = Parts {
        centres: placed.centres,
        double_bonds: placed.double_bonds,
        ..Parts::default()
    };
    for fragment in shop.fragments() {
        shop.check_valences(fragment)?;
        for end in &shop.fragment(fragment).open_ends {
            if radicals == Radicals::Refuse {
                return Err(Refusal::Radical);
            }
            if end.origin == EndOrigin::Assumed {
                return Err(refused("an open end has no atom"));
            }
            parts.free_valences.push(FreeValence {
                atom: numbering.known(end.atom)?,
                order: end.order,
            });
        }
    }
    for id in &numbering.order {
        let atom = shop.atom(*id);
        let element = atom.element.known();
        let element = element.ok_or_else(|| refused("an atom has no element"))?;
        if atom.conjugation == Conjugation::Pending {
            return Err(refused("a double bond has no place"));
        }
        parts.atoms.push(Atom {
            element,
            charge: atom.charge,
            isotope: atom.isotope,
            hydrogens: shop.substitutable_hydrogens(*id),
        });
        for bond in atom.bonds().iter().map(|bond| shop.bond(*bond)) {
            // Both ends have the bond, and the first one gives it.
            let [first, second] = bond.ends();
            if first == *id {
                parts.bonds.push(Bond {
                    ends: [numbering.known(first)?, numbering.known(second)?],
                    order: bond.order,
                });
            }
        }
    }
    if !parts.free_valences.is_empty() && !is_one_piece(&parts) {
        return Err(refused("a part of the name has nothing to bind to"));
    }
    Molecule::new(parts).map_err(|error| match error {
        InvalidMolecule::NoSuchAtom(_) | InvalidMolecule::BondToItself(_) => {
            refused(error.to_string())
        }
    })
}
