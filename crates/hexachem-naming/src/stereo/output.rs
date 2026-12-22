//! The configurations of the workshop, as those of a [`crate::Molecule`].

use super::survey::describe;
use crate::fragment::atoms::{AtomId, DoubleBondSides, Place, WorkBond};
use crate::fragment::turns::with_lone_pair;
use crate::fragment::workshop::Workshop;
use crate::molecule::{AtomIndex, Centre, DoubleBond, Neighbour};
use crate::reading::Refusal;

/// The configurations of a molecule.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Configurations {
    pub(crate) centres: Vec<Centre>,
    pub(crate) double_bonds: Vec<DoubleBond>,
}

/// Translates every configuration of the workshop. `index` gives the place of an atom in the
/// molecule.
///
/// Each configuration is compared with the atoms that are there. One that names others is a
/// mistake of an earlier step, and is refused.
pub(crate) fn configurations(
    shop: &Workshop,
    index: impl Fn(AtomId) -> Option<AtomIndex>,
) -> Result<Configurations, Refusal> {
    let mut found = Configurations::default();
    let fragments = shop.fragments().map(|fragment| shop.fragment(fragment));
    for atom in fragments.flat_map(|fragment| fragment.atoms().iter().copied()) {
        let wrong = || {
            let atom = describe(shop, atom);
            Refusal::Contradiction(format!("the configuration of {atom} has other neighbours"))
        };
        let data = shop.atom(atom);
        if let Some(configuration) = data.configuration {
            if !has_these_neighbours(shop, atom, configuration.neighbours) {
                return Err(wrong());
            }
            let mut neighbours = [Neighbour::Implicit; 4];
            for (target, place) in neighbours.iter_mut().zip(configuration.neighbours) {
                if let Place::Atom(atom) = place {
                    *target = Neighbour::Atom(index(atom).ok_or_else(wrong)?);
                }
            }
            found.centres.push(Centre {
                atom: index(atom).ok_or_else(wrong)?,
                neighbours,
                turn: configuration.turn,
                group: configuration.group,
            });
        }
        for bond in data.bonds().iter().map(|bond| shop.bond(*bond)) {
            // Both ends have the bond, and the first one gives it.
            let [first, _] = bond.ends();
            let Some(sides) = bond.configuration.filter(|_| first == atom) else {
                continue;
            };
            let [Some(before), Some(from), Some(to), Some(after)] = sides.path.map(&index) else {
                return Err(wrong());
            };
            if !is_around(shop, sides, bond) {
                return Err(wrong());
            }
            found.double_bonds.push(DoubleBond {
                path: [before, from, to, after],
                side: sides.side,
            });
        }
    }
    Ok(found)
}

/// Whether the path of a double bond leads over this bond.
fn is_around(shop: &Workshop, sides: DoubleBondSides, bond: &WorkBond) -> bool {
    let [before, from, to, after] = sides.path;
    let ends = bond.ends();
    (ends == [from, to] || ends == [to, from])
        && before != to
        && after != from
        && shop.bond_between(before, from).is_some()
        && shop.bond_between(to, after).is_some()
}

/// Whether four places are exactly what stands around an atom.
fn has_these_neighbours(shop: &Workshop, atom: AtomId, places: [Place; 4]) -> bool {
    let hydrogens = usize::from(shop.substitutable_hydrogens(atom));
    let mut around: Vec<_> = shop.neighbours(atom).map(Place::Atom).collect();
    around.extend(std::iter::repeat_n(Place::Hydrogen, hydrogens));
    let Some(around) = with_lone_pair(&around) else {
        return false;
    };
    let places = places.map(|place| match place {
        Place::DeoxyHydrogen => Place::Hydrogen,
        Place::Atom(_) | Place::Hydrogen | Place::LonePair => place,
    });
    hydrogens < 2 && around.iter().all(|place| places.contains(place))
}
