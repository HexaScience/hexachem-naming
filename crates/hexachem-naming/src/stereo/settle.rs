//! Brings the configurations of the tables up to date with the atoms that were joined since.

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Place};
use crate::fragment::symmetry::ranking::Ranking;
use crate::fragment::symmetry::surroundings::Surroundings;
use crate::fragment::turns::with_lone_pair;
use crate::fragment::workshop::Workshop;
use crate::reading::Refusal;

/// Gives the places of hydrogens that were replaced to the atoms that replaced them, and forgets
/// the configuration of an atom that has another shape now.
/// `FragmentManager.modifyAtomParityToTakeIntoAccountExplicitHydrogen`
pub(super) fn settle(
    shop: &mut Workshop,
    surroundings: &Surroundings,
    atoms: &[AtomId],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for atom in atoms {
        let Some(mut configuration) = shop.atom(*atom).configuration else {
            continue;
        };
        let around = surroundings.picture().around(*atom);
        let hydrogens = around.iter().filter(|place| **place == Place::Hydrogen);
        // Two hydrogens are there after `deoxy`.
        let is_centre = hydrogens.count() < 2 && surroundings.could_be_centre(*atom);
        let Some(around) = with_lone_pair(&around).filter(|_| is_centre) else {
            shop.atom_mut(*atom).configuration = None;
            continue;
        };
        fill(&mut configuration.neighbours, around, |new| {
            surroundings.rank_some(*atom, new, budget)
        })?;
        shop.atom_mut(*atom).configuration = Some(configuration);
    }
    Ok(())
}

/// Replaces the hydrogens among `places` by what stands there now.
fn fill(
    places: &mut [Place; 4],
    around: [Place; 4],
    rank: impl FnOnce(&[Place]) -> Result<Ranking, Refusal>,
) -> Result<(), Refusal> {
    let is_old = |place: &Place| matches!(place, Place::Hydrogen | Place::DeoxyHydrogen);
    let known: Vec<_> = places
        .iter()
        .copied()
        .filter(|place| !is_old(place))
        .collect();
    let mut new: Vec<_> = around
        .into_iter()
        .filter(|place| !known.contains(place))
        .collect();
    if known.len() + new.len() != 4 {
        let reason = "the neighbours of a stereocentre were lost while the parts were joined";
        return Err(Refusal::Contradiction(reason.to_owned()));
    }
    // The higher one takes the place of the hydroxy group. Without an order they are alike, and
    // it makes no difference.
    if new.len() == 2
        && let Ranking::Sorted(sorted) = rank(&new)?
    {
        new = sorted;
    }
    let mut new = new.into_iter();
    for wanted in [Place::DeoxyHydrogen, Place::Hydrogen] {
        for place in places.iter_mut().filter(|place| **place == wanted) {
            if let Some(next) = new.next() {
                *place = next;
            }
        }
    }
    Ok(())
}
