//! The walk around the outside of the rings, clockwise from the upper right, FR-5.3.

use std::collections::BTreeSet;

use super::drawing::{Drawing, Quadrant};
use super::system::{Fusion, RingId, RingSystem, Spot, TurnedRing};
use super::unsure::{Stop, Unsure};
use crate::fragment::atoms::AtomId;
use crate::fragment::workshop::Workshop;

/// The atoms on the outside, from the first atom of the upper right ring that is not fused.
/// `orderAtoms`
///
/// OPSIN starts with the first atom of that ring and does not look whether it is fused.
pub(super) fn walk_around(
    shop: &Workshop,
    system: &RingSystem,
    drawing: &Drawing,
    corner: Quadrant,
) -> Result<Vec<AtomId>, Stop> {
    let first = starting_ring(system, drawing)?;
    let ring = system.ring(first)?;
    let entry = upper_left_neighbour(ring, drawing).ok_or(Unsure::NoStart)?;
    let mut entry = ring.spot(entry.bond).ok_or(Unsure::NoStart)?;
    let mut current = ring;
    let mut number = first;
    let mut path = Vec::new();
    let mut seen = BTreeSet::new();
    // Every ring adds an atom or is left at the next bond, so twice the atoms are enough.
    for _ in 0..=system.atoms().count() * 2 {
        let (exit, distance) = next_fusion(current, entry, corner).ok_or(Unsure::Periphery)?;
        let mut closed = false;
        for atom in between(current, entry, distance, corner) {
            if !seen.insert(atom) {
                closed = true;
                break;
            }
            path.push(atom);
        }
        if closed {
            return check(shop, system, path, ring);
        }
        let next = system.ring(exit.ring)?;
        let back = next.fusion_with(number).ok_or(Unsure::NotFlat)?;
        entry = next.spot(back.bond).ok_or(Unsure::NotFlat)?;
        number = exit.ring;
        current = next;
    }
    Err(Unsure::Periphery.into())
}

/// The next shared bond around the ring after the one where it was entered, and how far it is. In
/// a ring with one shared bond it is the same bond after a full turn.
fn next_fusion(ring: &TurnedRing, entry: Spot, corner: Quadrant) -> Option<(&Fusion, usize)> {
    let distance = |fusion: &Fusion| {
        let spot = ring.spot(fusion.bond)?;
        let steps = if corner.mirrors() {
            ring.distance(entry, spot)
        } else {
            ring.distance(spot, entry)
        };
        Some(if steps == 0 { ring.size() } else { steps })
    };
    let fusions = ring.fusions.iter();
    let distances = fusions.filter_map(|fusion| Some((fusion, distance(fusion)?)));
    distances.min_by_key(|(_, distance)| *distance)
}

/// The atoms after the entry up to the first one of the next shared bond. The atom of the entry
/// itself belongs to the ring before.
fn between(
    ring: &TurnedRing,
    entry: Spot,
    distance: usize,
    corner: Quadrant,
) -> impl Iterator<Item = AtomId> {
    let mirrors = corner.mirrors();
    let atom = move |step: usize| {
        let steps = if mirrors {
            step
        } else {
            ring.size() - 1 - step
        };
        ring.atom_after(entry, steps)
    };
    (1..distance).filter_map(atom)
}

/// The ring farthest to the right in the highest row, or the next one clockwise that has an atom
/// of its own. `findClockwiseRingFromUpperRightRing`
fn starting_ring(system: &RingSystem, drawing: &Drawing) -> Result<RingId, Stop> {
    let mut ring = drawing.upper_right().ok_or(Unsure::NoStart)?;
    let mut visited = BTreeSet::from([ring]);
    loop {
        let data = system.ring(ring)?;
        if data.atoms().iter().any(|atom| !system.is_fused(*atom)) {
            return Ok(ring);
        }
        let neighbours = data.fusions.iter().map(|fusion| fusion.ring);
        let new = neighbours.filter(|next| !visited.contains(next));
        let next = new.max_by_key(|next| drawing.place(*next));
        ring = next.ok_or(Unsure::NoStart)?;
        visited.insert(ring);
    }
}

/// `findUpperLeftNeighbourOfUpperRightRing`
fn upper_left_neighbour<'ring>(
    ring: &'ring TurnedRing,
    drawing: &Drawing,
) -> Option<&'ring Fusion> {
    let height = |fusion: &&Fusion| {
        let place = drawing.place(fusion.ring);
        place.map(|place| (place.up, -place.across))
    };
    ring.fusions.iter().max_by_key(height)
}

/// Starts the path with an atom that is not fused, and checks that it is a closed line with every
/// other atom inside.
fn check(
    shop: &Workshop,
    system: &RingSystem,
    mut path: Vec<AtomId>,
    first: &TurnedRing,
) -> Result<Vec<AtomId>, Stop> {
    let is_start = |atom: &AtomId| first.atoms().contains(atom) && !system.is_fused(*atom);
    let start = path.iter().position(is_start).ok_or(Unsure::Periphery)?;
    path.rotate_left(start);
    let next = path.iter().skip(1).chain(path.first());
    let closed = path
        .iter()
        .zip(next)
        .all(|(atom, next)| shop.bond_between(*atom, *next).is_some());
    let outside: BTreeSet<_> = path.iter().collect();
    let inside_is_fused = system
        .atoms()
        .all(|atom| outside.contains(atom) || system.is_fused(*atom));
    if closed && inside_is_fused && path.len() == system.outer_bonds {
        Ok(path)
    } else {
        Err(Unsure::Periphery.into())
    }
}
