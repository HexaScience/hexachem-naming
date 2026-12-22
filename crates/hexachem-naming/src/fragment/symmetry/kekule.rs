//! The other ways to draw the double bonds of an aromatic ring.

use std::collections::{BTreeSet, VecDeque};

use super::picture::{Picture, Spot};
use crate::budget::Budget;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// The atoms that an atom has a double bond with, in this drawing and in the others. The one of
/// this drawing comes first. Empty for an atom without a double bond, or with more than one.
///
/// Double bonds can move around a ring in which every second bond is double. The search goes from
/// one double bond to the next until it is back.
pub(super) fn partners(
    picture: &Picture,
    spot: Spot,
    budget: &mut Budget,
) -> Result<Vec<Spot>, Refusal> {
    let Some(first) = partner(picture, spot) else {
        return Ok(Vec::new());
    };
    let mut found = vec![first];
    let mut seen = BTreeSet::from([spot, first]);
    let mut waiting = VecDeque::from([first]);
    while let Some(end) = waiting.pop_front() {
        for (next, order) in &picture.at(end).bonds {
            budget.spend(1)?;
            if *order != BondOrder::Single || seen.contains(next) {
                continue;
            }
            let Some(far) = partner(picture, *next).filter(|far| !seen.contains(far)) else {
                continue;
            };
            seen.extend([*next, far]);
            waiting.push_back(far);
            if picture.neighbours(far).any(|other| other == spot) {
                found.push(far);
            }
        }
    }
    Ok(found)
}

/// The other end of the only double bond of an atom.
fn partner(picture: &Picture, spot: Spot) -> Option<Spot> {
    let mut multiple = picture
        .at(spot)
        .bonds
        .iter()
        .filter(|(_, order)| *order != BondOrder::Single);
    match (multiple.next(), multiple.next()) {
        (Some((other, BondOrder::Double)), None) => Some(*other),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::super::drawings::{budget, draw};
    use super::*;
    use crate::fragment::workshop::Workshop;

    fn partners_of(text: &str, atom: usize) -> Vec<usize> {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, text);
        let picture = Picture::new(&shop, atoms, &mut budget()).unwrap();
        let mut found = partners(&picture, Spot(atom), &mut budget()).unwrap();
        found.sort_unstable();
        found.iter().map(|spot| spot.0).collect()
    }

    #[test]
    fn double_bonds_move_around_an_aromatic_ring() {
        assert_eq!(partners_of("C1=CC=CC=C1", 0), [1, 5]);
        assert_eq!(partners_of("N1=CC=CC=C1", 1), [0, 2]);
        // Naphthalene, at an atom that both rings share.
        assert_eq!(partners_of("C1=CC2=CC=CC=C2C=C1", 2), [1, 3, 7]);
    }

    #[test]
    fn other_double_bonds_stay() {
        assert_eq!(partners_of("C1=CC=CC1", 1), [0]);
        assert_eq!(partners_of("C1=CC=CO1", 1), [0]);
        assert_eq!(partners_of("C=CC=C", 1), [0]);
        assert_eq!(partners_of("C=C=C", 1), []);
        assert_eq!(partners_of("C#N", 0), []);
    }
}
