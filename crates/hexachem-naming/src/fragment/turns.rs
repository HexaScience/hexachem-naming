//! The turn of four neighbours, and what it is when they are named in another order.

use crate::fragment::atoms::{Configuration, Place};
use crate::molecule::Turn;

pub(crate) const fn opposite(turn: Turn) -> Turn {
    match turn {
        Turn::Clockwise => Turn::Anticlockwise,
        Turn::Anticlockwise => Turn::Clockwise,
    }
}

/// The turn that a configuration has when its neighbours stand in this order. `None` when they
/// are not the same four. `StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity`
pub(crate) fn turn_in_order(configuration: &Configuration, wanted: [Place; 4]) -> Option<Turn> {
    let mut places = configuration.neighbours;
    let mut turn = configuration.turn;
    for (slot, place) in wanted.iter().enumerate() {
        let rest = places.iter().skip(slot);
        let from = slot + rest.clone().position(|other| other == place)?;
        // The same place twice says nothing about a turn.
        if rest.filter(|other| *other == place).count() > 1 {
            return None;
        }
        if from != slot {
            places.swap(slot, from);
            turn = opposite(turn);
        }
    }
    Some(turn)
}

/// Four neighbours, with the lone pair of an atom that has only three. `None` for any other number.
pub(crate) fn with_lone_pair(neighbours: &[Place]) -> Option<[Place; 4]> {
    match *neighbours {
        [a, b, c, d] => Some([a, b, c, d]),
        [a, b, c] => Some([Place::LonePair, a, b, c]),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::symmetry::drawings::draw;
    use crate::fragment::workshop::Workshop;
    use crate::molecule::StereoGroup;

    /// `StereochemistryTest.testAtomParityEquivalence1` and `testAtomParityEquivalence2`
    #[test]
    fn each_exchange_of_two_neighbours_changes_the_turn() {
        let atoms = draw(&mut Workshop::default(), "C.C.C.C.C");
        let [a, b, c, d] = [0, 1, 2, 3].map(|number| Place::Atom(atoms[number]));
        let configuration = Configuration {
            neighbours: [a, b, c, d],
            turn: Turn::Clockwise,
            group: StereoGroup::Absolute,
        };
        let turn = |wanted| turn_in_order(&configuration, wanted);
        assert_eq!(turn([a, b, c, d]), Some(Turn::Clockwise));
        assert_eq!(turn([c, d, a, b]), Some(Turn::Clockwise));
        assert_eq!(turn([b, d, a, c]), Some(Turn::Anticlockwise));
        assert_eq!(turn([b, a, c, d]), Some(Turn::Anticlockwise));
        assert_eq!(turn([a, b, c, Place::Hydrogen]), None);
        assert_eq!(turn([a, b, c, c]), None);
        assert_eq!(turn([a, b, c, Place::Atom(atoms[4])]), None);
    }
}
