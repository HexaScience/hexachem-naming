//! Which atoms cannot be told apart by what they are joined to.

use super::picture::{Picture, Spot};
use crate::budget::Budget;
use crate::fragment::valence::pairs;
use crate::reading::Refusal;

/// A class for each spot of a picture. Two spots of one class have the same surroundings, however
/// far one looks along the bonds.
#[derive(Debug)]
pub(super) struct Environments {
    classes: Vec<usize>,
}

/// What an atom is before its neighbours are looked at. Charges are left out, as in OPSIN.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Kind {
    atomic_number: u8,
    isotope: Option<u16>,
}

impl Environments {
    /// Splits the classes by the classes of the neighbours until nothing changes. The end of a
    /// double or triple bond counts as more neighbours, as in the CIP rules. `StereoAnalyser`
    pub(super) fn new(picture: &Picture, budget: &mut Budget) -> Result<Self, Refusal> {
        let mut kinds: Vec<_> = picture.spots().map(|spot| kind(picture, spot)).collect();
        let spots = kinds.len();
        let neighbours = picture.spots().map(|spot| picture.neighbours(spot));
        let mut joined: Vec<Vec<usize>> = neighbours
            .map(|others| others.map(|other| other.0).collect())
            .collect();
        for spot in picture.spots() {
            for (other, order) in &picture.at(spot).bonds {
                for _ in 1..pairs(*order) {
                    let copy = kinds.len();
                    kinds.push(Kind {
                        atomic_number: picture.atomic_number(*other),
                        isotope: None,
                    });
                    joined.push(vec![spot.0]);
                    if let Some(list) = joined.get_mut(spot.0) {
                        list.push(copy);
                    }
                }
            }
        }
        let size = joined.iter().map(|list| list.len() + 1).sum::<usize>();
        let cost = u64::try_from(size).unwrap_or(u64::MAX);
        budget.spend(cost)?;
        let (mut classes, mut count) = numbered(&kinds);
        loop {
            budget.spend(cost)?;
            let class = |spot: &usize| classes.get(*spot).copied().unwrap_or(0);
            let around = joined.iter().map(|list| {
                let mut around: Vec<_> = list.iter().map(class).collect();
                around.sort_unstable();
                around
            });
            let keys: Vec<_> = classes.iter().copied().zip(around).collect();
            let (finer, finer_count) = numbered(&keys);
            if finer_count == count {
                break;
            }
            (classes, count) = (finer, finer_count);
        }
        classes.truncate(spots);
        Ok(Self { classes })
    }

    pub(super) fn class(&self, spot: Spot) -> Option<usize> {
        self.classes.get(spot.0).copied()
    }

    pub(super) fn same(&self, first: Spot, second: Spot) -> bool {
        self.class(first) == self.class(second)
    }
}

fn kind(picture: &Picture, spot: Spot) -> Kind {
    Kind {
        atomic_number: picture.atomic_number(spot),
        isotope: picture.at(spot).isotope,
    }
}

/// The place of each key among the different keys, and how many different keys there are.
fn numbered<K: Ord>(keys: &[K]) -> (Vec<usize>, usize) {
    let mut sorted: Vec<_> = keys.iter().collect();
    sorted.sort_unstable();
    sorted.dedup();
    let place = |key: &K| sorted.partition_point(|other| *other < key);
    (keys.iter().map(place).collect(), sorted.len())
}
