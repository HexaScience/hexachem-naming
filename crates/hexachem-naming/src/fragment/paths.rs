//! Ways from one atom to another.

use std::collections::BTreeSet;

use super::atoms::{AtomId, BondId};
use super::workshop::Workshop;
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;

impl Workshop {
    /// Every way from one atom to another that uses only the bonds of `allowed` and no atom twice.
    /// A way is the list of the atoms between the two.
    ///
    /// Their number can double with each ring, so the budget pays for each step.
    /// `CycleDetector.getPathBetweenAtomsUsingBonds`
    pub(crate) fn ways_between(
        &self,
        from: AtomId,
        to: AtomId,
        allowed: &[BondId],
        budget: &mut Budget,
    ) -> Result<Vec<Vec<AtomId>>, Refusal> {
        let mut ways = Vec::new();
        let mut waiting = vec![vec![from]];
        while let Some(way) = waiting.pop() {
            budget.spend(u64::try_from(way.len()).unwrap_or(u64::MAX))?;
            let Some(last) = way.last() else {
                continue;
            };
            let bonds = self.atom(*last).bonds.iter();
            for bond in bonds.filter(|bond| allowed.contains(bond)) {
                let next = self.bond(*bond).other_end(*last);
                if way.contains(&next) {
                    continue;
                }
                if next == to {
                    ways.push(way.iter().skip(1).copied().collect());
                } else {
                    let mut longer = way.clone();
                    longer.push(next);
                    waiting.push(longer);
                }
            }
        }
        Ok(ways)
    }

    /// The numbered atom that is met first on the way from an unnumbered one, as the carbon 1 from
    /// an oxygen of ethanoic acid. `OpsinTools.depthFirstSearchForAtomWithNumericLocant`
    pub(crate) fn numbered_atom_near(
        &self,
        start: AtomId,
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let mut waiting = vec![start];
        let mut seen = BTreeSet::new();
        while let Some(atom) = waiting.pop() {
            seen.insert(atom);
            for neighbour in self.neighbours(atom) {
                budget.spend(1)?;
                if seen.contains(&neighbour) {
                    continue;
                }
                if self.atom(neighbour).locants.iter().any(Locant::is_numeric) {
                    return Ok(Some(neighbour));
                }
                waiting.push(neighbour);
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::{Drawing, budget};
    use super::*;

    /// The ways between two atoms of a drawing that do not use the bonds in `without`.
    fn ways(
        drawing: &Drawing,
        shop: &Workshop,
        ends: [usize; 2],
        without: &[[usize; 2]],
    ) -> Vec<Vec<usize>> {
        let mut allowed = shop.fragment(drawing.id).bonds().to_vec();
        for [from, to] in without {
            let bond = shop.bond_between(drawing.atoms[*from], drawing.atoms[*to]);
            allowed.retain(|other| Some(*other) != bond);
        }
        let [from, to] = ends.map(|number| drawing.atoms[number]);
        let ways = shop.ways_between(from, to, &allowed, &mut budget());
        let mut ways: Vec<_> = ways
            .unwrap()
            .iter()
            .map(|way| drawing.numbers(way))
            .collect();
        ways.sort();
        ways
    }

    /// `CycleDetectorTest.testFindPathBetweenAtoms1`
    #[test]
    fn a_ring_has_two_ways() {
        let mut shop = Workshop::default();
        let ring = shop.chain(6, &[(0, 5)]);
        let found = ways(&ring, &shop, [0, 3], &[]);
        assert_eq!(found, [[1, 2], [5, 4]]);
    }

    /// `CycleDetectorTest.testFindPathBetweenAtoms2`
    #[test]
    fn two_rings_have_a_way_each() {
        let mut shop = Workshop::default();
        let decalin = shop.chain(10, &[(0, 9), (4, 9)]);
        let found = ways(&decalin, &shop, [4, 9], &[[4, 9]]);
        assert_eq!(found, [[3, 2, 1, 0], [5, 6, 7, 8]]);
    }

    /// `CycleDetectorTest.testFindPathBetweenAtoms3`
    #[test]
    fn only_the_allowed_bonds_are_used() {
        let mut shop = Workshop::default();
        // C1(C)CCCC2C(C)CCCC12
        let bonds = [
            (0, 1),
            (0, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (6, 8),
            (8, 9),
            (9, 10),
            (10, 11),
            (11, 0),
            (11, 5),
        ];
        let symbols = ["C"; 12].join(" ");
        let drawing = shop.draw(&symbols, &bonds);
        let without = [[0, 1], [6, 7], [5, 11]];
        let found = ways(&drawing, &shop, [0, 6], &without);
        assert_eq!(found, [[2, 3, 4, 5], [11, 10, 9, 8]]);
    }
}
