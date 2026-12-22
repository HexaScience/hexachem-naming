//! Rings of a fragment.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use super::atoms::{AtomId, BondId};
use super::fragments::FragmentId;
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::reading::Refusal;

/// A ring, as the list of its bonds. The atoms are in the order in which the bonds name them,
/// which is not the order around the ring.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Ring {
    bonds: Vec<BondId>,
    atoms: Vec<AtomId>,
}

impl Ring {
    pub(crate) fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    #[cfg(test)]
    pub(crate) fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }
}

/// An atom on the way of a search, and how many of its bonds were looked at.
#[derive(Debug, Clone, Copy)]
struct Step {
    atom: AtomId,
    /// The bond that led here.
    from: Option<BondId>,
    looked_at: usize,
}

impl Step {
    const fn new(atom: AtomId, from: Option<BondId>) -> Self {
        Self {
            atom,
            from,
            looked_at: 0,
        }
    }
}

/// What a search from one atom finds.
#[derive(Debug, Default)]
struct Search {
    /// The bond that led to each atom, and `None` for the first one.
    arrival: BTreeMap<AtomId, Option<BondId>>,
    /// The bonds that close a ring, in the order in which they were met.
    closures: Vec<BondId>,
    /// The atoms in the order in which they were met.
    order: Vec<AtomId>,
}

impl Workshop {
    /// A smallest set of smallest rings of what the first atom is joined to.
    ///
    /// The order of the rings and of their bonds mostly follows the order of the bonds, because the
    /// numbering of fused rings takes the first of several equal choices. `SSSRFinder`
    pub(crate) fn smallest_rings(
        &self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<Vec<Ring>, Refusal> {
        let Some(first) = self.fragment(fragment).first_atom() else {
            return Ok(Vec::new());
        };
        let search = self.search(first, budget)?;
        let mut rings = Vec::new();
        for closure in &search.closures {
            let [from, to] = self.bond(*closure).ends;
            let first = self.way_back(from, &search.arrival);
            let second = self.way_back(to, &search.arrival);
            budget.spend(cost(&first, &second))?;
            let mut ring = in_one_only(&first, &second);
            ring.push(*closure);
            rings.push(ring);
        }
        while shorten(&mut rings, budget)? {}
        // Adding up two rings at a time finds the smallest ones when there are no more than two.
        if rings.len() > 2 {
            let smallest = self.smallest_cycles(&search.order, rings.len(), budget)?;
            let size = |rings: &[Vec<BondId>]| rings.iter().map(Vec::len).sum::<usize>();
            if smallest.len() == rings.len() && size(&smallest) < size(&rings) {
                rings = smallest;
            }
        }
        rings.into_iter().map(|bonds| self.ring(bonds)).collect()
    }

    /// The smallest rings by the method of Horton: every bond with the shortest ways from its ends
    /// to an atom makes a ring, and the shortest rings that are no sum of others are the result.
    ///
    /// OPSIN does not have this step. For some orders of the atoms it takes the outline of several
    /// rings for a ring.
    fn smallest_cycles(
        &self,
        atoms: &[AtomId],
        count: usize,
        budget: &mut Budget,
    ) -> Result<Vec<Vec<BondId>>, Refusal> {
        let mut candidates = BTreeSet::new();
        // Each ring of a system leads through an atom where rings meet.
        let meets = |atom: &&AtomId| self.atom(**atom).bonds.len() > 2;
        for root in atoms.iter().filter(meets) {
            let mut arrival = BTreeMap::from([(*root, None)]);
            let mut order = vec![*root];
            let mut next = 0;
            while let Some(atom) = order.get(next).copied() {
                next += 1;
                for bond in &self.atom(atom).bonds {
                    let other = self.bond(*bond).other_end(atom);
                    if let Entry::Vacant(place) = arrival.entry(other) {
                        place.insert(Some(*bond));
                        order.push(other);
                    }
                }
            }
            for atom in &order {
                for bond in &self.atom(*atom).bonds {
                    let [from, to] = self.bond(*bond).ends;
                    let is_way = [from, to]
                        .iter()
                        .any(|end| arrival.get(end) == Some(&Some(*bond)));
                    if from != *atom || is_way {
                        continue;
                    }
                    let ways = [from, to].map(|end| self.way_back(end, &arrival));
                    let [first, second] = &ways;
                    budget.spend(cost(first, second))?;
                    let length = first.len() + second.len() + 1;
                    let mut ring: BTreeSet<_> = ways.into_iter().flatten().collect();
                    ring.insert(*bond);
                    // The two ways must not share a bond.
                    if ring.len() == length {
                        candidates.insert((length, ring));
                    }
                }
            }
        }
        let mut found = Vec::new();
        // The rings that were taken, each one reduced by the ones before it, by its first bond.
        let mut basis: BTreeMap<BondId, BTreeSet<BondId>> = BTreeMap::new();
        for (length, ring) in candidates {
            if found.len() == count {
                break;
            }
            let mut rest = ring.clone();
            while let Some(first) = rest.first().copied() {
                budget.spend(units(length))?;
                let Some(known) = basis.get(&first) else {
                    basis.insert(first, rest);
                    found.push(ring.into_iter().collect());
                    break;
                };
                for bond in known {
                    toggle(&mut rest, *bond);
                }
            }
        }
        Ok(found)
    }

    /// Writes for each atom of a fragment whether it is in a ring now. A ring may lead through
    /// other fragments, and their atoms in it are marked too.
    /// `CycleDetector.assignWhetherAtomsAreInCycles`
    pub(crate) fn find_ring_atoms(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atoms = self.fragment(fragment).atoms.clone();
        for atom in &atoms {
            self.atom_mut(*atom).in_ring = false;
        }
        let mut seen = BTreeSet::new();
        // The atoms of a suffix are not always joined to each other.
        for start in atoms {
            if seen.contains(&start) {
                continue;
            }
            let search = self.search(start, budget)?;
            // The closures that have exactly one end behind a bond. The bond is in a ring when
            // there is one, because the closure then leads around it.
            let mut open: BTreeMap<AtomId, BTreeSet<BondId>> = BTreeMap::new();
            for closure in &search.closures {
                for end in self.bond(*closure).ends {
                    self.atom_mut(end).in_ring = true;
                    toggle(open.entry(end).or_default(), *closure);
                }
            }
            for atom in search.order.iter().rev() {
                let behind = open.remove(atom).unwrap_or_default();
                let arrival = search.arrival.get(atom).copied().flatten();
                let Some(bond) = arrival.filter(|_| !behind.is_empty()) else {
                    continue;
                };
                budget.spend(units(behind.len()))?;
                self.atom_mut(*atom).in_ring = true;
                let before = self.bond(bond).other_end(*atom);
                self.atom_mut(before).in_ring = true;
                let target = open.entry(before).or_default();
                for closure in behind {
                    toggle(target, closure);
                }
            }
            seen.extend(search.order);
        }
        Ok(())
    }

    /// Follows the bonds from an atom, the first bond of each atom first and as deep as possible.
    fn search(&self, start: AtomId, budget: &mut Budget) -> Result<Search, Refusal> {
        let mut found = Search::default();
        found.arrival.insert(start, None);
        found.order.push(start);
        let mut met = BTreeSet::new();
        let mut path = vec![Step::new(start, None)];
        while let Some(step) = path.last_mut() {
            budget.spend(1)?;
            let atom = step.atom;
            let Some(&bond) = self.atom(atom).bonds.get(step.looked_at) else {
                path.pop();
                continue;
            };
            step.looked_at += 1;
            if step.from == Some(bond) {
                continue;
            }
            let next = self.bond(bond).other_end(atom);
            if let Entry::Vacant(arrival) = found.arrival.entry(next) {
                arrival.insert(Some(bond));
                found.order.push(next);
                path.push(Step::new(next, Some(bond)));
            } else if met.insert(bond) {
                // Both ends meet it, and it counts once.
                found.closures.push(bond);
            }
        }
        Ok(found)
    }

    /// The bonds from an atom back to the first one.
    fn way_back(&self, from: AtomId, arrival: &BTreeMap<AtomId, Option<BondId>>) -> Vec<BondId> {
        let mut bonds = Vec::new();
        let mut atom = from;
        while let Some(Some(bond)) = arrival.get(&atom) {
            bonds.push(*bond);
            atom = self.bond(*bond).other_end(atom);
        }
        bonds
    }

    fn ring(&self, bonds: Vec<BondId>) -> Result<Ring, Refusal> {
        let mut seen = BTreeSet::new();
        let ends = bonds.iter().flat_map(|bond| self.bond(*bond).ends);
        let atoms: Vec<_> = ends.filter(|atom| seen.insert(*atom)).collect();
        if atoms.len() != bonds.len() {
            return Err(broken("the rings of a fragment cannot be told apart"));
        }
        Ok(Ring { bonds, atoms })
    }
}

/// Replaces rings by shorter ones, once for each ring. Says whether one changed.
fn shorten(rings: &mut [Vec<BondId>], budget: &mut Budget) -> Result<bool, Refusal> {
    let mut changed = false;
    for number in 0..rings.len() {
        let Some(ring) = rings.get(number).cloned() else {
            break;
        };
        for (other, target) in rings.iter_mut().enumerate() {
            if other == number {
                continue;
            }
            budget.spend(cost(target, &ring))?;
            let combined = in_one_only(target, &ring);
            if combined.len() < target.len() {
                *target = combined;
                changed = true;
            }
        }
    }
    Ok(changed)
}

/// The bonds that only one of the lists has, those of the first list first.
fn in_one_only(first: &[BondId], second: &[BondId]) -> Vec<BondId> {
    let without = |list: &[BondId], other: &[BondId]| {
        let other: BTreeSet<_> = other.iter().copied().collect();
        let kept = list.iter().copied().filter(|bond| !other.contains(bond));
        kept.collect::<Vec<_>>()
    };
    let mut bonds = without(first, second);
    bonds.extend(without(second, first));
    bonds
}

fn toggle(set: &mut BTreeSet<BondId>, bond: BondId) {
    if !set.remove(&bond) {
        set.insert(bond);
    }
}

fn cost(first: &[BondId], second: &[BondId]) -> u64 {
    units(first.len() + second.len())
}

fn units(length: usize) -> u64 {
    u64::try_from(length).unwrap_or(u64::MAX)
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;
    use std::thread;

    use super::super::samples::{Drawing, budget};
    use super::*;
    use crate::options::Limits;
    use crate::reading::Limit;

    fn ring_atoms(shop: &mut Workshop, drawing: &Drawing) -> Vec<usize> {
        shop.find_ring_atoms(drawing.id, &mut budget()).unwrap();
        let marked = drawing.atoms.iter().copied();
        let marked: Vec<_> = marked.filter(|atom| shop.atom(*atom).in_ring).collect();
        drawing.numbers(&marked)
    }

    /// A flat sheet of six-membered rings. Each one stands at a column and a row, and the rows are
    /// moved by half a ring.
    fn sheet(shop: &mut Workshop, rings: &[(i32, i32)]) -> Drawing {
        const CORNERS: [(i32, i32); 6] = [(0, 2), (1, 1), (1, -1), (0, -2), (-1, -1), (-1, 1)];
        let mut numbers = HashMap::new();
        let mut bonds = Vec::new();
        for (column, row) in rings {
            let corners = CORNERS.map(|(x, y)| {
                let place = (2 * column + row + x, 3 * row + y);
                let next = numbers.len();
                *numbers.entry(place).or_insert(next)
            });
            for (from, to) in corners.iter().zip(corners.iter().cycle().skip(1)) {
                let bond = (*from.min(to), *from.max(to));
                if !bonds.contains(&bond) {
                    bonds.push(bond);
                }
            }
        }
        shop.draw(&vec!["C"; numbers.len()].join(" "), &bonds)
    }

    /// `CycleDetectorTest.testAssignCyclic1` to `testAssignCyclic6`
    #[test]
    fn ring_atoms_are_told_from_the_others() {
        let mut shop = Workshop::default();
        let chain = shop.chain(6, &[]);
        assert_eq!(ring_atoms(&mut shop, &chain), []);
        let benzene = shop.chain(6, &[(0, 5)]);
        assert_eq!(ring_atoms(&mut shop, &benzene), [0, 1, 2, 3, 4, 5]);
        // Two rings and two atoms between them.
        let bibenzyl = shop.chain(14, &[(0, 5), (8, 13)]);
        let expected = [0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13];
        assert_eq!(ring_atoms(&mut shop, &bibenzyl), expected);
        // CCc1ccc(O)cc1
        let bonds = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (5, 7),
            (7, 8),
            (8, 2),
        ];
        let phenol = shop.draw("C C C C C C O C C", &bonds);
        assert_eq!(ring_atoms(&mut shop, &phenol), [2, 3, 4, 5, 7, 8]);
        // CC1CC(O1)C
        let bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 1), (3, 5)];
        let oxetane = shop.draw("C C C C O C", &bonds);
        assert_eq!(ring_atoms(&mut shop, &oxetane), [1, 2, 3, 4]);
    }

    /// The atoms of a suffix are not always joined.
    #[test]
    fn every_part_of_a_fragment_is_searched() {
        let mut shop = Workshop::default();
        let bonds = [(1, 2), (2, 3), (3, 1)];
        let drawing = shop.draw("C C C C", &bonds);
        assert_eq!(ring_atoms(&mut shop, &drawing), [1, 2, 3]);
        let first = drawing.atoms[1];
        let second = drawing.atoms[2];
        let bond = shop.bond_between(first, second).unwrap();
        shop.remove_bond(bond);
        assert_eq!(ring_atoms(&mut shop, &drawing), []);
    }

    /// Two rings that share one atom, and two that share a bond.
    #[test]
    fn joined_rings_are_all_marked() {
        let mut shop = Workshop::default();
        let spiro = shop.chain(5, &[(0, 2), (2, 4)]);
        assert_eq!(ring_atoms(&mut shop, &spiro), [0, 1, 2, 3, 4]);
        let fused = shop.chain(4, &[(0, 3), (0, 2)]);
        assert_eq!(ring_atoms(&mut shop, &fused), [0, 1, 2, 3]);
    }

    /// `SSSRTest.testFindSSSR`: aceanthrene has four rings, one of them with five atoms.
    #[test]
    fn small_rings_are_found_in_a_fused_system() {
        let mut shop = Workshop::default();
        let closures = [(8, 13), (0, 14), (2, 15), (6, 15)];
        let aceanthrene = shop.chain(16, &closures);
        let rings = shop.smallest_rings(aceanthrene.id, &mut budget());
        let mut sizes: Vec<_> = rings
            .unwrap()
            .iter()
            .map(|ring| ring.atoms().len())
            .collect();
        sizes.sort_unstable();
        assert_eq!(sizes, [5, 6, 6, 6]);
        let chain = shop.chain(3, &[]);
        assert_eq!(shop.smallest_rings(chain.id, &mut budget()), Ok(vec![]));
    }

    /// `SSSRTest.testFusedRingNumberingDependentOnSSSR`: benzo[a]coronene has eight rings, and the
    /// one in the middle is only found by shortening others.
    #[test]
    fn the_ring_in_the_middle_is_found() {
        let mut shop = Workshop::default();
        let around = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)];
        let mut places = vec![(2, 0)];
        places.extend(around);
        places.push((0, 0));
        let drawing = sheet(&mut shop, &places);
        assert_eq!(drawing.atoms.len(), 28);
        let rings = shop.smallest_rings(drawing.id, &mut budget()).unwrap();
        assert_eq!(rings.len(), 8);
        for ring in &rings {
            assert_eq!(ring.bonds().len(), 6);
            assert_eq!(ring.atoms().len(), 6);
        }
    }

    /// For some orders of the atoms, shortening alone keeps a ring of 18 atoms around the middle.
    #[test]
    fn the_order_of_the_atoms_does_not_change_the_rings() {
        let mut shop = Workshop::default();
        let around = [
            (0, 0),
            (1, 0),
            (0, 1),
            (-1, 1),
            (-1, 0),
            (0, -1),
            (1, -1),
            (2, 0),
        ];
        let first = sheet(&mut shop, &around);
        let size = first.atoms.len();
        let ends = shop.fragment(first.id).bonds().iter();
        let ends: Vec<_> = ends.map(|bond| shop.bond(*bond).ends()).collect();
        let place = |atom| first.atoms.iter().position(|own| *own == atom).unwrap();
        let ends: Vec<_> = ends.into_iter().map(|ends| ends.map(place)).collect();
        for factor in [1, 3, 5, 9, 11, 13, 15, 17, 19, 23, 25, 27] {
            for shift in 0..size {
                let moved = |atom: usize| (atom * factor + shift) % size;
                let mut bonds: Vec<_> = ends
                    .iter()
                    .map(|[from, to]| (moved(*from), moved(*to)))
                    .collect();
                bonds.sort_unstable();
                let mut shop = Workshop::default();
                let drawing = shop.draw(&vec!["C"; size].join(" "), &bonds);
                let rings = shop.smallest_rings(drawing.id, &mut budget()).unwrap();
                let sizes: Vec<_> = rings.iter().map(|ring| ring.atoms().len()).collect();
                assert_eq!(sizes, [6; 8], "{factor} {shift}");
            }
        }
    }

    #[test]
    fn a_search_does_not_need_more_stack_for_more_atoms() {
        let work = || {
            let mut shop = Workshop::default();
            let ring = shop.chain(4_000, &[(0, 3_999)]);
            let rings = shop.smallest_rings(ring.id, &mut budget()).unwrap();
            assert_eq!(rings[0].atoms().len(), 4_000);
            assert_eq!(ring_atoms(&mut shop, &ring).len(), 4_000);
        };
        let small = thread::Builder::new().stack_size(64 * 1024);
        small.spawn(work).unwrap().join().unwrap();
    }

    #[test]
    fn a_search_is_paid_for() {
        let mut shop = Workshop::default();
        let ring = shop.chain(6, &[(0, 5)]);
        let limits = Limits {
            max_work: 5,
            ..Limits::default()
        };
        let refused = Refusal::LimitReached(Limit::Work);
        let rings = shop.smallest_rings(ring.id, &mut Budget::new(&limits));
        assert_eq!(rings, Err(refused.clone()));
        let marked = shop.find_ring_atoms(ring.id, &mut Budget::new(&limits));
        assert_eq!(marked, Err(refused));
    }
}
