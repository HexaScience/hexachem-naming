//! The rings of a fused system, all turned the same way.

use std::collections::{BTreeMap, BTreeSet};

use super::unsure::{Stop, Unsure};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId};
use crate::fragment::fragments::FragmentId;
use crate::fragment::rings::Ring;
use crate::fragment::workshop::Workshop;

/// A ring of a [`RingSystem`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct RingId(usize);

/// The place of a bond in the order around its ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Spot(usize);

/// A bond that a ring shares with another one.
#[derive(Debug, Clone, Copy)]
pub(super) struct Fusion {
    pub(super) bond: BondId,
    pub(super) ring: RingId,
}

/// A ring with its atoms in order. The atom with number `k` stands between the bonds `k` and
/// `k + 1`. `Ring.makeCyclicLists`
#[derive(Debug, Default)]
pub(super) struct TurnedRing {
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
    pub(super) fusions: Vec<Fusion>,
}

/// The rings, in the order of [`Workshop::smallest_rings`].
#[derive(Debug)]
pub(super) struct RingSystem {
    rings: Vec<TurnedRing>,
    /// The number of ring bonds of each atom.
    degrees: BTreeMap<AtomId, usize>,
    /// The number of bonds that belong to one ring only. They make the outside.
    pub(super) outer_bonds: usize,
}

impl TurnedRing {
    pub(super) fn size(&self) -> usize {
        self.bonds.len()
    }

    pub(super) fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// The atom `steps` places after the bond at `from`: 0 for the atom right behind the bond.
    pub(super) fn atom_after(&self, from: Spot, steps: usize) -> Option<AtomId> {
        let place = (from.0 + steps).checked_rem(self.size())?;
        self.atoms.get(place).copied()
    }

    /// The number of steps from one bond to another in the order of the ring.
    pub(super) fn distance(&self, from: Spot, to: Spot) -> usize {
        let size = self.size();
        (size + to.0 - from.0).checked_rem(size).unwrap_or_default()
    }

    pub(super) fn spot(&self, bond: BondId) -> Option<Spot> {
        self.bonds.iter().position(|own| *own == bond).map(Spot)
    }

    /// The bond that this ring shares with another one.
    pub(super) fn fusion_with(&self, ring: RingId) -> Option<&Fusion> {
        self.fusions.iter().find(|fusion| fusion.ring == ring)
    }

    fn is_fused(&self, bond: BondId) -> bool {
        self.fusions.iter().any(|fusion| fusion.bond == bond)
    }
}

impl RingSystem {
    /// Finds the rings of a fragment, their neighbours, and turns them all the same way.
    pub(super) fn find(
        shop: &Workshop,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<Self, Stop> {
        let rings = shop.smallest_rings(fragment, budget)?;
        if rings.len() < 2 {
            return Err(Unsure::OneRing.into());
        }
        budget.spend(u64::try_from(rings.len() * rings.len()).unwrap_or(u64::MAX))?;
        let mut degrees: BTreeMap<AtomId, usize> = BTreeMap::new();
        let bonds: BTreeSet<_> = rings.iter().flat_map(Ring::bonds).collect();
        for bond in bonds {
            for end in shop.bond(*bond).ends() {
                *degrees.entry(end).or_default() += 1;
            }
        }
        let atoms = shop.fragment(fragment).atoms();
        if atoms.len() != degrees.len() || !atoms.iter().all(|atom| degrees.contains_key(atom)) {
            return Err(Unsure::AtomOutside.into());
        }
        let fusions = find_fusions(&rings)?;
        let sizes = rings.iter().map(|ring| ring.bonds().len());
        // A shared bond is in the list of both rings.
        let outer_bonds = sizes.sum::<usize>() - fusions.iter().map(Vec::len).sum::<usize>();
        let turned = turn(shop, &rings, &fusions)?;
        Ok(Self {
            rings: turned,
            outer_bonds,
            degrees,
        })
    }

    pub(super) fn len(&self) -> usize {
        self.rings.len()
    }

    /// Whether a ring has a side that OPSIN may draw in the wrong place, see
    /// [`super::directions::WideRings`].
    pub(super) fn has_wide_ring(&self) -> bool {
        let mut sizes = self.rings.iter().map(TurnedRing::size);
        sizes.any(|size| size >= 10 && size.is_multiple_of(2))
    }

    pub(super) fn ring(&self, ring: RingId) -> Result<&TurnedRing, Stop> {
        let ring = self.rings.get(ring.0);
        ring.ok_or(Stop::Unsure(Unsure::NotFlat))
    }

    pub(super) fn atoms(&self) -> impl Iterator<Item = &AtomId> {
        self.degrees.keys()
    }

    /// Whether the atom belongs to more than one ring.
    pub(super) fn is_fused(&self, atom: AtomId) -> bool {
        self.degrees.get(&atom).is_some_and(|degree| *degree > 2)
    }

    /// The rings that share the fewest bonds, where a drawing begins. `findTerminalRings`
    pub(super) fn terminal_rings(&self) -> Vec<RingId> {
        let count = |ring: &TurnedRing| ring.fusions.len();
        let fewest = self.rings.iter().map(count).min();
        let numbered = self.rings.iter().enumerate();
        let terminal = numbered.filter(|(_, ring)| Some(count(ring)) == fewest);
        terminal.map(|(number, _)| RingId(number)).collect()
    }

    /// The bond of a terminal ring from which its shape is measured. `getStartingNonFusedBond`
    pub(super) fn starting_spot(&self, shop: &Workshop, ring: RingId) -> Result<Spot, Stop> {
        let ring = self.ring(ring)?;
        let bond = starting_bond(shop, &ring.bonds, |bond| ring.is_fused(bond));
        let spot = bond.and_then(|bond| ring.spot(bond));
        spot.ok_or(Stop::Unsure(Unsure::NoStart))
    }
}

/// The neighbours of each ring, in the order of the bonds. `setupAdjacentFusedRingProperties`
fn find_fusions(rings: &[Ring]) -> Result<Vec<Vec<Fusion>>, Stop> {
    let mut owners: BTreeMap<BondId, Vec<usize>> = BTreeMap::new();
    for (number, ring) in rings.iter().enumerate() {
        for bond in ring.bonds() {
            owners.entry(*bond).or_default().push(number);
        }
    }
    let mut fusions = vec![Vec::new(); rings.len()];
    for (number, ring) in rings.iter().enumerate() {
        for bond in ring.bonds() {
            let (first, second) = match owners.get(bond).map(Vec::as_slice) {
                Some([_]) => continue,
                Some([first, second]) => (*first, *second),
                _ => return Err(Unsure::NotFlat.into()),
            };
            if first != number {
                continue;
            }
            for (own, other) in [(first, second), (second, first)] {
                let Some(list) = fusions.get_mut(own) else {
                    continue;
                };
                let ring = RingId(other);
                if list.iter().any(|fusion: &Fusion| fusion.ring == ring) {
                    return Err(Unsure::NotFlat.into());
                }
                list.push(Fusion { bond: *bond, ring });
            }
        }
    }
    Ok(fusions)
}

/// Puts the atoms and bonds of every ring in order, so that all rings run the same way: the two
/// rings of a shared bond pass it in opposite directions.
///
/// OPSIN turns the rings again for each ring where a drawing begins, and walks around all drawings
/// with the last turn. When two turns are mirror images, it walks some drawings the wrong way.
fn turn(shop: &Workshop, rings: &[Ring], fusions: &[Vec<Fusion>]) -> Result<Vec<TurnedRing>, Stop> {
    let fewest = fusions.iter().map(Vec::len).min().unwrap_or_default();
    let first = fusions.iter().position(|list| list.len() == fewest);
    let first = first.ok_or(Unsure::NoStart)?;
    let mut turned: Vec<Option<TurnedRing>> = rings.iter().map(|_| None).collect();
    let (Some(ring), Some(shared)) = (rings.get(first), fusions.get(first)) else {
        return Err(Unsure::NoStart.into());
    };
    let is_fused = |bond| shared.iter().any(|fusion| fusion.bond == bond);
    let start = starting_bond(shop, ring.bonds(), is_fused).ok_or(Unsure::NoStart)?;
    let [from, _] = shop.bond(start).ends();
    let mut waiting = vec![(first, start, from)];
    while let Some((number, bond, atom)) = waiting.pop() {
        let (Some(ring), Some(shared)) = (rings.get(number), fusions.get(number)) else {
            continue;
        };
        if let Some(Some(done)) = turned.get(number) {
            // The bond stands right before this atom, or the rings contradict each other.
            let right = done.spot(bond).and_then(|spot| done.atom_after(spot, 0));
            if right != Some(atom) {
                return Err(Unsure::NotFlat.into());
            }
            continue;
        }
        let mut new = around(shop, ring, bond, atom).ok_or(Unsure::NotFlat)?;
        new.fusions.clone_from(shared);
        for fusion in shared {
            let spot = new.spot(fusion.bond).ok_or(Unsure::NotFlat)?;
            // The atom right before the bond in this ring stands right behind it in the other.
            let before = new.atom_after(spot, new.size() - 1);
            waiting.push((fusion.ring.0, fusion.bond, before.ok_or(Unsure::NotFlat)?));
        }
        if let Some(place) = turned.get_mut(number) {
            *place = Some(new);
        }
    }
    let all: Option<Vec<_>> = turned.into_iter().collect();
    all.ok_or(Stop::Unsure(Unsure::NotFlat))
}

/// The ring from one bond on, in the direction of one end of the bond.
fn around(shop: &Workshop, ring: &Ring, bond: BondId, atom: AtomId) -> Option<TurnedRing> {
    let mut turned = TurnedRing {
        atoms: vec![atom],
        bonds: vec![bond],
        fusions: Vec::new(),
    };
    let (mut bond, mut atom) = (bond, atom);
    while turned.bonds.len() < ring.bonds().len() {
        let mut bonds = ring.bonds().iter().copied();
        bond = bonds.find(|next| *next != bond && shop.bond(*next).ends().contains(&atom))?;
        atom = shop.bond(bond).other_end(atom);
        turned.bonds.push(bond);
        turned.atoms.push(atom);
    }
    let different: BTreeSet<_> = turned.atoms.iter().collect();
    (different.len() == turned.bonds.len()).then_some(turned)
}

/// A bond that is not shared, and if possible not beside a shared one.
fn starting_bond(
    shop: &Workshop,
    bonds: &[BondId],
    is_fused: impl Fn(BondId) -> bool,
) -> Option<BondId> {
    let shared = bonds.iter().filter(|bond| is_fused(**bond));
    let fused: BTreeSet<_> = shared.flat_map(|bond| shop.bond(*bond).ends()).collect();
    let is_free = |bond: &&BondId| {
        let ends = shop.bond(**bond).ends();
        ends.iter().all(|end| !fused.contains(end))
    };
    let free = bonds.iter().find(is_free);
    free.or_else(|| bonds.iter().find(|bond| !is_fused(**bond)))
        .copied()
}
