//! A ring system that is fused to others, as it was before the first fusion.

use super::super::positions::{broken, units};
use super::bracket::Sides;
use super::builder::{AtomOrder, FusedPart};
use super::joints::Joints;
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// The atoms and the labels of a component.
///
/// The labels in the workshop are gone, since the whole system gets new ones. An atom that another
/// one replaced is still named here; [`Joints::current`] gives the other one.
#[derive(Debug, Clone)]
pub(super) struct Component {
    pub(super) fragment: FragmentId,
    /// The atoms on the outside, in the order of their numbers.
    outline: Vec<AtomId>,
    labels: Vec<(AtomId, Vec<Locant>)>,
}

/// Where a search for free bonds begins.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SearchFrom {
    /// The lowest numbers, for the component in front.
    Start,
    /// The last sides, so that the atom 1 of the parent keeps its place.
    End,
}

/// A row of atoms that a name does not give.
#[derive(Debug)]
pub(super) struct FreeRow {
    pub(super) atoms: Vec<AtomId>,
    /// Whether another row is free and could give another ring system.
    pub(super) is_assumed: bool,
}

impl Component {
    pub(super) fn read(
        shop: &mut Workshop,
        part: FusedPart,
        budget: &mut Budget,
    ) -> Result<Self, Refusal> {
        let FusedPart { ring, order } = part;
        shop.find_ring_atoms(ring, budget)?;
        if order == AtomOrder::ByNumber {
            shop.sort_by_locant(ring);
        }
        let atoms = shop.fragment(ring).atoms().to_vec();
        budget.spend(units(atoms.len()))?;
        if atoms.is_empty() || !atoms.iter().all(|atom| shop.atom(*atom).in_ring) {
            return Err(broken("only rings can be fused"));
        }
        let labels: Vec<_> = atoms
            .iter()
            .map(|atom| (*atom, shop.atom(*atom).locants().to_vec()))
            .collect();
        // A ring system that could not be numbered has no labels and no order.
        if labels.first().is_none_or(|(_, labels)| labels.is_empty()) {
            return Err(broken(
                "a ring system without certain numbers cannot be fused",
            ));
        }
        for atom in &atoms {
            shop.remove_locants(*atom, |_| true);
        }
        Ok(Self {
            fragment: ring,
            outline: outline(shop, &atoms)?,
            labels,
        })
    }

    /// Another ring with the same labels, for `difuro`.
    pub(super) fn copy(&self, shop: &mut Workshop, budget: &mut Budget) -> Result<Self, Refusal> {
        let copies = shop.copy_together(&[(self.fragment, 0)], budget)?;
        let missing = || broken("a ring was not copied");
        let copy = |atom: &AtomId| copies.atom(*atom).ok_or_else(missing);
        let labels = self.labels.iter();
        Ok(Self {
            fragment: copies.fragment(self.fragment).ok_or_else(missing)?,
            outline: self.outline.iter().map(copy).collect::<Result<_, _>>()?,
            labels: labels
                .map(|(atom, labels)| Ok((copy(atom)?, labels.clone())))
                .collect::<Result<_, Refusal>>()?,
        })
    }

    /// `FusedRingBuilder.relabelAccordingToFusionLevel`
    pub(super) fn add_primes(&mut self, primes: usize) {
        for (_, labels) in &mut self.labels {
            for label in labels {
                if label.is_numeric() {
                    *label = label.with_primes(label.primes() + primes);
                }
            }
        }
    }

    /// The place of a label on the outside.
    fn place(&self, label: &Locant) -> Result<usize, Refusal> {
        let mut atoms = self.labels.iter();
        let atom = atoms.find(|(_, labels)| labels.contains(label));
        let atom = atom.ok_or_else(|| broken(format!("a fused ring has no position {label}")))?;
        let place = self.outline.iter().position(|own| *own == atom.0);
        place.ok_or_else(|| broken(format!("{label} is inside its ring system")))
    }

    /// The atoms from the first number to the last one, along the outside and through the numbers
    /// between them. Without an expected count, the shorter way counts.
    /// `FusedRingBuilder.determineAtomsToFuse`
    pub(super) fn between(
        &self,
        numbers: &[Locant],
        expected: Option<usize>,
    ) -> Result<Vec<AtomId>, Refusal> {
        let places = numbers
            .iter()
            .map(|number| self.place(number))
            .collect::<Result<Vec<_>, _>>()?;
        let (Some(first), Some(last)) = (places.first(), places.last()) else {
            return Err(broken("a fusion needs two positions"));
        };
        let size = self.outline.len();
        let steps = (last + size - first) % size;
        let up: Vec<_> = (0..=steps).map(|step| (first + step) % size).collect();
        let down: Vec<_> = (0..=(size - steps) % size)
            .map(|step| (first + size - step) % size)
            .collect();
        let fits = |way: &Vec<usize>| {
            expected.is_none_or(|count| way.len() == count)
                && places.iter().all(|place| way.contains(place))
        };
        let mut ways: Vec<_> = [up, down].into_iter().filter(fits).collect();
        ways.sort_by_key(Vec::len);
        let way = match ways.as_slice() {
            [way] => way,
            [way, other] if way.len() < other.len() => way,
            [_, _] => {
                return Err(broken(
                    "two ways lead around a ring from one position to another",
                ));
            }
            _ => return Err(broken("the positions of a fusion are not in a row")),
        };
        if way.len() < 2 {
            return Err(broken("rings are fused by bonds, not by one atom"));
        }
        let atoms = way.iter().filter_map(|place| self.outline.get(*place));
        Ok(atoms.copied().collect())
    }

    /// The atoms at sides that letters name.
    pub(super) fn at_sides(&self, sides: Sides) -> Result<Vec<AtomId>, Refusal> {
        let Sides { first, count } = sides;
        if first + count > self.outline.len() {
            return Err(broken("a parent ring has fewer sides than the letters say"));
        }
        let atoms = self.outline.iter().cycle().skip(first).take(count + 1);
        Ok(atoms.copied().collect())
    }

    /// A row of carbon atoms that no other ring uses, for a name that does not say which bond is
    /// fused. `findPossibleNumericalLocants` and `findPossibleLetterLocants`
    pub(super) fn free_row(
        &self,
        shop: &Workshop,
        joints: &Joints,
        bonds: usize,
        from: SearchFrom,
        budget: &mut Budget,
    ) -> Result<FreeRow, Refusal> {
        let size = self.outline.len();
        budget.spend(units(size * (bonds + 1)))?;
        let row = |start: usize| -> Vec<AtomId> {
            let atoms = self.outline.iter().cycle().skip(start).take(bonds + 1);
            atoms.map(|atom| joints.current(*atom)).collect()
        };
        let is_free = |row: &Vec<AtomId>| {
            let pairs = row.iter().zip(row.iter().skip(1));
            row.iter().all(|atom| {
                let atom = shop.atom(*atom);
                atom.element == Element::CARBON && atom.bonds().len() == 2
            }) && pairs
                .into_iter()
                .all(|(atom, next)| shop.bond_between(*atom, *next).is_some())
        };
        let mut starts: Vec<_> = (0..size).collect();
        if from == SearchFrom::End {
            // The rows that go around the end come last.
            let around = starts.split_off(size.saturating_sub(bonds));
            starts.reverse();
            starts.extend(around.into_iter().rev());
        }
        let mut rows = starts.into_iter().map(row).filter(is_free);
        let Some(atoms) = rows.next().filter(|_| bonds < size) else {
            return Err(broken(
                "no free bond is left for a fusion without positions",
            ));
        };
        let is_assumed = rows.next().is_some() && !self.is_uniform(shop, joints);
        Ok(FreeRow { atoms, is_assumed })
    }

    /// Whether every atom is like the others, so that a position says nothing.
    /// `FragmentTools.allAtomsInRingAreIdentical`
    pub(super) fn is_uniform(&self, shop: &Workshop, joints: &Joints) -> bool {
        let mut kinds = self.labels.iter().map(|(atom, _)| {
            let atom = shop.atom(joints.current(*atom));
            (atom.element, atom.conjugation, atom.bonds().len())
        });
        let first = kinds.next();
        kinds.all(|kind| Some(kind) == first)
    }
}

/// The atoms from the first one to the last one that is bound to it, in the order of the numbers.
/// The atoms inside come after it. `FusedRingBuilder.getPeripheralAtoms`
fn outline(shop: &Workshop, atoms: &[AtomId]) -> Result<Vec<AtomId>, Refusal> {
    let first = atoms.first().copied();
    let bound = |(place, atom): (usize, &AtomId)| {
        let is_bound = first.is_some_and(|first| shop.bond_between(first, *atom).is_some());
        (is_bound && place > 1).then_some(place)
    };
    let last = atoms.iter().enumerate().find_map(bound);
    let outline = last.and_then(|last| atoms.get(..=last));
    let outline = outline.ok_or_else(|| broken("a fused ring is not closed"))?;
    Ok(outline.to_vec())
}
