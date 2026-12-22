//! `3,1-benzoxazine` and `2-benzofuran`: a benzo ring on a heterocycle, FR-2.2.8.

use std::collections::BTreeSet;

use super::super::positions::{atom_at, broken};
use super::builder::{AtomOrder, FusedPart, FusedSystem, FusionName, Prefix, fuse};
use crate::budget::Budget;
use crate::fragment::atoms::{Conjugation, Valence, WorkElement};
use crate::fragment::elements::ring_priority;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// The atoms that a benzene ring shares with the ring it is fused to.
const SHARED_ATOMS: usize = 2;
/// The atoms of the benzene ring that are not shared.
const FREE_IN_BENZENE: usize = 4;

/// Lets every atom of a cycloalkane wait for a double bond. A `cyclopenta` in a fusion name has as
/// many double bonds as it can. `FusedRingBuilder.aromatiseCyclicAlkane`
pub(crate) fn conjugate(shop: &mut Workshop, ring: FragmentId) {
    for atom in shop.fragment(ring).atoms().to_vec() {
        shop.atom_mut(atom).conjugation = Conjugation::Pending;
    }
}

/// Fuses a benzene ring to the ring after it. The result is one component of the name, and it can
/// be fused to others with its new numbers. `FusedRingBuilder.benzoSpecificFusion`
pub(crate) fn fuse_benzo(
    shop: &mut Workshop,
    benzo: FragmentId,
    ring: FusedPart,
    budget: &mut Budget,
) -> Result<FusedSystem, Refusal> {
    let benzo = Prefix {
        part: FusedPart {
            ring: benzo,
            order: AtomOrder::ByNumber,
        },
        count: 1,
        bracket: None,
    };
    let name = FusionName {
        prefixes: &[benzo],
        parent: ring,
        parents: 1,
    };
    fuse(shop, &name, budget)
}

/// Whether the numbers in front of a benzo ring were those of its heteroatoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub(crate) enum HeteroatomNumbers {
    Used,
    /// One number in front of a ring with several heteroatoms is for something else.
    NotMeant,
}

/// Moves the heteroatoms of a benzo ring to the numbers in front of it. They keep their order: in
/// `3,1-benzoxazine` the 3 is for oxygen.
///
/// A name such as `4-benzofuran-2-yl`, where the number is for something else, has to be found out
/// before this. `FusedRingBuilder.setBenzoHeteroatomPositioning`
pub(crate) fn move_heteroatoms(
    shop: &mut Workshop,
    system: FragmentId,
    numbers: &[Locant],
) -> Result<HeteroatomNumbers, Refusal> {
    let atoms = shop.fragment(system).atoms().iter().copied();
    let is_heteroatom = |atom| shop.atom(atom).element != Element::CARBON;
    let old: Vec<_> = atoms.filter(|atom| is_heteroatom(*atom)).collect();
    if old.len() != numbers.len() {
        return if numbers.len() == 1 {
            Ok(HeteroatomNumbers::NotMeant)
        } else {
            Err(broken(
                "a benzo ring has not as many heteroatoms as numbers",
            ))
        };
    }
    let new = numbers
        .iter()
        .map(|number| atom_at(shop, system, number))
        .collect::<Result<Vec<_>, _>>()?;
    let places: BTreeSet<_> = new.iter().collect();
    if places.len() < new.len() {
        return Err(broken(
            "two heteroatoms of a benzo ring have the same number",
        ));
    }
    if old == new {
        return Ok(HeteroatomNumbers::Used);
    }
    for atom in old.iter().chain(&new) {
        let atom = shop.atom(*atom);
        let is_plain = atom.charge == 0 && atom.valence == Valence::Usual;
        if !is_plain || atom.bonds().len() != 2 {
            return Err(broken(
                "this heteroatom of a benzo ring cannot get another number",
            ));
        }
    }
    let elements: Vec<_> = old.iter().map(|atom| shop.atom(*atom).element).collect();
    for atom in old {
        shop.atom_mut(atom).element = Element::CARBON.into();
    }
    for (atom, element) in new.into_iter().zip(elements) {
        shop.atom_mut(atom).element = element;
    }
    Ok(HeteroatomNumbers::Used)
}

/// How the numbers of the heteroatoms fit a benzo ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub(crate) enum BenzoNumbers {
    /// As the rules want them, or in a system where this cannot be said.
    Lowest,
    /// Counted from the other end of the ring the numbers would be lower.
    OtherDirection,
    /// A heteroatom has a number of the benzene ring.
    OutsideRing,
}

/// Compares the numbers of the heteroatoms with those from the other end of their ring. All of them
/// together are as low as possible, and then oxygen comes before sulfur and nitrogen.
pub(crate) fn benzo_numbers(shop: &Workshop, system: FragmentId) -> BenzoNumbers {
    let atoms = shop.fragment(system).atoms();
    let number = |atom| {
        let label = shop.atom(atom).locants().first();
        label.and_then(|label| label.as_str().parse::<usize>().ok())
    };
    let free = atoms.iter().filter(|atom| number(**atom).is_some()).count();
    let Some(places) = free.checked_sub(FREE_IN_BENZENE) else {
        return BenzoNumbers::Lowest;
    };
    if atoms.len() != free + SHARED_ATOMS {
        return BenzoNumbers::Lowest;
    }
    let mut own: Vec<_> = atoms
        .iter()
        .filter_map(|atom| {
            let WorkElement::Known(element) = shop.atom(*atom).element else {
                return None;
            };
            Some((ring_priority(element)?, number(*atom)?))
        })
        .collect();
    if own.iter().any(|(_, number)| *number > places) {
        return BenzoNumbers::OutsideRing;
    }
    let turned = own
        .iter()
        .map(|(rank, number)| (*rank, places + 1 - number));
    let mut turned: Vec<_> = turned.collect();
    let in_order = |atoms: &mut Vec<(usize, usize)>| {
        atoms.sort_unstable();
        let mut numbers: Vec<_> = atoms.iter().map(|(_, number)| *number).collect();
        numbers.sort_unstable();
        (numbers, std::mem::take(atoms))
    };
    if in_order(&mut turned) < in_order(&mut own) {
        BenzoNumbers::OtherDirection
    } else {
        BenzoNumbers::Lowest
    }
}
