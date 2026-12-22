//! `3,1-benzoxazine` and `2-benzofuran`: a benzo ring on a heterocycle, FR-2.2.8.

use std::collections::BTreeSet;

use super::super::positions::{atom_at, broken};
use super::builder::{AtomOrder, FusedPart, FusedSystem, FusionName, Prefix, fuse};
use crate::budget::Budget;
use crate::fragment::atoms::{Conjugation, Valence};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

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
