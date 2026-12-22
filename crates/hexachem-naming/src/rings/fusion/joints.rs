//! Two rings that get their common atoms and bonds.

use std::collections::BTreeMap;

use super::super::positions::{broken, carry_conjugation};
use crate::fragment::atoms::{AtomId, BondId};
use crate::fragment::workshop::Workshop;
use crate::reading::Refusal;

/// More bonds than an atom of any ring system has. A name can fuse hundreds of rings at the same
/// two atoms, and to number them all takes long.
const MOST_BONDS: usize = 6;

/// The atoms that were replaced by an atom of another ring.
#[derive(Debug, Default)]
pub(super) struct Joints(BTreeMap<AtomId, AtomId>);

impl Joints {
    /// The atom that stands for an atom now.
    pub(super) fn current(&self, atom: AtomId) -> AtomId {
        let mut atom = atom;
        // An atom is removed when another one replaces it, so this ends.
        while let Some(new) = self.0.get(&atom) {
            atom = *new;
        }
        atom
    }

    /// Lets the atoms of a parent take the place of those of a child, one by one. The bonds along
    /// them are the same in both rings.
    ///
    /// OPSIN compares the elements only. A bond that both rings have elsewhere is refused here,
    /// where OPSIN draws it twice. `FusedRingBuilder.fuseRings`
    pub(super) fn fuse(
        &mut self,
        shop: &mut Workshop,
        child: &[AtomId],
        parent: &[AtomId],
    ) -> Result<(), Refusal> {
        if child.len() != parent.len() {
            return Err(broken(format!(
                "a fusion needs {} atoms in one ring and {} in the other",
                child.len(),
                parent.len()
            )));
        }
        // An atom can be used twice, as in cyclopenta[1,2-b:5,1-b']bis[1,4]oxathiine.
        let [child, parent] = [child, parent].map(|atoms| {
            atoms
                .iter()
                .map(|atom| self.current(*atom))
                .collect::<Vec<_>>()
        });
        let pairs = || child.iter().copied().zip(parent.iter().copied());
        if pairs().any(|(old, new)| shop.atom(old).element != shop.atom(new).element) {
            return Err(broken("a heteroatom at a fusion has to be in both rings"));
        }
        let own = edges(shop, &child)?;
        let kept = edges(shop, &parent)?;
        for bond in own {
            if !kept.contains(&bond) {
                shop.remove_bond(bond);
            }
        }
        for (old, new) in pairs() {
            if old == new {
                continue;
            }
            if !shop.holds(old) || !shop.holds(new) {
                return Err(broken("a fusion uses the same atom twice"));
            }
            carry_conjugation(shop, old, new);
            shop.take_place_of(new, old)?;
            if shop.atom(new).bonds().len() > MOST_BONDS {
                return Err(broken("a fusion joins too many rings at one atom"));
            }
            self.0.insert(old, new);
        }
        Ok(())
    }
}

/// The bonds between atoms in a row.
fn edges(shop: &Workshop, atoms: &[AtomId]) -> Result<Vec<BondId>, Refusal> {
    let pairs = atoms.iter().zip(atoms.iter().skip(1));
    let bond = |(atom, next): (&AtomId, &AtomId)| shop.bond_between(*atom, *next);
    let missing = || broken("the positions of a fusion are not bound to each other");
    pairs.map(|pair| bond(pair).ok_or_else(missing)).collect()
}
