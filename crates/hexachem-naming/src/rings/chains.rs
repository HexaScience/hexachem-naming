//! Chains that become rings.

use super::positions::{broken, units};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// Joins the ends of a chain, as in `cyclohexane` or `cyclotrisiloxane`.
/// `ComponentGenerator.processCyclisedChain`
pub(crate) fn close_chain(
    shop: &mut Workshop,
    chain: FragmentId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let atoms = straight_chain(shop, chain, budget)?;
    let (Some(first), Some(last)) = (atoms.first(), atoms.last()) else {
        return Err(broken("a ring needs a chain"));
    };
    if atoms.len() < 3 {
        return Err(broken("a ring needs at least three atoms"));
    }
    shop.add_bond(*first, *last, BondOrder::Single)?;
    Ok(())
}

/// The atoms of a chain without branches, whose bonds are all single and lead from each atom to the
/// next one of the list.
pub(super) fn straight_chain(
    shop: &Workshop,
    chain: FragmentId,
    budget: &mut Budget,
) -> Result<Vec<AtomId>, Refusal> {
    let fragment = shop.fragment(chain);
    let atoms = fragment.atoms().to_vec();
    budget.spend(units(atoms.len()))?;
    let pairs = atoms.iter().zip(atoms.iter().skip(1));
    let is_straight = fragment.bonds().len() + 1 == atoms.len()
        && fragment.links().is_empty()
        && pairs.into_iter().all(|(atom, next)| {
            let bond = shop.bond_between(*atom, *next);
            bond.is_some_and(|bond| shop.bond(bond).order == BondOrder::Single)
        });
    if is_straight {
        Ok(atoms)
    } else {
        Err(broken("only a straight chain can become a ring system"))
    }
}

/// The atoms of a straight chain after all its bonds were cut.
pub(super) fn loose_atoms(
    shop: &mut Workshop,
    chain: FragmentId,
    budget: &mut Budget,
) -> Result<Vec<AtomId>, Refusal> {
    let atoms = straight_chain(shop, chain, budget)?;
    for bond in shop.fragment(chain).bonds().to_vec() {
        shop.remove_bond(bond);
    }
    Ok(atoms)
}

#[cfg(test)]
mod tests {
    use super::super::samples::{assert_skeleton, budget, chain, draw};
    use super::*;

    #[test]
    fn the_ends_of_a_chain_are_joined() {
        let mut shop = Workshop::default();
        let ring = chain(&mut shop, 6);
        close_chain(&mut shop, ring, &mut budget()).unwrap();
        assert_skeleton(&shop, ring, "InChI=1S/C6H12/c1-2-4-6-5-3-1/h1-6H2");
        // cyclotrisiloxane
        let ring = draw(&mut shop, "[SiH2]O[SiH2]O[SiH2]O");
        close_chain(&mut shop, ring, &mut budget()).unwrap();
        assert_eq!(shop.fragment(ring).bonds().len(), 6);
    }

    #[test]
    fn a_ring_needs_a_straight_chain_of_three() {
        let mut shop = Workshop::default();
        for text in ["CC", "C", "CC(C)C", "C1CC1", "C=CC"] {
            let chain = draw(&mut shop, text);
            assert!(
                close_chain(&mut shop, chain, &mut budget()).is_err(),
                "{text}"
            );
        }
    }
}
