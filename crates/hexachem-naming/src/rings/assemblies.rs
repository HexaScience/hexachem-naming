//! The same ring several times in a row, as in `2,2'-bipyridine`.

use super::positions::{atom_at, atom_at_or_primed, broken, number, units};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// Joins copies of a ring. Each pair of positions joins one more copy, so `1,1':4',1''` makes three
/// rings. The copies have one prime, two primes and so on, and every numbered atom also gets a
/// label such as `3^4` for `4''`.
///
/// Without a pair of positions the caller chooses the atoms and calls [`join_pair`].
/// `ComponentProcessor.processRingAssemblies`
pub(crate) fn join_copies(
    shop: &mut Workshop,
    ring: FragmentId,
    joints: &[[Locant; 2]],
    order: BondOrder,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let copies = (1..=joints.len())
        .map(|primes| shop.copy_fragment(ring, primes, budget))
        .collect::<Result<Vec<_>, _>>()?;
    for (copy, [first, second]) in copies.into_iter().zip(joints) {
        let on_ring = atom_at(shop, ring, first)?;
        let on_copy = if joints.len() == 1 {
            atom_at_or_primed(shop, copy, second)?
        } else {
            atom_at(shop, copy, second)?
        };
        join(shop, on_copy, on_ring, order)?;
    }
    add_superscripts(shop, ring, budget)
}

/// Joins a ring and one copy by the same atom of both, as in `bicyclohexyl`, where the suffix says
/// which one.
pub(crate) fn join_pair(
    shop: &mut Workshop,
    atom: AtomId,
    order: BondOrder,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let ring = shop.atom(atom).fragment();
    let copies = shop.copy_together(&[(ring, 1)], budget)?;
    let copy = copies.atom(atom);
    let copy = copy.ok_or_else(|| broken("a ring was not copied"))?;
    join(shop, copy, atom, order)?;
    add_superscripts(shop, ring, budget)
}

/// Adds a copy to the rings. Each ring keeps its double bonds and its indicated hydrogen, so
/// `2,2'-bipyrrole` has two rings with NH. OPSIN forgets the hydrogen of the copy and may put a
/// double bond between the rings.
fn join(
    shop: &mut Workshop,
    on_copy: AtomId,
    on_ring: AtomId,
    order: BondOrder,
) -> Result<(), Refusal> {
    let copy = shop.atom(on_copy).fragment();
    let hydrogens = shop.fragment(copy).indicated_hydrogens.clone();
    let bond = shop.absorb_with_bond(on_copy, on_ring, order)?;
    shop.bond_mut(bond).joins_rings = true;
    let ring = shop.atom(on_ring).fragment();
    shop.fragment_mut(ring)
        .indicated_hydrogens
        .extend(hydrogens);
    Ok(())
}

/// The pairs of positions for `p-terphenyl` and the like: each ring is joined at 1 to the position
/// of the ring before it, and the first two at 1.
pub(crate) fn row_of_rings(position: &Locant, rings: usize) -> Vec<[Locant; 2]> {
    let one = Locant::from_normal("1");
    let joint = |copy: usize| {
        let before = if copy == 1 { &one } else { position };
        [before.with_primes(copy - 1), one.with_primes(copy)]
    };
    (1..rings).map(joint).collect()
}

/// Reads `2^4`, the position 4 in the second ring, as `4'`. Any other label stays.
/// `convertSuperscriptRingAssemblyLocants`
pub(crate) fn from_superscript(position: &Locant) -> Result<Locant, Refusal> {
    let Some((ring, own)) = position.as_str().split_once('^') else {
        return Ok(position.clone());
    };
    let own = Locant::from_normal(own);
    let ring = number(ring)?;
    if ring == 0 || own.primes() > 0 {
        return Err(broken(format!(
            "{position} is no position of a ring in a row"
        )));
    }
    Ok(own.with_primes(ring - 1))
}

/// `addSuperscriptLocantsToRingAssembly`
fn add_superscripts(
    shop: &mut Workshop,
    ring: FragmentId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(units(shop.fragment(ring).atoms().len()))?;
    for atom in shop.fragment(ring).atoms().to_vec() {
        let labels = shop.atom(atom).locants().iter();
        let numbers = labels.filter(|label| label.ring_place().is_some());
        let new: Vec<_> = numbers
            .map(|label| format!("{}^{}", label.primes() + 1, label.base()))
            .collect();
        for label in new {
            shop.add_locant(atom, Locant::from_normal(&label));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::samples::{assert_skeleton, atom, budget, draw_numbered};
    use super::*;

    fn joints(texts: &[[&str; 2]]) -> Vec<[Locant; 2]> {
        texts
            .iter()
            .map(|pair| pair.map(Locant::from_normal))
            .collect()
    }

    #[test]
    fn two_rings_are_joined_at_their_positions() {
        for second in ["2'", "2"] {
            let mut shop = Workshop::default();
            let ring = draw_numbered(&mut shop, "n1ccccc1");
            let pair = joints(&[["2", second]]);
            join_copies(&mut shop, ring, &pair, BondOrder::Single, &mut budget()).unwrap();
            // 2,2'-bipyridine
            let expected = "InChI=1S/C10H8N2/c1-3-7-11-9(5-1)10-6-2-4-8-12-10/h1-8H";
            assert_skeleton(&shop, ring, expected);
            assert_eq!(atom(&shop, ring, "4'"), atom(&shop, ring, "2^4"));
            assert_eq!(atom(&shop, ring, "4"), atom(&shop, ring, "1^4"));
        }
    }

    #[test]
    fn three_rings_stand_in_a_row() {
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, "c1ccccc1");
        let row = row_of_rings(&Locant::from_normal("4"), 3);
        assert_eq!(row, joints(&[["1", "1'"], ["4'", "1''"]]));
        join_copies(&mut shop, ring, &row, BondOrder::Single, &mut budget()).unwrap();
        // 1,1':4',1''-terphenyl
        let expected =
            "InChI=1S/C18H14/c1-3-7-15(8-4-1)17-11-13-18(14-12-17)16-9-5-2-6-10-16/h1-14H";
        assert_skeleton(&shop, ring, expected);
    }

    #[test]
    fn the_same_atom_joins_two_rings() {
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, "C1CCCCC1");
        let one = atom(&shop, ring, "1");
        join_pair(&mut shop, one, BondOrder::Double, &mut budget()).unwrap();
        let other = atom(&shop, ring, "1'");
        let bond = shop.bond_between(one, other).unwrap();
        assert_eq!(shop.bond(bond).order, BondOrder::Double);
    }

    #[test]
    fn a_superscript_names_the_ring() {
        let read = |text| from_superscript(&Locant::from_normal(text));
        assert_eq!(read("1^1"), Ok(Locant::from_normal("1")));
        assert_eq!(read("3^2a"), Ok(Locant::from_normal("2a''")));
        assert_eq!(read("4'"), Ok(Locant::from_normal("4'")));
        read("0^1").unwrap_err();
    }
}
