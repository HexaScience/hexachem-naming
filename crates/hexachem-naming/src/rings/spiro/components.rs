//! `spiro[cyclopentane-1,1'-indene]` and `1,1'-spirobi[indene]`: whole rings that share an atom.

use super::super::positions::{
    add_primes, atom_at, atom_at_or_primed, broken, carry_conjugation, units,
};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// Joins different rings, each one by one atom to a ring before it. Everything ends in the last
/// fragment, and the numbers of the second ring have one prime, of the third two, and so on.
///
/// `joints` has the positions between each ring and the next one: `1` and `1'` for
/// `spiro[cyclopentane-1,1'-indene]`. A forgotten prime on the second is added.
/// `ComponentProcessor.processNonIdenticalPolyCyclicSpiro`
pub(crate) fn join_different_rings(
    shop: &mut Workshop,
    rings: &[FragmentId],
    joints: &[[Locant; 2]],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    if rings.len() < 2 || rings.len() != joints.len() + 1 {
        return Err(broken(
            "a spiro system needs a pair of positions between two rings",
        ));
    }
    budget.spend(units(rings.len() * rings.len()))?;
    let pairs = rings.iter().skip(1).zip(joints);
    for (place, (ring, [first, second])) in pairs.enumerate() {
        add_primes(shop, *ring, place + 1);
        let new = if second.primes() == 0 {
            atom_at(shop, *ring, &second.with_primes(1))?
        } else {
            atom_at(shop, *ring, second)?
        };
        let mut earlier = rings.iter().take(place + 1);
        let old = earlier.find_map(|ring| shop.atom_at(*ring, first));
        let old = old.ok_or_else(|| broken(format!("no ring has the position {first}")))?;
        agree_on_element(shop, old, new)?;
        share(shop, old, new)?;
    }
    absorb_into_last(shop, rings)
}

/// Joins a ring to the one behind it by one atom each, as in `cyclohexane-1-spiro-1'-cyclopentane`,
/// the way of the rule A-42 of 1979. The numbers of the second ring get `primes` primes before
/// this, with [`prime_ring`]. `ComponentProcessor.processOldMethodPolyCyclicSpiro`
pub(crate) fn join_at(shop: &mut Workshop, old: AtomId, new: AtomId) -> Result<(), Refusal> {
    let rings = [old, new].map(|atom| shop.atom(atom).fragment());
    agree_on_element(shop, old, new)?;
    let (charge, protons) = (shop.atom(old).charge, shop.atom(old).protons);
    let target = shop.atom_mut(new);
    if charge != 0 && target.charge == 0 {
        target.add_charge(charge, protons);
    }
    share(shop, old, new)?;
    absorb_into_last(shop, &rings)
}

/// Gives the numbers of a ring as many primes more as rings stand before it.
pub(crate) fn prime_ring(shop: &mut Workshop, ring: FragmentId, primes: usize) {
    add_primes(shop, ring, primes);
}

/// Joins two or three copies of a ring by one atom, as in `1,1'-spirobi[indene]`. There is one
/// position for each copy. A forgotten prime on the second one of two is added.
/// `ComponentProcessor.processSpiroBiOrTer`
pub(crate) fn join_copies(
    shop: &mut Workshop,
    ring: FragmentId,
    positions: &[Locant],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let [first, others @ ..] = positions else {
        return Err(broken("a spiro system needs a position in each ring"));
    };
    if others.is_empty() {
        return Err(broken("a spiro system needs a position in each ring"));
    }
    let copies = copies(shop, ring, others.len(), budget)?;
    let shared = atom_at(shop, ring, first)?;
    for (copy, position) in copies.iter().zip(others) {
        let old = if others.len() == 1 {
            atom_at_or_primed(shop, *copy, position)?
        } else {
            atom_at(shop, *copy, position)?
        };
        share(shop, old, shared)?;
    }
    for copy in copies {
        shop.absorb(copy, ring)?;
    }
    Ok(())
}

/// Joins three copies of a ring in a row, as in `3,3':6',6''-dispiroter`.
/// `ComponentProcessor.processDispiroter`
pub(crate) fn join_three_in_a_row(
    shop: &mut Workshop,
    ring: FragmentId,
    joints: &[[Locant; 2]; 2],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for copy in copies(shop, ring, 2, budget)? {
        shop.absorb(copy, ring)?;
    }
    for [kept, replaced] in joints {
        let new = atom_at(shop, ring, kept)?;
        let old = atom_at(shop, ring, replaced)?;
        share(shop, old, new)?;
    }
    Ok(())
}

/// Copies of a ring, the first with one prime on its labels, the second with two.
fn copies(
    shop: &mut Workshop,
    ring: FragmentId,
    count: usize,
    budget: &mut Budget,
) -> Result<Vec<FragmentId>, Refusal> {
    (1..=count)
        .map(|primes| shop.copy_fragment(ring, primes, budget))
        .collect()
}

fn absorb_into_last(shop: &mut Workshop, rings: &[FragmentId]) -> Result<(), Refusal> {
    if let [others @ .., last] = rings {
        for ring in others {
            shop.absorb(*ring, *last)?;
        }
    }
    Ok(())
}

/// Both rings should have the same element at the shared atom. When one of them has carbon, the
/// other one counts, as in `spiro[piperidine-1,...]` with a ring that does not name the nitrogen.
fn agree_on_element(shop: &mut Workshop, old: AtomId, new: AtomId) -> Result<(), Refusal> {
    let (before, after) = (shop.atom(old).element, shop.atom(new).element);
    if before == after || before == Element::CARBON {
        return Ok(());
    }
    if after == Element::CARBON {
        shop.atom_mut(new).element = before;
        return Ok(());
    }
    Err(broken(
        "two rings have different elements at their spiro atom",
    ))
}

/// Gives the bonds of `old` to `new`.
fn share(shop: &mut Workshop, old: AtomId, new: AtomId) -> Result<(), Refusal> {
    if old == new {
        return Err(broken("a ring cannot share an atom with itself"));
    }
    carry_conjugation(shop, old, new);
    shop.take_place_of(new, old)
}

#[cfg(test)]
mod tests {
    use super::super::super::samples::{
        assert_skeleton, atom, budget, draw_numbered, draw_ring, element,
    };
    use super::*;

    fn locants<const N: usize>(texts: [&str; N]) -> [Locant; N] {
        texts.map(Locant::from_normal)
    }

    const INDENE_SPIRO: &str =
        "InChI=1S/C13H14/c1-2-6-12-11(5-1)7-10-13(12)8-3-4-9-13/h1-2,5-7,10H,3-4,8-9H2";

    /// `spiro[cyclopentane-1,1'-indene]`, `2'H-indene-2-spiro-1'-cyclopentane` and
    /// `dispiro[fluorene-9,1'-cyclohexane-4',1''-indene]` of `spiro.txt`.
    #[test]
    fn different_rings_share_an_atom() {
        for second in ["1'", "1"] {
            let mut shop = Workshop::default();
            let ring = draw_numbered(&mut shop, "C1CCCC1");
            let indene = draw_ring(&mut shop, "[cH2]1ccc2ccccc12");
            let joint = [locants(["1", second])];
            join_different_rings(&mut shop, &[ring, indene], &joint, &mut budget()).unwrap();
            assert_skeleton(&shop, indene, INDENE_SPIRO);
            // The first ring has no prime.
            assert!(shop.atom_at(indene, &Locant::from_normal("3")).is_some());
            assert!(shop.atom_at(indene, &Locant::from_normal("7a'")).is_some());
        }
        let mut shop = Workshop::default();
        let fluorene = draw_ring(&mut shop, "c1cccc2c3ccccc3[cH2]c12");
        let hexane = draw_numbered(&mut shop, "C1CCCCC1");
        let indene = draw_ring(&mut shop, "[cH2]1ccc2ccccc12");
        let joints = [locants(["9", "1'"]), locants(["4'", "1''"])];
        let rings = [fluorene, hexane, indene];
        join_different_rings(&mut shop, &rings, &joints, &mut budget()).unwrap();
        let expected = "InChI=1/C26H22/c1-4-10-22-19(7-1)13-14-25(22)15-17-26(18-16-25)23-11-5-2-8-20(23)21-9-3-6-12-24(21)26/h1-14H,15-18H2";
        assert_skeleton(&shop, indene, expected);
    }

    #[test]
    fn the_shared_atom_has_one_element() {
        let mut shop = Workshop::default();
        let piperidine = draw_numbered(&mut shop, "N1CCCCC1");
        let ring = draw_numbered(&mut shop, "C1CCCC1");
        let joint = [locants(["1", "1'"])];
        join_different_rings(&mut shop, &[piperidine, ring], &joint, &mut budget()).unwrap();
        assert_eq!(element(&shop, atom(&shop, ring, "1'")), "N");
        let first = draw_numbered(&mut shop, "N1CCCCC1");
        let second = draw_numbered(&mut shop, "O1CCCC1");
        let joined = join_different_rings(&mut shop, &[first, second], &joint, &mut budget());
        joined.unwrap_err();
    }

    /// `1,1'-spirobiindene` of `spiro.txt`.
    #[test]
    fn copies_share_an_atom() {
        let expected =
            "InChI=1S/C17H12/c1-3-7-15-13(5-1)9-11-17(15)12-10-14-6-2-4-8-16(14)17/h1-12H";
        for second in ["1", "1'"] {
            let mut shop = Workshop::default();
            let indene = draw_ring(&mut shop, "[cH2]1ccc2ccccc12");
            let positions = locants(["1", second]);
            join_copies(&mut shop, indene, &positions, &mut budget()).unwrap();
            assert_skeleton(&shop, indene, expected);
        }
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, "C1CCCC1");
        let positions = locants(["1", "9'"]);
        join_copies(&mut shop, ring, &positions, &mut budget()).unwrap_err();
        join_copies(&mut shop, ring, &positions[..1], &mut budget()).unwrap_err();
    }

    /// `cyclohexanespirocyclopentane` of `spiro.txt`, and three cyclohexanes in a row, which are
    /// `dispiro[5.2.5^9.2^6]hexadecane`.
    #[test]
    fn rings_are_joined_in_a_row() {
        let mut shop = Workshop::default();
        let first = draw_numbered(&mut shop, "C1CCCCC1");
        let second = draw_numbered(&mut shop, "C1CCCC1");
        prime_ring(&mut shop, second, 1);
        let atoms = (atom(&shop, first, "1"), atom(&shop, second, "1'"));
        join_at(&mut shop, atoms.0, atoms.1).unwrap();
        let expected = "InChI=1S/C10H18/c1-2-6-10(7-3-1)8-4-5-9-10/h1-9H2";
        assert_skeleton(&shop, second, expected);
        let ring = draw_numbered(&mut shop, "C1CCCCC1");
        let joints = [locants(["1", "1'"]), locants(["4'", "1''"])];
        join_three_in_a_row(&mut shop, ring, &joints, &mut budget()).unwrap();
        let expected = "InChI=1S/C16H28/c1-3-7-15(8-4-1)11-13-16(14-12-15)9-5-2-6-10-16/h1-14H2";
        assert_skeleton(&shop, ring, expected);
    }
}
