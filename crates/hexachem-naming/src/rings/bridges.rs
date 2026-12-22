//! Bridges over a ring system, as `methano` in `1,4-methanonaphthalene`.

use std::cmp::Reverse;

use super::positions::{atom_at, broken, units};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::{FragmentId, OpenEnd};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// A bridge that stands on a ring system.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Bridge {
    atoms: Vec<AtomId>,
    /// The ring atom at the first and at the last atom of the bridge.
    bridgeheads: [AtomId; 2],
}

/// The atoms at the two positions in front of a bridge.
pub(crate) fn bridgeheads(
    shop: &Workshop,
    ring: FragmentId,
    positions: &[Locant; 2],
) -> Result<[AtomId; 2], Refusal> {
    let [first, second] = positions;
    Ok([atom_at(shop, ring, first)?, atom_at(shop, ring, second)?])
}

/// Joins the two open ends of a bridge to two atoms of a ring system, and merges the two
/// fragments. Call [`number_bridges`] after the last one.
///
/// A bridge such as `metheno` waits for a double bond, and either end can have it. Over an atom
/// that waits for none, the second end takes it. `StructureBuildingMethods.formEpoxide`
pub(crate) fn add_bridge(
    shop: &mut Workshop,
    bridge: FragmentId,
    bridgeheads: [AtomId; 2],
) -> Result<Bridge, Refusal> {
    let [first, second] = bridgeheads;
    if first == second {
        return Err(broken("a bridge needs two different atoms"));
    }
    let ring = shop.atom(first).fragment();
    if shop.atom(second).fragment() != ring || ring == bridge {
        return Err(broken("the ends of a bridge stand on one ring system"));
    }
    let atoms = shop.fragment(bridge).atoms().to_vec();
    let ends = std::mem::take(&mut shop.fragment_mut(bridge).open_ends);
    let [start, end]: [OpenEnd; 2] = ends
        .try_into()
        .map_err(|ends: Vec<_>| broken(format!("a bridge has two ends, not {}", ends.len())))?;
    shop.add_bond(start.atom, first, start.order)?;
    let waits = |atom| shop.atom(atom).conjugation == Conjugation::Pending;
    let order = if waits(end.atom) && !waits(second) {
        BondOrder::Double
    } else {
        end.order
    };
    shop.add_bond(end.atom, second, order)?;
    shop.absorb(bridge, ring)?;
    Ok(Bridge { atoms, bridgeheads })
}

/// Gives the atoms of all bridges the numbers after the last one of the ring system, FR-8.6: the
/// bridge with the highest bridgehead comes first, and each one starts at its higher bridgehead.
///
/// OPSIN keeps the order of the name when two bridges have the same highest bridgehead. No rule
/// here says so, so these two and the ones after them get no numbers.
/// `ComponentProcessor.processFusedRingBridges`
pub(crate) fn number_bridges(
    shop: &mut Workshop,
    ring: FragmentId,
    bridges: &[Bridge],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    budget.spend(units(shop.fragment(ring).atoms().len()))?;
    remove_second_numbers(shop, ring);
    let size = shop.fragment(ring).atoms().len();
    let mut last = (1..=size)
        .take_while(|number| shop.atom_at(ring, &numbered(*number)).is_some())
        .count();
    let place = |atom| {
        let locants = shop.atom(atom).locants();
        locants.iter().find_map(Locant::ring_place)
    };
    let mut sorted: Vec<_> = bridges
        .iter()
        .map(|bridge| (bridge.bridgeheads.map(place), bridge))
        .collect();
    sorted.sort_by_key(|(places, _)| Reverse(places.iter().max().copied()));
    let highest: Vec<_> = sorted
        .iter()
        .map(|(places, _)| places.iter().max().copied().flatten())
        .collect();
    for (rank, (places, bridge)) in sorted.iter().enumerate() {
        let own = highest.get(rank).copied().flatten();
        if own.is_none() || highest.get(rank + 1).copied().flatten() == own {
            break;
        }
        let [first, second] = places;
        let mut atoms = bridge.atoms.clone();
        if first < second {
            atoms.reverse();
        }
        for atom in atoms {
            last += 1;
            shop.add_locant(atom, numbered(last));
        }
    }
    Ok(())
}

fn numbered(number: usize) -> Locant {
    Locant::from_normal(&number.to_string())
}

/// Takes the number 8 from the atom 7a of a pyrrolizine. It is common in papers, and the first atom
/// of a bridge needs it.
fn remove_second_numbers(shop: &mut Workshop, ring: FragmentId) {
    for atom in shop.fragment(ring).atoms().to_vec() {
        let mut numbers = shop.atom(atom).locants().iter();
        let Some(first) = numbers.find(|label| label.is_numeric()).cloned() else {
            continue;
        };
        if first
            .base()
            .ends_with(|last: char| last.is_ascii_lowercase())
        {
            shop.remove_locants(atom, |label| label.is_numeric() && *label != first);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::{
        assert_skeleton, atom, budget, draw, draw_labelled, draw_ring, first_label,
    };
    use super::*;

    fn over(shop: &mut Workshop, ring: FragmentId, text: &str, positions: [&str; 2]) -> Bridge {
        let bridge = draw(shop, text);
        let positions = positions.map(Locant::from_normal);
        let ends = bridgeheads(shop, ring, &positions).unwrap();
        add_bridge(shop, bridge, ends).unwrap()
    }

    /// `1,4:5,8-dimethanonaphthalene`, `9H-9,10-ethanoacridine` and `4a,8a-propanoquinoline` of
    /// `fusedRings.txt`.
    #[test]
    fn bridges_of_opsin() {
        let mut shop = Workshop::default();
        let naphthalene = draw_ring(&mut shop, "c1cccc2ccccc12");
        let first = over(&mut shop, naphthalene, "-C-", ["1", "4"]);
        let second = over(&mut shop, naphthalene, "-C-", ["5", "8"]);
        let expected = "InChI=1S/C12H8/c1-2-8-5-7(1)11-9-3-4-10(6-9)12(8)11/h1-4H,5-6H2";
        assert_skeleton(&shop, naphthalene, expected);
        // FR-8.6: 9 stands over 5 and 8, 10 over 1 and 4.
        number_bridges(&mut shop, naphthalene, &[first, second], &mut budget()).unwrap();
        let bridge = atom(&shop, naphthalene, "9");
        let mut heads: Vec<_> = shop
            .neighbours(bridge)
            .map(|atom| first_label(&shop, atom))
            .collect();
        heads.sort_unstable();
        assert_eq!(heads, ["5", "8"]);
        let quinoline = draw_ring(&mut shop, "n1cccc2ccccc12");
        over(&mut shop, quinoline, "-CCC-", ["4a", "8a"]);
        let expected =
            "InChI=1S/C12H13N/c1-2-8-12-9-3-6-11(12,5-1)7-4-10-13-12/h1-2,4-5,7-8,10H,3,6,9H2";
        assert_skeleton(&shop, quinoline, expected);
    }

    /// `8-methylhexahydro-1H-1,5-ethanopyrrolizine` and the same name with 9 in `fusedRings.txt`:
    /// 8 stands beside 5 and 9 beside 1.
    #[test]
    fn a_bridge_starts_at_its_higher_end() {
        for positions in [["1", "5"], ["5", "1"]] {
            let mut shop = Workshop::default();
            let labels = "1/2/3/4/5/6/7/7a,8";
            let ring = draw_labelled(&mut shop, "[cH2]1ccn2cccc12", labels);
            let bridge = over(&mut shop, ring, "-CC-", positions);
            number_bridges(&mut shop, ring, &[bridge], &mut budget()).unwrap();
            for (label, neighbour) in [("8", "5"), ("9", "1"), ("8", "9")] {
                let [first, second] = [label, neighbour].map(|label| atom(&shop, ring, label));
                assert!(shop.bond_between(first, second).is_some(), "{label}");
            }
        }
    }

    /// `6,13-ethano-6,13-methanodibenzo[b,g][1,6]diazecine` has two bridges over the same atoms.
    #[test]
    fn bridges_over_the_same_atoms_have_no_numbers() {
        let mut shop = Workshop::default();
        let ring = draw_ring(&mut shop, "c1cccc2ccccc12");
        let first = over(&mut shop, ring, "-CC-", ["1", "4"]);
        let second = over(&mut shop, ring, "-C-", ["1", "4"]);
        number_bridges(&mut shop, ring, &[first, second], &mut budget()).unwrap();
        assert!(shop.atom_at(ring, &numbered(8)).is_some());
        assert_eq!(shop.atom_at(ring, &numbered(9)), None);
    }

    #[test]
    fn a_bridge_needs_two_atoms_and_two_ends() {
        let mut shop = Workshop::default();
        let ring = draw_ring(&mut shop, "c1cccc2ccccc12");
        let one = atom(&shop, ring, "1");
        let four = atom(&shop, ring, "4");
        let bridge = draw(&mut shop, "-C-");
        add_bridge(&mut shop, bridge, [one, one]).unwrap_err();
        let bridge = draw(&mut shop, "C-");
        add_bridge(&mut shop, bridge, [one, four]).unwrap_err();
    }

    /// `1,4-azenocyclohexane` of `fusedRings.txt`: over a saturated ring the bridge holds its own
    /// double bond.
    #[test]
    fn a_conjugated_bridge_keeps_its_double_bond() {
        let mut shop = Workshop::default();
        let ring = draw_labelled(&mut shop, "C1CCCCC1", "1/2/3/4/5/6");
        over(&mut shop, ring, "-n-", ["1", "4"]);
        let four = atom(&shop, ring, "4");
        let bonds = shop.atom(four).bonds().iter();
        let double = bonds.filter(|bond| shop.bond(**bond).order == BondOrder::Double);
        assert_eq!(double.count(), 1);
    }
}
