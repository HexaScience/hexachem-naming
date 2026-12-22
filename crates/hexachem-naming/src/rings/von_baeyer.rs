//! `bicyclo[2.2.1]heptane`: the descriptor of von Baeyer.

use std::cmp::Reverse;

use super::chains::loose_atoms;
use super::positions::{broken, inside_brackets, number, units};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// A bridge between two atoms of the main ring or of other bridges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct SecondaryBridge {
    length: usize,
    /// The numbers of the atoms that it joins, the higher one first.
    ends: [usize; 2],
}

/// `2.2.1.0^2,6`
#[derive(Debug, PartialEq, Eq)]
struct Descriptor {
    /// The two branches of the main ring and the main bridge.
    main: [usize; 3],
    secondary: Vec<SecondaryBridge>,
}

impl Descriptor {
    fn read(text: &str) -> Result<Self, Refusal> {
        let mut pieces = inside_brackets(text)?.split(['.', ',']);
        let mut length = || {
            let piece = pieces.next();
            number(piece.ok_or_else(|| broken(format!("{text} needs three lengths")))?)
        };
        let main = [length()?, length()?, length()?];
        let mut secondary = Vec::new();
        while let Some(first) = pieces.next() {
            let second = pieces.next();
            let second = second.ok_or_else(|| broken(format!("a bridge of {text} has one end")))?;
            let second: String = second.chars().filter(char::is_ascii_digit).collect();
            let (length, first) = length_and_end(first)?;
            let mut ends = [number(first)?, number(&second)?];
            ends.sort_unstable_by_key(|end| Reverse(*end));
            secondary.push(SecondaryBridge { length, ends });
        }
        Ok(Self { main, secondary })
    }

    fn atoms(&self) -> usize {
        let main: usize = self.main.iter().sum();
        let secondary = self.secondary.iter().map(|bridge| bridge.length);
        main + secondary.sum::<usize>() + 2
    }
}

/// Splits `0^2`, `0(2)` or `02` into the length of a bridge and the number of the atom.
///
/// Without a sign between them, the atom rather than the length has two digits. The sum of all
/// lengths shows a wrong choice.
fn length_and_end(text: &str) -> Result<(usize, &str), Refusal> {
    let is_digit = |sign: char| sign.is_ascii_digit();
    let first_sign = text.find(|sign| !is_digit(sign));
    let (length, end) = match (first_sign, text.len()) {
        (Some(place), _) => {
            let (length, rest) = text.split_at_checked(place).unwrap_or((text, ""));
            let rest = rest.trim_start_matches(|sign| !is_digit(sign));
            let end = rest.find(|sign| !is_digit(sign)).unwrap_or(rest.len());
            (length, rest.get(..end).unwrap_or_default())
        }
        (None, 2 | 3) => text.split_at_checked(1).unwrap_or((text, "")),
        (None, 4) => text.split_at_checked(2).unwrap_or((text, "")),
        (None, _) => return Err(broken(format!("the bridge {text} has no clear ends"))),
    };
    Ok((number(length)?, end))
}

/// Turns a chain into the ring system of a descriptor such as `cyclo[2.2.1]`. The numbers of the
/// atoms stay: 1 is a main bridgehead, and the longest branch follows it.
///
/// `rings` is the number in front, 2 for `bicyclo`. `ComponentGenerator.processVonBaeyerSystem`
pub(crate) fn build_von_baeyer(
    shop: &mut Workshop,
    chain: FragmentId,
    rings: usize,
    descriptor: &str,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let text = descriptor;
    let descriptor = Descriptor::read(text)?;
    let size = shop.fragment(chain).atoms().len();
    if descriptor.atoms() != size {
        return Err(broken(format!(
            "{text} has {} atoms and the chain {size}",
            descriptor.atoms()
        )));
    }
    if rings != descriptor.secondary.len() + 2 {
        return Err(broken(format!("{text} has not {rings} rings")));
    }
    let mut system = System {
        atoms: loose_atoms(shop, chain, budget)?,
        shop,
        used: 0,
    };
    let [first, second, bridge] = descriptor.main;
    let start = system.next(1)?;
    let start = *start.first().ok_or_else(|| broken("a ring has no atom"))?;
    let branch = system.next(first)?;
    let opposite = system.next(1)?;
    let opposite = *opposite
        .first()
        .ok_or_else(|| broken("a ring has no atom"))?;
    system.bridge(start, &branch, opposite)?;
    let branch = system.next(second)?;
    system.bridge(opposite, &branch, start)?;
    let bridge = system.next(bridge)?;
    system.bridge(start, &bridge, opposite)?;
    system.add_secondary(descriptor.secondary, budget)
}

struct System<'shop> {
    shop: &'shop mut Workshop,
    atoms: Vec<AtomId>,
    /// How many atoms already have their place.
    used: usize,
}

impl System<'_> {
    /// The atoms with the next numbers.
    fn next(&mut self, count: usize) -> Result<Vec<AtomId>, Refusal> {
        let end = self.used + count;
        let atoms = self.atoms.get(self.used..end);
        let atoms = atoms.ok_or_else(|| broken("the chain is too short for its rings"))?;
        self.used = end;
        Ok(atoms.to_vec())
    }

    fn atom(&self, number: usize) -> Result<AtomId, Refusal> {
        let place = number.checked_sub(1);
        let atom = place.and_then(|place| self.atoms.get(place));
        let missing = || broken(format!("a bridge ends at {number}, which is no atom"));
        atom.copied().ok_or_else(missing)
    }

    /// Joins two atoms by the atoms between them, or by a bond.
    fn bridge(&mut self, from: AtomId, between: &[AtomId], to: AtomId) -> Result<(), Refusal> {
        let mut last = from;
        for atom in between.iter().chain([&to]) {
            self.shop.add_bond(last, *atom, BondOrder::Single)?;
            last = *atom;
        }
        Ok(())
    }

    /// Numbers the bridges from the one with the highest end on, each one from that end. A bridge
    /// on another bridge has to wait until that one has its numbers.
    fn add_secondary(
        &mut self,
        bridges: Vec<SecondaryBridge>,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let (direct, mut waiting): (Vec<_>, Vec<_>) =
            bridges.into_iter().partition(|bridge| bridge.length == 0);
        waiting.sort_by_key(|bridge| Reverse((bridge.ends, bridge.length)));
        while !waiting.is_empty() {
            budget.spend(units(waiting.len()))?;
            let before = waiting.len();
            let mut later = Vec::new();
            for bridge in waiting {
                let [high, low] = bridge.ends;
                if high > self.used {
                    later.push(bridge);
                    continue;
                }
                let (high, low) = (self.atom(high)?, self.atom(low)?);
                let between = self.next(bridge.length)?;
                self.bridge(high, &between, low)?;
            }
            if later.len() == before {
                return Err(broken("a bridge ends at an atom of its own"));
            }
            waiting = later;
        }
        for bridge in direct {
            let [high, low] = bridge.ends;
            self.bridge(self.atom(high)?, &[], self.atom(low)?)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::{assert_skeleton, bonds, budget, chain};
    use super::*;

    fn build(size: usize, rings: usize, text: &str) -> Result<(Workshop, FragmentId), Refusal> {
        let mut shop = Workshop::default();
        let id = chain(&mut shop, size);
        build_von_baeyer(&mut shop, id, rings, text, &mut budget())?;
        Ok((shop, id))
    }

    /// The numbers of P-23.2.3: the main bridge of norbornane is 7, and 1 and 4 are bridgeheads.
    #[test]
    fn a_bicycle_has_its_numbers() {
        let (shop, id) = build(7, 2, "cyclo[2.2.1]").unwrap();
        let expected = ["1-2", "1-6", "1-7", "2-3", "3-4", "4-5", "4-7", "5-6"];
        assert_eq!(bonds(&shop, id), expected);
        assert_skeleton(&shop, id, "InChI=1S/C7H12/c1-2-7-4-3-6(1)5-7/h6-7H,1-5H2");
        // decalin
        let (shop, id) = build(10, 2, "cyclo-[4.4.0]").unwrap();
        assert_eq!(shop.fragment(id).bonds().len(), 11);
        assert!(bonds(&shop, id).contains(&"1-6".to_owned()));
    }

    /// P-23.2.5.1: `tricyclo[4.2.2.2^2,5]dodecane` has a secondary bridge from 5 to 2, whose atoms
    /// are 11 beside 5 and 12 beside 2.
    #[test]
    fn a_secondary_bridge_starts_at_its_higher_end() {
        for text in [
            "[4.2.2.2^2,5]",
            "[4.2.2.22,5]",
            "[4.2.2.2(2,5)]",
            "[4,2,2,2~2,5~]",
        ] {
            let (shop, id) = build(12, 3, text).unwrap();
            let bonds = bonds(&shop, id);
            for bond in ["5-11", "11-12", "2-12"] {
                assert!(bonds.contains(&bond.to_owned()), "{text}: {bonds:?}");
            }
        }
    }

    /// Cubane is `pentacyclo[4.2.0.0^2,5.0^3,8.0^4,7]octane`.
    #[test]
    fn a_bridge_can_be_a_bond() {
        let (shop, id) = build(8, 5, "[4.2.0.0^2,5.0^3,8.0^4,7]").unwrap();
        let cubane = "InChI=1S/C8H8/c1-2-5-3(1)7-4(1)6(2)8(5)7/h1-8H";
        assert_skeleton(&shop, id, cubane);
    }

    /// A bridge that ends on another bridge gets its numbers after that one, P-23.2.5.1.2.
    #[test]
    fn a_bridge_on_a_bridge_waits() {
        let (shop, id) = build(9, 4, "[2.2.1.1^2,8.1^3,5]").unwrap();
        // The bridge from 5 is numbered first, because 8 does not exist before.
        let bonds = bonds(&shop, id);
        for bond in ["5-8", "3-8", "8-9", "2-9"] {
            assert!(bonds.contains(&bond.to_owned()), "{bonds:?}");
        }
    }

    #[test]
    fn a_descriptor_has_to_fit_the_chain() {
        for (size, rings, text) in [
            (8, 2, "[2.2.1]"),
            (7, 3, "[2.2.1]"),
            (7, 2, "[2.2]"),
            (7, 3, "[2.2.1.0^2,9]"),
            (7, 3, "[2.2.1.0^1,2]"),
            (7, 3, "[2.2.1.0^0,2]"),
            (8, 3, "[2.2.1.1^2,8]"),
            (7, 3, "[2.2.1.0]"),
            (7, 2, "[2.2.99999999]"),
        ] {
            assert!(build(size, rings, text).is_err(), "{size} {rings} {text}");
        }
    }
}
