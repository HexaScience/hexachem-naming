//! Bridged rings: `bicyclo[2.2.1]hept`, `tricyclo[3.3.1.1^3,7]dec`.

use std::cmp::Reverse;

use super::chains::unbranched;
use super::locant_text::without_dash;
use super::look::{contradiction, count, text};
use super::skeleton::{Skeleton, turn_into_ring};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};

/// A bridge that is not one of the first three.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Bridge {
    length: usize,
    /// The atoms that it joins, counted from 1, the higher number first.
    ends: [usize; 2],
}

/// What the brackets hold.
struct Descriptor {
    /// The two halves of the main ring and the main bridge.
    main: [usize; 3],
    others: Vec<Bridge>,
}

/// `ComponentGenerator.processVonBaeyerSystem`
pub(super) fn build_bicycle(
    tree: &mut Tree,
    chain: NodeId,
    term: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let written = text(tree, term).to_owned();
    let counted = tree.previous_sibling(term);
    let counted = counted.and_then(|before| Some((before, usize::from(count(tree, before)?))));
    let Some((multiplier, rings)) = counted else {
        return Err(contradiction(format!(
            "\"{written}\" needs a number of rings"
        )));
    };
    let descriptor = Descriptor::read(&written).ok_or_else(|| Refusal::Unknown {
        rest: written.clone(),
    })?;
    let atoms = unbranched(tree, chain)?;
    let lengths = descriptor.main.iter();
    let lengths = lengths.chain(descriptor.others.iter().map(|bridge| &bridge.length));
    // The numbers come from u16, and the name has few of them.
    let expected = lengths.sum::<usize>() + 2;
    if expected != atoms.len() {
        let found = atoms.len();
        return Err(contradiction(format!(
            "\"{written}\" has {expected} atoms, and the chain behind it has {found}"
        )));
    }
    if rings != descriptor.others.len() + 2 {
        return Err(contradiction(format!(
            "\"{written}\" does not have {rings} rings"
        )));
    }
    let mut system = Skeleton::new(atoms);
    let next = join_main(&mut system, descriptor.main);
    join_others(&mut system, next, descriptor.others, &written)?;
    let structure = system.write(budget)?;
    turn_into_ring(tree, chain, structure);
    tree.detach(multiplier);
    tree.detach(term);
    Ok(())
}

impl Descriptor {
    fn read(written: &str) -> Option<Self> {
        let (_, inside) = without_dash(written).split_once(['[', '(', '{'])?;
        let inside = inside.strip_suffix([']', ')', '}'])?;
        let mut parts = inside.split(['.', ',']);
        let mut length = || number(parts.next()?);
        let main = [length()?, length()?, length()?];
        let mut others = Vec::new();
        while let Some(first) = parts.next() {
            others.push(Bridge::read(first, parts.next()?)?);
        }
        Some(Self { main, others })
    }
}

impl Bridge {
    /// Reads `1^3` and `7`, or the same with other signs for the superscript.
    fn read(first: &str, second: &str) -> Option<Self> {
        let mut numbers = first
            .split(|sign: char| !sign.is_ascii_digit())
            .filter(|digits| !digits.is_empty());
        let digits = numbers.next()?;
        let (length, one) = match numbers.next() {
            Some(end) => (digits, end),
            // Without a sign, a bridge is more often short than its end is a low number.
            None => digits.split_at_checked(match digits.len() {
                2 | 3 => 1,
                4 => 2,
                _ => return None,
            })?,
        };
        if numbers.next().is_some() {
            return None;
        }
        let other = second.trim_matches(|sign: char| !sign.is_ascii_digit());
        let (one, other) = (number(one)?, number(other)?);
        Some(Self {
            length: number(length)?,
            ends: [one.max(other), one.min(other)],
        })
    }

    /// The bridge at the highest atom has the lowest numbers.
    /// `ComponentGenerator.VonBaeyerSecondaryBridgeSort`
    const fn rank(&self) -> ([usize; 2], usize) {
        (self.ends, self.length)
    }
}

fn number(digits: &str) -> Option<usize> {
    digits.parse::<u16>().ok().map(usize::from)
}

/// Joins a row of new atoms between two others, and gives the number after the last one.
fn join_row(
    system: &mut Skeleton,
    [from, to]: [usize; 2],
    (next, length): (usize, usize),
) -> usize {
    let end = next + length;
    let mut last = from;
    for atom in next..end {
        system.bond(last, atom);
        last = atom;
    }
    system.bond(last, to);
    end
}

/// The main ring goes from the first bridgehead over the longer side to the second and back. The
/// main bridge goes on from the first.
fn join_main(system: &mut Skeleton, [longer, shorter, bridge]: [usize; 3]) -> usize {
    let second = longer + 1;
    let next = join_row(system, [0, second], (1, longer));
    let next = join_row(system, [second, 0], (next + 1, shorter));
    join_row(system, [0, second], (next, bridge))
}

/// The other bridges, from the highest atom down. One that ends on another waits for it.
fn join_others(
    system: &mut Skeleton,
    mut next: usize,
    mut bridges: Vec<Bridge>,
    written: &str,
) -> Result<(), Refusal> {
    let total = system.len();
    let is_outside = |bridge: &Bridge| bridge.ends.iter().any(|end| !(1..=total).contains(end));
    if bridges.iter().any(is_outside) {
        return Err(contradiction(format!(
            "a bridge in \"{written}\" ends at an atom that the system does not have"
        )));
    }
    bridges.retain(|bridge| {
        let [one, other] = bridge.ends;
        if bridge.length == 0 {
            system.bond(one - 1, other - 1);
        }
        bridge.length > 0
    });
    bridges.sort_by_key(|bridge| Reverse(bridge.rank()));
    while !bridges.is_empty() {
        let before = bridges.len();
        let mut later = Vec::new();
        for bridge in bridges {
            let [higher, lower] = bridge.ends;
            if higher > next {
                later.push(bridge);
            } else {
                next = join_row(system, [higher - 1, lower - 1], (next, bridge.length));
            }
        }
        if later.len() == before {
            return Err(contradiction(format!(
                "the bridges in \"{written}\" end on each other"
            )));
        }
        bridges = later;
    }
    Ok(())
}
