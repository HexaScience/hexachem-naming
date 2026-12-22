//! Rings that share single atoms: `spiro[4.5]dec`, `dispiro[4.1.4^7.2^5]tridec`.

use super::chains::unbranched;
use super::locant_text::without_dash;
use super::look::{contradiction, text};
use super::skeleton::{Skeleton, turn_into_ring};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::MultiplierKind;

/// The atoms between two spiro atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Bridge {
    length: usize,
    /// The number of the spiro atom at its end, when the way reaches it again.
    end: Option<usize>,
}

/// `ComponentGenerator.processSpiroSystem`
pub(super) fn build_spiro(
    tree: &mut Tree,
    chain: NodeId,
    term: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let written = text(tree, term).to_owned();
    let mut bridges = read_bridges(&written).ok_or_else(|| Refusal::Unknown {
        rest: written.clone(),
    })?;
    let mut spiros = 1;
    if let Some(before) = tree.previous_sibling(term)
        && let Part::Multiplier(multiplier) = tree.part(before)
        && multiplier.kind == MultiplierKind::Basic
    {
        spiros = usize::from(multiplier.count);
        tree.detach(before);
    }
    let atoms = unbranched(tree, chain)?;
    let is_alike = atoms.iter().all(|atom| atoms.first() == Some(atom));
    if !is_alike {
        let name = text(tree, chain);
        return Err(Refusal::NotCovered(format!(
            "the numbers of the atoms of \"{name}\" in \"{written}\""
        )));
    }
    let count = |bridges: &[Bridge]| {
        let lengths = bridges.iter().map(|bridge| bridge.length);
        lengths.sum::<usize>() + spiros
    };
    let expected = count(&bridges);
    let found = atoms.len();
    if expected > found && bridges.len() > 2 && !has_signs(&written) {
        bridges = split_superscripts(&bridges);
    }
    if count(&bridges) != found {
        return Err(contradiction(format!(
            "\"{written}\" has {expected} atoms, and the chain behind it has {found}"
        )));
    }
    let mut system = Skeleton::new(atoms);
    walk(&mut system, &bridges, spiros).ok_or_else(|| {
        contradiction(format!("\"{written}\" does not close {spiros} spiro atoms"))
    })?;
    let structure = system.write(budget)?;
    turn_into_ring(tree, chain, structure);
    tree.detach(term);
    Ok(())
}

/// The descriptors between the brackets.
fn descriptors(written: &str) -> Option<impl Iterator<Item = &str>> {
    let (_, inside) = without_dash(written).split_once(['[', '(', '{'])?;
    let inside = inside.strip_suffix([']', ')', '}'])?;
    Some(inside.split(['.', ',']))
}

fn number(digits: &str) -> Option<usize> {
    digits.parse::<u16>().ok().map(usize::from)
}

/// Whether a sign such as `^` says which numbers are superscripts.
fn has_signs(written: &str) -> bool {
    let is_sign = |letter: char| !letter.is_ascii_digit();
    descriptors(written).is_some_and(|mut all| all.any(|one| one.contains(is_sign)))
}

/// `ComponentGenerator.getSpiroBridges`
fn read_bridges(written: &str) -> Option<Vec<Bridge>> {
    let read = |one: &str| {
        let mut numbers = one
            .split(|sign: char| !sign.is_ascii_digit())
            .filter(|digits| !digits.is_empty());
        let first = numbers.next()?;
        let end = numbers.next();
        if numbers.next().is_some() {
            return None;
        }
        // No length starts with 0, so the 7 of `07` is a superscript.
        let (length, end) = match (end, first.strip_prefix('0')) {
            (None, Some(rest)) if !rest.is_empty() => ("0", Some(rest)),
            (end, _) => (first, end),
        };
        let end = end
            .map(|digits| number(digits).ok_or(()))
            .transpose()
            .ok()?;
        Some(Bridge {
            length: number(length)?,
            end,
        })
    };
    descriptors(written)?.map(read).collect()
}

/// Takes the digits behind the first one for a superscript that lost its sign: `27` is `2^7`. The
/// first two numbers never have one.
fn split_superscripts(bridges: &[Bridge]) -> Vec<Bridge> {
    let split = |bridge: Bridge| {
        let digits = bridge.length.to_string();
        let (length, end) = digits.split_at_checked(1)?;
        let end = number(end).filter(|end| *end > 0)?;
        let length = number(length)?;
        let is_whole = bridge.end.is_none();
        is_whole.then_some(Bridge {
            length,
            end: Some(end),
        })
    };
    let numbered = bridges.iter().enumerate();
    numbered
        .map(|(place, bridge)| {
            let split = if place > 1 { split(*bridge) } else { None };
            split.unwrap_or(*bridge)
        })
        .collect()
}

/// Follows the descriptor: the atoms are numbered around the first ring to its spiro atom, on to
/// the next spiro atom, and back again past the others. `None` when the way does not close.
fn walk(system: &mut Skeleton, bridges: &[Bridge], spiros: usize) -> Option<()> {
    let has_superscripts = bridges.iter().any(|bridge| bridge.end.is_some());
    let (first, others) = bridges.split_first()?;
    // The first spiro atom closes the first ring.
    let mut here = first.length;
    let mut next = here + 1;
    for atom in 1..next {
        system.bond(atom - 1, atom);
    }
    system.bond(0, here);
    let mut found = vec![here];
    // The spiro atoms that the way back has not reached yet, the last one last.
    let mut open = vec![here];
    for bridge in others {
        for atom in next..next + bridge.length {
            system.bond(here, atom);
            here = atom;
        }
        next += bridge.length;
        let end = if let Some(end) = bridge.end {
            let end = end.checked_sub(1).filter(|end| found.contains(end))?;
            open.retain(|spiro| *spiro != end);
            end
        } else if found.len() < spiros {
            open.push(next);
            found.push(next);
            next += 1;
            next - 1
        } else if has_superscripts {
            // Every return has a superscript, or none has.
            return None;
        } else {
            open.pop()?
        };
        system.bond(here, end);
        here = end;
    }
    (open.is_empty() && found.len() == spiros && next == system.len()).then_some(())
}
