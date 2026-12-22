//! Writes a ring system that a descriptor counts out as one text.

use std::collections::{BTreeMap, BTreeSet};

use super::look::{contradiction, lose_trait, pay};
use crate::budget::Budget;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupTrait, Notation};

/// The highest ring number of a text: it has two digits at most.
const LAST_NUMBER: usize = 99;

/// A ring number, with a `%` before two digits. `ComponentGenerator.ringClosure`
pub(super) fn ring_number(number: usize) -> Result<String, Refusal> {
    match number {
        0..=9 => Ok(number.to_string()),
        10..=LAST_NUMBER => Ok(format!("%{number}")),
        _ => Err(too_many()),
    }
}

fn too_many() -> Refusal {
    Refusal::NotCovered(format!("a system with more than {LAST_NUMBER} open rings"))
}

/// The atoms of a chain without branches, such as `CCC` or `[SiH?]O[SiH?]`. `None` for any other
/// text.
pub(super) fn chain_atoms(structure: &Notation) -> Option<Vec<Box<str>>> {
    let mut atoms = Vec::new();
    let mut rest = structure.as_str();
    while !rest.is_empty() {
        let length = if rest.starts_with('[') {
            rest.find(']')? + 1
        } else {
            [2, 1].into_iter().find(|length| {
                let symbol = rest.get(..*length);
                symbol.is_some_and(|symbol| Element::from_symbol(symbol).is_some())
            })?
        };
        let (atom, behind) = rest.split_at_checked(length)?;
        atoms.push(atom.into());
        rest = behind;
    }
    Some(atoms)
}

/// Atoms in the order of their numbers, and the bonds between them. Atoms count from 0 here.
#[derive(Debug)]
pub(super) struct Skeleton {
    atoms: Vec<Box<str>>,
    bonds: Vec<[usize; 2]>,
}

impl Skeleton {
    pub(super) const fn new(atoms: Vec<Box<str>>) -> Self {
        let bonds = Vec::new();
        Self { atoms, bonds }
    }

    pub(super) const fn len(&self) -> usize {
        self.atoms.len()
    }

    pub(super) fn bond(&mut self, one: usize, other: usize) {
        self.bonds.push([one.min(other), one.max(other)]);
    }

    /// The text with the atoms in order. Neighbours in the text that are not bonded have a `.`
    /// between them, and every other bond is a ring number, which is used again once it is free.
    ///
    /// OPSIN gives each bridge two numbers of its own, so a system with 49 secondary bridges
    /// reaches `%100`, which means ring 10 and ring 0.
    pub(super) fn write(&self, budget: &mut Budget) -> Result<Notation, Refusal> {
        pay(budget, self.atoms.len() + self.bonds.len())?;
        let mut starts: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for [from, to] in &self.bonds {
            let is_new = starts.entry(*from).or_default().insert(*to);
            if from == to || !is_new || *to >= self.atoms.len() {
                return Err(contradiction(
                    "the descriptor makes a ring of two atoms or less",
                ));
            }
        }
        let mut text = String::new();
        // The end of each open ring, with its start and its number.
        let mut open: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for (atom, symbol) in self.atoms.iter().enumerate() {
            let is_joined = atom
                .checked_sub(1)
                .and_then(|before| starts.get(&before))
                .is_some_and(|ends| ends.contains(&atom));
            if atom > 0 && !is_joined {
                text.push('.');
            }
            text.push_str(symbol);
            let closing = open.range((atom, 0)..=(atom, atom));
            let closing: Vec<_> = closing.map(|(ring, number)| (*ring, *number)).collect();
            for (_, number) in &closing {
                text.push_str(&ring_number(*number)?);
            }
            let far = starts.get(&atom).into_iter().flatten().copied();
            for end in far.filter(|end| *end != atom + 1) {
                let used: BTreeSet<_> = open.values().copied().collect();
                let mut numbers = 1..=LAST_NUMBER;
                let number = numbers.find(|number| !used.contains(number));
                let number = number.ok_or_else(too_many)?;
                open.insert((end, atom), number);
                text.push_str(&ring_number(number)?);
            }
            // Only now, so that no number closes and opens at one atom.
            for (ring, _) in closing {
                open.remove(&ring);
            }
        }
        Ok(Notation::new(&text))
    }
}

/// Makes the chain the ring system that the text describes. It keeps its labels: the descriptors
/// count the atoms in the order of the text.
pub(super) fn turn_into_ring(tree: &mut Tree, node: NodeId, structure: Notation) {
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.structure = structure;
        group.kind = GroupKind::Ring;
        lose_trait(group, GroupTrait::Joiner);
    }
}
