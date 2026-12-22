//! The two ways to number a phenone: `3',4'-dimethoxypropiophenone` and
//! `3,4-dimethoxypropiophenone` are the same compound.

use super::parts::{group, group_of, last_group, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, AtomRole};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

/// A phenone whose ring can be numbered without primes.
#[derive(Debug)]
struct Phenone {
    fragment: FragmentId,
    /// The atoms of the ring with the numbers that they would get.
    ring: Vec<(Locant, AtomId)>,
    /// The numbers that would go away.
    old: Vec<(Locant, AtomId)>,
}

/// Numbers the ring without primes when some position of the name exists only then.
/// `normalisePhenoneLocants`
pub(in crate::components) fn number_rings(
    draft: &mut Draft,
    word: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let is_phenone = |id: &NodeId| {
        let suffix = tree.part(*id).suffix();
        suffix.is_some_and(|suffix| suffix.name == SuffixName::Ophenone)
    };
    let suffixes: Vec<_> = tree.descendants(word).filter(is_phenone).collect();
    if suffixes.is_empty() {
        return Ok(());
    }
    let mut placed = Vec::new();
    for unit in tree.descendants(word) {
        let can_bind = matches!(tree.part(unit), Part::Substituent | Part::Bracket(_))
            && !tree.node(unit).locants.is_empty()
            && tree
                .siblings_after(unit)
                .any(|after| *tree.part(after) != Part::Hyphen);
        if can_bind {
            let group = last_group(tree, unit)?;
            let fragment = draft.fragment_of(group)?;
            if !draft.workshop.fragment(fragment).open_ends.is_empty() {
                placed.push((unit, group));
            }
        }
    }
    for suffix in suffixes {
        let unit = draft.tree.parent(suffix);
        let unit = unit.ok_or_else(|| refused("a suffix has no group"))?;
        let fragment = draft.fragment_of(group_of(&draft.tree, unit)?)?;
        let phenone = Phenone::new(&draft.workshop, fragment);
        if !phenone.ring.is_empty() && phenone.is_wanted(draft, &placed, budget)? {
            phenone.renumber(&mut draft.workshop);
        }
    }
    Ok(())
}

fn is_number(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|letter| letter.is_ascii_digit())
}

impl Phenone {
    fn new(shop: &Workshop, fragment: FragmentId) -> Self {
        let mut ring = Vec::new();
        let mut old = Vec::new();
        for atom in shop.fragment(fragment).atoms() {
            for label in shop.atom(*atom).locants() {
                let is_of_ring = label.primes() == 1 && shop.atom(*atom).role == AtomRole::Suffix;
                if is_number(label.base()) && (label.primes() == 0 || is_of_ring) {
                    old.push((label.clone(), *atom));
                    if is_of_ring {
                        ring.push((label.with_primes(0), *atom));
                    }
                }
            }
        }
        Self {
            fragment,
            ring,
            old,
        }
    }

    /// The atom with a label when the ring has no primes.
    fn find(&self, shop: &Workshop, fragment: FragmentId, locant: &Locant) -> Option<AtomId> {
        if fragment == self.fragment {
            if let Some((label, atom)) = self.ring.iter().find(|(label, _)| label == locant) {
                // The atom at 1 binds to the chain and has no hydrogen.
                return (label.as_str() != "1").then_some(*atom);
            }
            if self.old.iter().any(|(label, _)| label == locant) {
                return None;
            }
        }
        shop.atom_at(fragment, locant)
    }

    /// Whether no position is for the usual numbers, and one is only for the others.
    fn is_wanted(
        &self,
        draft: &Draft,
        placed: &[(NodeId, NodeId)],
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let mut is_wanted = false;
        for (unit, node) in placed {
            let shop = &draft.workshop;
            let ends = &shop.fragment(draft.fragment_of(*node)?).open_ends;
            let is_bridge = group(&draft.tree, *node)
                .is_some_and(|group| group.subkind == GroupSubkind::EpoxyLike);
            let other_end = match ends.as_slice() {
                [_, second] if is_bridge => second.locant.as_ref(),
                _ => None,
            };
            for locant in &draft.tree.node(*unit).locants {
                budget.spend(1)?;
                let usual =
                    |shop: &Workshop, fragment, locant: &Locant| shop.atom_at(fragment, locant);
                let other =
                    |shop: &Workshop, fragment, locant: &Locant| self.find(shop, fragment, locant);
                let usual = draft.target_by(*unit, locant, usual, budget)?;
                let other = draft.target_by(*unit, locant, other, budget)?;
                let usual = usual.map(|atom| shop.atom(atom).fragment());
                let other = other.map(|atom| shop.atom(atom).fragment());
                if usual.is_some() && usual != other {
                    return Ok(false);
                }
                if other != Some(self.fragment) {
                    continue;
                }
                // Both ends of a bridge are numbered in the same way.
                let is_split = other_end.is_some_and(|end| {
                    end.primes() > 0 || self.find(shop, self.fragment, end).is_none()
                });
                if locant.primes() > 0 || is_split {
                    return Ok(false);
                }
                let is_new = self.ring.iter().any(|(label, _)| label == locant);
                let is_end_new =
                    other_end.is_some_and(|end| shop.atom_at(self.fragment, end).is_none());
                is_wanted |= usual.is_none() && is_new || is_end_new;
            }
        }
        Ok(is_wanted)
    }

    /// The number becomes the first label of an atom.
    fn renumber(self, shop: &mut Workshop) {
        for (label, atom) in &self.old {
            shop.remove_locants(*atom, |other| other == label);
        }
        for (label, atom) in self.ring {
            let others = shop.atom(atom).locants().to_vec();
            shop.set_locant(atom, label);
            for other in others {
                shop.add_locant(atom, other);
            }
        }
    }
}
