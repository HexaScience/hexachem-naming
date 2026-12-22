//! Joins that use the open ends of both groups, as in `methoxycarbonyl`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence::pairs;
use crate::reading::Refusal;
use crate::tree::arena::{InnerPositions, NodeId};
use crate::tree::groups::GroupTrait;
use crate::tree::part::Part;

impl Draft {
    /// Joins a part without a position to the open ends of what follows, when there are any.
    /// `StructureBuildingMethods.performAdditiveOperations`
    pub(super) fn add_to_open_ends(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if !self.tree.node(unit).locants.is_empty() {
            return Ok(());
        }
        let group = self.binding_group(unit)?;
        let fragment = self.fragment_of(group)?;
        let count = self.open_ends(fragment).len();
        if self.is_joined(group) || count == 0 {
            return Ok(());
        }
        if self.tree.node(unit).copies.is_some() {
            return self.add_to_siblings(unit, group, budget);
        }
        if let Some(next) = self.tree.next_sibling(unit)
            && self.is_multiplied_by(fragment, next)
        {
            if count == 1 {
                // `4,4'-(benzylidene)dianiline`
                self.workshop.split_open_end(fragment, 0);
            }
            return self.join_multiplied(group, next, budget);
        }
        if self.is_multiradical(group) {
            self.add_to_next(unit, group, budget)
        } else {
            self.add_to_siblings(unit, group, budget)
        }
    }

    /// Whether the next part is there once for each open end, as in `4,4'-methylenedianiline`.
    fn is_multiplied_by(&self, fragment: FragmentId, next: NodeId) -> bool {
        let Some(copies) = self.tree.node(next).copies.map(usize::from) else {
            return false;
        };
        let ends = self.open_ends(fragment);
        let fits = match ends {
            [end] => copies <= 1 || usize::try_from(pairs(end.order)) == Ok(copies),
            _ => ends.len() >= copies,
        };
        fits && self.can_be_multiplied(next)
    }

    /// Whether a part holds a group that several others can bind to.
    /// `StructureBuildingMethods.hasRootLikeOrMultiRadicalGroup`
    fn can_be_multiplied(&self, unit: NodeId) -> bool {
        if self.tree.node(unit).inner != InnerPositions::None {
            return true;
        }
        let mut groups = self.tree.groups(unit);
        groups.any(|group| {
            let fragment = self.fragment(group);
            let has_ends = fragment.is_some_and(|fragment| !self.open_ends(fragment).is_empty());
            if self.is_multiradical(group) {
                has_ends
            } else {
                !has_ends && !self.is_joined(group)
            }
        })
    }

    /// Joins a group such as `ethylene` to the next one with several open ends, as in
    /// `ethyleneoxy`.
    fn add_to_next(
        &mut self,
        unit: NodeId,
        group: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let Some(next) = self.next_multiradical(unit) else {
            return Ok(());
        };
        let has_imino_like = |group: NodeId| {
            let group = self.tree.part(group).group();
            group.is_some_and(|group| group.has(GroupTrait::IminoLike))
        };
        let parent = self.tree.parent(next);
        let parent = parent.ok_or_else(|| refused("a group is not in the name"))?;
        // `imino` and `methylene` can also be plain substituents.
        if has_imino_like(next) && self.tree.next_group(unit) != Some(next) {
            let above = self.tree.parent(parent);
            if self.tree.can_substitute(parent)
                || above.is_some_and(|above| self.tree.can_substitute(above))
            {
                return Ok(());
            }
        }
        // `((chloroimino)ethylene)dibenzene`
        if has_imino_like(group) && self.depth(group) > self.depth(next) {
            return Ok(());
        }
        if self.tree.node(parent).copies.is_some() {
            let title = self.title(next);
            return Err(refused(format!(
                "\"{title}\" has a multiplier and cannot be joined"
            )));
        }
        self.set_joined(group);
        let [fragment, next] = [self.fragment_of(group)?, self.fragment_of(next)?];
        self.join_ends(fragment, next, budget)
    }

    /// Joins a group such as `chloro` to an open end of a group behind it, as in
    /// `chlorocarbonyl` or `hydroxy(sulfanyl)phosphoryl`. The nearest group is tried first, then
    /// those from the end of the name.
    fn add_to_siblings(
        &mut self,
        unit: NodeId,
        group: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let fragment = self.fragment_of(group)?;
        let copies = self.tree.node(unit).copies.map(usize::from);
        let siblings = self.fragments_in_reach(unit);
        let Some((nearest, others)) = siblings.split_last() else {
            return Ok(());
        };
        if self.takes(*nearest, copies) && self.is_full(*nearest) {
            return self.add_copies(unit, group, *nearest, budget);
        }
        let Some(order) = self.open_ends(fragment).last().map(|end| end.order) else {
            return Ok(());
        };
        for other in others {
            if self.takes(*other, copies) {
                if self.is_full(*other) {
                    return self.add_copies(unit, group, *other, budget);
                }
                break;
            }
            // In `hydroxy...phosphoryloxy` the oxygen has no room, and the search goes on.
            let places = self.workshop.atoms_for_one(*other, order, budget)?;
            if !places.is_empty() {
                break;
            }
        }
        Ok(())
    }

    /// Whether a group accepts additive bonds and has enough open ends. Without a multiplier, one
    /// has to stay for the bond of the whole, unless that bond is already made.
    fn takes(&self, fragment: FragmentId, copies: Option<usize>) -> bool {
        let Some(group) = self.group_of(fragment) else {
            return false;
        };
        let for_one = if self.is_joined(group) { 1 } else { 2 };
        let needed = copies.unwrap_or(for_one);
        self.has_trait(fragment, GroupTrait::AdditiveBonds)
            && self.is_multiradical(group)
            && self.open_ends(fragment).len() >= needed
    }

    /// Whether the atom of the first open end has no hydrogen to replace.
    fn is_full(&self, fragment: FragmentId) -> bool {
        let end = self.open_ends(fragment).first();
        end.is_some_and(|end| self.workshop.substitutable_hydrogens(end.atom) == 0)
    }

    /// `StructureBuildingMethods.multiplyOutAndAdditivelyBond`
    fn add_copies(
        &mut self,
        unit: NodeId,
        group: NodeId,
        target: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        self.set_joined(group);
        if self.tree.node(unit).copies.is_none() {
            return self.join_ends(self.fragment_of(group)?, target, budget);
        }
        let (count, before) = self.take_multiplier(unit)?;
        let mut copies = Vec::new();
        for primes in (0..count).rev() {
            let current = if primes == 0 {
                unit
            } else {
                let copy = self.copy_with_primes(unit, primes, budget)?;
                copies.push(copy);
                copy
            };
            let group = self.binding_group(current)?;
            let fragment = self.fragment_of(group)?;
            let ends = self.open_ends(fragment).len();
            if ends != 1 {
                let title = self.title(group);
                return Err(refused(format!(
                    "\"{title}\" has {ends} open ends instead of 1"
                )));
            }
            self.join_ends(fragment, target, budget)?;
        }
        // Only now, so that no copy binds to another one.
        for copy in copies {
            self.tree.put_after(unit, copy)?;
        }
        self.put_back(unit, &before)
    }

    /// `StructureBuildingMethods.getNextInScopeMultiValentFragment`
    fn next_multiradical(&self, unit: NodeId) -> Option<NodeId> {
        let after = self.tree.siblings_after(unit);
        let mut units = after
            .filter(|node| self.tree.is_unit(*node) && self.tree.node(*node).copies.is_none())
            .flat_map(|node| self.tree.groups(node));
        units.find(|group| {
            let fragment = self.fragment(*group);
            let count = fragment.map_or(0, |fragment| self.open_ends(fragment).len());
            self.is_multiradical(*group) && (count >= 2 || count >= 1 && self.is_joined(*group))
        })
    }

    /// The number of nodes between a node and its word.
    fn depth(&self, node: NodeId) -> usize {
        let above = self.tree.ancestors(node);
        above
            .take_while(|above| !matches!(self.tree.part(*above), Part::Word(_)))
            .count()
    }
}
