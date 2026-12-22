//! The groups that a substituent can bind to: those that follow it in its word or its brackets.

use std::collections::VecDeque;

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};

/// The groups in reach of a substituent, the nearest to the end of the name first.
#[derive(Debug, Default)]
pub(crate) struct GroupsInReach {
    pub(crate) likely: Vec<NodeId>,
    /// Those in brackets or with a position of their own, which are rarely meant.
    pub(crate) unlikely: Vec<NodeId>,
}

impl Tree {
    /// Whether a node is a bracket, a substituent or a root.
    pub(crate) fn is_unit(&self, node: NodeId) -> bool {
        matches!(
            self.part(node),
            Part::Bracket(_) | Part::Substituent | Part::Root
        )
    }

    /// The brackets, substituents and roots directly under a node.
    pub(crate) fn units(&self, node: NodeId) -> impl DoubleEndedIterator<Item = NodeId> {
        let children = self.children(node).iter().copied();
        children.filter(|child| self.is_unit(*child))
    }

    pub(crate) fn is_bracket(&self, node: NodeId) -> bool {
        matches!(self.part(node), Part::Bracket(_))
    }

    /// The first group directly under a substituent or a root.
    pub(crate) fn group_in(&self, node: NodeId) -> Option<NodeId> {
        let mut children = self.children(node).iter().copied();
        children.find(|child| matches!(self.part(*child), Part::Group(_)))
    }

    /// The last group of a word, a bracket, a substituent or a root: the one that the other parts
    /// belong to. `StructureBuildingMethods.findRightMostGroupInSubBracketOrRoot`
    pub(crate) fn last_group(&self, node: NodeId) -> Option<NodeId> {
        let mut last = node;
        while !matches!(self.part(last), Part::Substituent | Part::Root) {
            last = self.units(last).next_back()?;
        }
        let mut children = self.children(last).iter().rev().copied();
        children.find(|child| matches!(self.part(*child), Part::Group(_)))
    }

    /// The group that binds for a bracket, a substituent or a root.
    pub(crate) fn binding_group(&self, node: NodeId) -> Option<NodeId> {
        if self.is_bracket(node) {
            self.last_group(node)
        } else {
            self.group_in(node)
        }
    }

    /// Whether something follows that could take a substituent.
    /// `StructureBuildingMethods.potentiallyCanSubstitute`
    pub(crate) fn can_substitute(&self, node: NodeId) -> bool {
        let mut after = self.siblings_after(node);
        after.any(|other| !matches!(self.part(other), Part::Hyphen))
    }

    /// The groups after a substituent, without those that are still to be multiplied.
    /// `StructureBuildingMethods.findAlternativeGroups`
    pub(crate) fn groups_in_reach(&self, start: NodeId) -> GroupsInReach {
        let mut reach = GroupsInReach::default();
        let first = self.siblings_after(start);
        let mut waiting: Vec<_> = first.map(|node| (node, false)).collect();
        while let Some((node, is_unlikely)) = waiting.pop() {
            let data = self.node(node);
            if !self.is_unit(node) || data.copies.is_some() {
                continue;
            }
            if let Part::Bracket(origin) = data.part {
                let is_unlikely = is_unlikely || origin != BracketOrigin::Implied;
                waiting.extend(self.units(node).map(|child| (child, is_unlikely)));
            } else if let Some(group) = self.group_in(node) {
                if is_unlikely || !data.locants.is_empty() {
                    reach.unlikely.push(group);
                } else {
                    reach.likely.push(group);
                }
            }
        }
        reach
    }

    /// The label without its primes, when they only say in how many brackets the substituent
    /// stands. `StructureBuildingMethods.checkForBracketedPrimedLocantSpecialCase`
    pub(crate) fn without_bracket_primes(&self, node: NodeId, locant: &Locant) -> Option<Locant> {
        let around = self.ancestors(node).map(|above| self.part(above));
        let brackets = around.map_while(|part| {
            if let Part::Bracket(origin) = part {
                Some(origin)
            } else {
                None
            }
        });
        let depth = brackets.filter(|origin| **origin == BracketOrigin::Written);
        let primes = locant.primes();
        (primes > 0 && primes == depth.count()).then(|| locant.with_primes(0))
    }

    /// The parts of a bracket. An implied bracket without a position is replaced by its own parts.
    /// `StructureBuildingMethods.getChildrenIgnoringLocantlessImplicitBrackets`
    fn open_implied(&self, bracket: NodeId) -> Vec<NodeId> {
        let mut parts = Vec::new();
        let mut waiting: Vec<_> = self.children(bracket).iter().rev().copied().collect();
        while let Some(node) = waiting.pop() {
            if self.is_transparent(node) {
                waiting.extend(self.children(node).iter().rev());
            } else {
                parts.push(node);
            }
        }
        parts
    }

    fn is_transparent(&self, node: NodeId) -> bool {
        let data = self.node(node);
        data.part == Part::Bracket(BracketOrigin::Implied) && data.locants.is_empty()
    }
}

impl GroupsInReach {
    /// All of them, the likely ones first.
    pub(crate) fn all(&self) -> impl Iterator<Item = NodeId> {
        self.likely.iter().chain(&self.unlikely).copied()
    }
}

impl Draft {
    /// The fragment of a group, which every group has once the components are resolved.
    pub(crate) fn fragment_of(&self, group: NodeId) -> Result<FragmentId, Refusal> {
        self.fragment(group)
            .ok_or_else(|| refused(format!("\"{}\" has no atoms", self.title(group))))
    }

    /// The atom of a fragment with this label.
    pub(crate) fn atom_at(&self, fragment: FragmentId, locant: &Locant) -> Result<AtomId, Refusal> {
        let atom = self.workshop.atom_at(fragment, locant);
        atom.ok_or_else(|| {
            let title = self.title_of(fragment);
            refused(format!("{title} has no position {locant}"))
        })
    }

    /// The fragments after a substituent. `StructureBuildingMethods.findAlternativeFragments`
    pub(crate) fn fragments_in_reach(&self, start: NodeId) -> Vec<FragmentId> {
        let reach = self.tree.groups_in_reach(start);
        reach
            .all()
            .filter_map(|group| self.fragment(group))
            .collect()
    }

    /// The atom that a substituent with this position binds to.
    /// `StructureBuildingMethods.findSubstitutionTarget`
    pub(crate) fn target(
        &self,
        substituent: NodeId,
        locant: &Locant,
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        self.target_by(substituent, locant, Workshop::atom_at, budget)
    }

    /// The same, with another way to find a label in a fragment.
    pub(crate) fn target_by(
        &self,
        substituent: NodeId,
        locant: &Locant,
        find: impl Fn(&Workshop, FragmentId, &Locant) -> Option<AtomId>,
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let target = self.search(substituent, locant, &find, budget)?;
        if target.is_some() {
            return Ok(target);
        }
        match self.tree.without_bracket_primes(substituent, locant) {
            Some(locant) => self.search(substituent, &locant, &find, budget),
            None => Ok(None),
        }
    }

    /// The order of the search is that of OPSIN: the next part for a number, then the parts from
    /// the end of the name back to the start, then what stands in brackets. A group of one atom
    /// such as `methyl` comes last, because it needs no position.
    /// `StructureBuildingMethods.findAtomWithLocant`
    fn search(
        &self,
        start: NodeId,
        locant: &Locant,
        find: &impl Fn(&Workshop, FragmentId, &Locant) -> Option<AtomId>,
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let tree = &self.tree;
        let mut lone_atom = None;
        let mut waiting = VecDeque::new();
        let after: Vec<_> = tree.siblings_after(start).collect();
        self.queue(&after, Some(locant), &mut waiting);
        while let Some(node) = waiting.pop_back() {
            budget.spend(1)?;
            if !matches!(tree.part(node), Part::Substituent | Part::Root) {
                if lone_atom.is_some() {
                    return Ok(lone_atom);
                }
                self.queue(tree.children(node), None, &mut waiting);
                continue;
            }
            // Every substituent goes to the lone atom, as in `1-oxo-1-phenyl-sulfanylidene`.
            if lone_atom.is_some() && !tree.node(node).locants.is_empty() {
                return Ok(lone_atom);
            }
            let Some(fragment) = tree.group_in(node).and_then(|group| self.fragment(group)) else {
                continue;
            };
            let Some(atom) = find(&self.workshop, fragment, locant) else {
                continue;
            };
            let is_lone = self.workshop.fragment(fragment).atoms().len() == 1;
            if locant.as_str() != "1" || !is_lone {
                return Ok(Some(atom));
            }
            lone_atom = lone_atom.or(Some(atom));
        }
        Ok(lone_atom)
    }

    /// Adds parts to the search. With a position, the first part without one of its own goes in
    /// front when the position is a number.
    fn queue(&self, parts: &[NodeId], first: Option<&Locant>, waiting: &mut VecDeque<NodeId>) {
        let tree = &self.tree;
        let prefers_next = first.is_some_and(Locant::is_numeric);
        let mut next = None;
        let mut brackets = Vec::new();
        for part in parts {
            if !tree.is_unit(*part) || tree.node(*part).copies.is_some() {
                continue;
            }
            let parts = if tree.is_transparent(*part) {
                tree.open_implied(*part)
            } else {
                vec![*part]
            };
            for part in parts {
                if tree.is_bracket(part) {
                    brackets.push(part);
                } else if prefers_next && next.is_none() && tree.node(part).locants.is_empty() {
                    next = Some(part);
                } else {
                    waiting.push_back(part);
                }
            }
        }
        waiting.extend(next);
        for bracket in brackets.into_iter().rev() {
            waiting.push_front(bracket);
        }
    }
}
