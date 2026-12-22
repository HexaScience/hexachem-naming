//! Joins the parts of one word: first everything with a position, then the rest.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupTrait;
use crate::tree::part::Part;

/// One half of the work on a word.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Pass {
    Placed,
    Unplaced,
}

/// A step of the walk through brackets.
#[derive(Debug, Clone, Copy)]
enum Step {
    /// Look at what is in a bracket.
    Enter(NodeId),
    /// Join a part whose inside is done.
    Join(NodeId),
}

impl Draft {
    /// Joins everything in a word. A word group is already joined.
    /// `StructureBuildingMethods.resolveWordOrBracket`
    pub(super) fn join_parts(&mut self, word: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
        if matches!(self.tree.part(word), Part::Words(_)) {
            return Ok(());
        }
        self.join_inside(word, Pass::Placed, budget)?;
        self.join_inside(word, Pass::Unplaced, budget)?;
        let mut parts = self.tree.descendants(word);
        let unused =
            parts.find(|part| self.tree.is_unit(*part) && self.tree.node(*part).copies.is_some());
        if let Some(part) = unused {
            let title = self.unit_title(part);
            return Err(refused(format!(
                "the multiplier of \"{title}\" was not used"
            )));
        }
        let groups: Vec<_> = self.tree.groups(word).collect();
        let before_last = groups.split_last().map_or(&[][..], |(_, before)| before);
        match before_last.iter().find(|group| !self.is_joined(**group)) {
            Some(group) => {
                let title = self.title(*group);
                Err(refused(format!("\"{title}\" is not joined to the rest")))
            }
            None => Ok(()),
        }
    }

    /// Does one half of the work on what a word or a bracket holds.
    ///
    /// The parts are joined from right to left, and the inside of a bracket before the bracket, so
    /// that the copies of a multiplied part are there before something binds to them. A list
    /// replaces the recursion of `recursivelyResolveLocantedFeatures` and
    /// `recursivelyResolveUnLocantedFeatures`.
    pub(super) fn join_inside(
        &mut self,
        node: NodeId,
        pass: Pass,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut steps = vec![Step::Enter(node)];
        while let Some(step) = steps.pop() {
            budget.spend(1)?;
            match step {
                Step::Enter(node) => {
                    for unit in self.tree.units(node) {
                        steps.push(Step::Join(unit));
                        if self.tree.is_bracket(unit) {
                            steps.push(Step::Enter(unit));
                        }
                    }
                }
                Step::Join(unit) => self.join_unit(unit, pass, budget)?,
            }
        }
        Ok(())
    }

    /// `resolveRootOrSubstituentLocanted`, `resolveRootOrSubstituentUnLocanted` and what the two
    /// methods above do with a bracket.
    pub(super) fn join_unit(
        &mut self,
        unit: NodeId,
        pass: Pass,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let is_bracket = self.tree.is_bracket(unit);
        match pass {
            Pass::Placed => {
                if !is_bracket {
                    self.apply_placed_features(unit, budget)?;
                }
                if self.tree.can_substitute(unit) {
                    self.add_to_open_ends(unit, budget)?;
                    self.substitute_at_position(unit, budget)?;
                }
            }
            Pass::Unplaced => {
                // The parts that are used up here would no longer count.
                let can_substitute = self.tree.can_substitute(unit);
                if !is_bracket {
                    self.apply_unplaced_features(unit, budget)?;
                }
                if can_substitute {
                    self.substitute_somewhere(unit, budget)?;
                }
            }
        }
        Ok(())
    }

    /// Whether the bonds of a group to the others are made.
    pub(super) fn is_joined(&self, group: NodeId) -> bool {
        let group = self.tree.part(group).group();
        group.is_some_and(|group| group.has(GroupTrait::Resolved))
    }

    pub(super) fn set_joined(&mut self, group: NodeId) {
        if let Some(group) = self.tree.node_mut(group).part.group_mut()
            && !group.has(GroupTrait::Resolved)
        {
            group.traits.push(GroupTrait::Resolved);
        }
    }

    /// The group that binds for a part.
    pub(super) fn binding_group(&self, unit: NodeId) -> Result<NodeId, Refusal> {
        let group = self.tree.binding_group(unit);
        group.ok_or_else(|| refused("a part of the name has no group"))
    }

    /// The letters of the group that binds for a part.
    pub(super) fn unit_title(&self, unit: NodeId) -> &str {
        let group = self.tree.binding_group(unit);
        self.title(group.unwrap_or(unit))
    }
}
