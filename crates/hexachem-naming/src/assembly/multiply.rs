//! The copies of a part with a multiplier, such as the second `methyl` of `dimethyl`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;

impl Draft {
    /// Takes the multiplier of a part, and what stands before it. That belongs to the part as a
    /// whole and is not copied.
    pub(super) fn take_multiplier(
        &mut self,
        unit: NodeId,
    ) -> Result<(usize, Vec<NodeId>), Refusal> {
        let children = self.tree.children(unit);
        let place = children
            .iter()
            .position(|child| matches!(self.tree.part(*child), Part::Multiplier(_)));
        let count = self.tree.node_mut(unit).copies.take().map(usize::from);
        let (Some(place), Some(count)) = (place, count.filter(|count| *count > 0)) else {
            let title = self.unit_title(unit);
            return Err(refused(format!("\"{title}\" has no multiplier")));
        };
        let mut before = self.tree.children(unit).to_vec();
        before.truncate(place + 1);
        for node in &before {
            self.tree.detach(*node);
        }
        before.pop();
        Ok((count, before))
    }

    /// Puts back what stood before the multiplier.
    pub(super) fn put_back(&mut self, unit: NodeId, before: &[NodeId]) -> Result<(), Refusal> {
        for node in before.iter().rev() {
            self.tree.prepend(unit, *node)?;
        }
        Ok(())
    }

    /// Copies a part. Its positions get primes, those of its configurations too.
    pub(super) fn copy_with_primes(
        &mut self,
        unit: NodeId,
        primes: usize,
        budget: &mut Budget,
    ) -> Result<NodeId, Refusal> {
        let copy = self.copy(unit, primes, budget)?;
        let nodes: Vec<_> = self.tree.descendants(copy).collect();
        for node in nodes {
            let node = self.tree.node_mut(node);
            if matches!(node.part, Part::Stereo(_)) {
                for locant in &mut node.locants {
                    *locant = locant.with_primes(locant.primes() + primes);
                }
            }
        }
        Ok(copy)
    }
}
