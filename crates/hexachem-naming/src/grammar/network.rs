//! The rules as a network that a search can walk.

use crate::reading::LoadError;
use crate::vocabulary::rules::{Expression, Rules};
use crate::vocabulary::symbols::Symbol;

/// The place of a node in a [`Network`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(super) struct NodeId(u32);

/// What to do next in a rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Node {
    /// A token of this kind, then the node.
    Symbol(Symbol, NodeId),
    /// Either of two nodes.
    Fork(NodeId, NodeId),
    /// Another rule, which starts at `rule`, then the node `back`.
    Call { rule: NodeId, back: NodeId },
    /// The rule is complete: go back to the rule that called it.
    End,
}

/// Every rule once. A rule that uses another one calls it, as a function does. No rule calls
/// itself, so the depth of the calls has a limit.
///
/// Writing each rule out where it is used would give 232,614 nodes instead of about 2,000.
#[derive(Debug)]
pub(super) struct Network {
    nodes: Vec<Node>,
    start: NodeId,
}

impl Network {
    /// The node at which every rule ends.
    pub(super) const END: NodeId = NodeId(0);

    pub(super) fn new(rules: &Rules) -> Result<Self, LoadError> {
        let mut network = Self {
            nodes: vec![Node::End],
            start: Self::END,
        };
        let mut starts = Vec::new();
        for rule in rules.list() {
            starts.push(network.add(rule, Self::END, &starts)?);
        }
        network.start = starts
            .get(rules.whole().place())
            .copied()
            .ok_or_else(|| wrong("no rule for a whole word"))?;
        Ok(network)
    }

    /// The first node of the rule that a whole word follows.
    pub(super) const fn start(&self) -> NodeId {
        self.start
    }

    /// The node at a place. A place comes from this network, so it is always there.
    pub(super) fn node(&self, id: NodeId) -> Node {
        let place = usize::try_from(id.0).ok();
        let node = place.and_then(|place| self.nodes.get(place));
        node.copied().unwrap_or(Node::End)
    }

    #[cfg(test)]
    pub(super) const fn len(&self) -> usize {
        self.nodes.len()
    }

    fn push(&mut self, node: Node) -> Result<NodeId, LoadError> {
        let id = u32::try_from(self.nodes.len())
            .ok()
            .ok_or_else(|| wrong("too many rules"))?;
        self.nodes.push(node);
        Ok(NodeId(id))
    }

    /// Adds an expression in front of the node `next`, and gives its first node. It calls itself
    /// for each bracket of a rule.
    fn add(
        &mut self,
        expression: &Expression,
        next: NodeId,
        starts: &[NodeId],
    ) -> Result<NodeId, LoadError> {
        match expression {
            Expression::Symbol(symbol) => self.push(Node::Symbol(*symbol, next)),
            Expression::Rule(rule) => {
                let rule = starts.get(rule.place()).copied();
                let rule = rule.ok_or_else(|| wrong("a rule uses a later one"))?;
                self.push(Node::Call { rule, back: next })
            }
            Expression::Sequence(parts) => {
                let mut next = next;
                for part in parts.iter().rev() {
                    next = self.add(part, next, starts)?;
                }
                Ok(next)
            }
            Expression::Choice(choices) => {
                let mut start = None;
                for choice in choices.iter().rev() {
                    let one = self.add(choice, next, starts)?;
                    start = Some(match start {
                        Some(others) => self.push(Node::Fork(one, others))?,
                        None => one,
                    });
                }
                Ok(start.unwrap_or(next))
            }
            Expression::Repeat { what, least, most } => {
                let mut start = next;
                if let Some(most) = most {
                    for _ in *least..*most {
                        let once = self.add(what, start, starts)?;
                        start = self.push(Node::Fork(once, next))?;
                    }
                } else {
                    // The fork has to exist before what leads back to it.
                    let fork = self.push(Node::End)?;
                    let once = self.add(what, fork, starts)?;
                    let place = usize::try_from(fork.0).ok();
                    if let Some(node) = place.and_then(|place| self.nodes.get_mut(place)) {
                        *node = Node::Fork(once, next);
                    }
                    start = fork;
                }
                for _ in 0..*least {
                    start = self.add(what, start, starts)?;
                }
                Ok(start)
            }
        }
    }
}

fn wrong(reason: &str) -> LoadError {
    LoadError::Table {
        table: "regexes.xml",
        reason: reason.to_owned(),
    }
}
