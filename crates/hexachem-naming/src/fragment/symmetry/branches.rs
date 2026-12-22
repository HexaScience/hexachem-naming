//! The branches behind one neighbour of a centre, kept in the order of the CIP rules.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use super::digraph::{Digraph, NodeNumber, Rank, Rule};
use crate::budget::Budget;
use crate::reading::Refusal;

/// The ranks of one sphere: a list for each node of the sphere before, the highest branch first.
pub(super) type Sphere = Vec<Vec<Rank>>;

/// What is known of the tree behind a neighbour.
///
/// Two branches that are alike so far may differ in the next sphere. The higher one is then read
/// first, with all that is behind it, before the other one. OPSIN puts what is behind both into
/// one set, and finds another order for a phenyl group against some alkenyl groups.
#[derive(Debug)]
pub(super) struct Tree {
    /// The nodes of each sphere that was read.
    spheres: Vec<Vec<NodeNumber>>,
    /// The nodes behind a node: the highest first, and those that are alike so far together.
    behind: BTreeMap<NodeNumber, Vec<Vec<NodeNumber>>>,
}

impl Tree {
    pub(super) fn new(start: NodeNumber) -> Self {
        Self {
            spheres: vec![vec![start]],
            behind: BTreeMap::new(),
        }
    }

    /// Reads one sphere more. It is empty when the tree has ended.
    /// `CipSequenceRules.compareAtNextLevel`
    pub(super) fn next_sphere(
        &mut self,
        graph: &mut Digraph<'_>,
        rule: Rule,
        budget: &mut Budget,
    ) -> Result<Sphere, Refusal> {
        let mut found: BTreeMap<NodeNumber, Sphere> = BTreeMap::new();
        let mut new = Vec::new();
        for node in self.spheres.last().into_iter().flatten() {
            let next = graph.next(*node, budget)?;
            budget.spend(u64::try_from(next.len() + 1).unwrap_or(u64::MAX))?;
            let mut ranked: Vec<_> = next
                .iter()
                .map(|next| (graph.rank(*next, rule), *next))
                .collect();
            ranked.sort_by_key(|(rank, _)| Reverse(*rank));
            let alike = ranked.chunk_by(|(one, _), (other, _)| one == other);
            let sets = alike.map(|set| set.iter().map(|(_, node)| *node).collect());
            self.behind.insert(*node, sets.collect());
            found.insert(*node, vec![ranked.iter().map(|(rank, _)| *rank).collect()]);
            new.extend(next);
        }
        for sphere in self.spheres.iter().rev().skip(1) {
            for node in sphere {
                budget.spend(1)?;
                if let Some(sets) = self.behind.get_mut(node) {
                    let ranks = read_in_order(sets, &mut found);
                    found.insert(*node, ranks);
                }
            }
        }
        self.spheres.push(new);
        let start = self.spheres.first().and_then(|start| start.first());
        let ranks = start.and_then(|start| found.remove(start));
        Ok(ranks.unwrap_or_default())
    }
}

/// Splits the sets by what was found behind their nodes, and puts it together in the new order.
fn read_in_order(
    sets: &mut Vec<Vec<NodeNumber>>,
    found: &mut BTreeMap<NodeNumber, Sphere>,
) -> Sphere {
    let mut all = Vec::new();
    let mut split = Vec::new();
    for set in sets.drain(..) {
        let known = set.into_iter();
        let mut known: Vec<_> = known
            .map(|node| (found.remove(&node).unwrap_or_default(), node))
            .collect();
        known.sort_by(|(one, _), (other, _)| other.cmp(one));
        let alike = known.chunk_by(|(one, _), (other, _)| one == other);
        split.extend(alike.map(|set| set.iter().map(|(_, node)| *node).collect()));
        all.extend(known.into_iter().flat_map(|(ranks, _)| ranks));
    }
    *sets = split;
    all
}
