//! Which neighbour of an atom comes first: rules 1 and 2 of Cahn, Ingold and Prelog.

use std::cmp::{Ordering, Reverse};
use std::collections::VecDeque;

use super::digraph::{Digraph, Drawing, NodeNumber, Rank, Rule, is_comparable};
use super::environments::Environments;
use super::picture::{Picture, Spot};
use crate::budget::Budget;
use crate::fragment::atoms::Place;
use crate::reading::Refusal;

/// The neighbours of an atom in the order of their priorities.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Ranking {
    /// The highest first.
    Sorted(Vec<Place>),
    Open(Unranked),
}

/// Why the neighbours have no order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Unranked {
    /// Two are alike by rules 1 and 2. Only the configurations behind them can differ, which is
    /// what rules 3 to 5 are about.
    LaterRules,
    /// The order changes with the double bonds that an aromatic ring is drawn with.
    Drawing,
    /// An isotope of about the atomic weight stands against the element as it is found.
    MassNumber,
}

/// The nodes of one sphere, in sets of equal rank, the highest set first.
type Sets = Vec<Vec<NodeNumber>>;

/// Sorts neighbours of `centre`, the highest first.
pub(super) fn rank(
    picture: &Picture,
    environments: &Environments,
    centre: Spot,
    neighbours: &[Spot],
    budget: &mut Budget,
) -> Result<Ranking, Refusal> {
    // Neighbours of the same class would only be told apart at the end of the whole tree, which
    // can be very long in a cage, and then not at all.
    for (number, one) in neighbours.iter().enumerate() {
        let mut others = neighbours.iter().skip(number + 1);
        if others.any(|other| environments.same(*one, *other)) {
            return Ok(Ranking::Open(Unranked::LaterRules));
        }
    }
    let mut sorted: Option<Vec<Spot>> = None;
    for drawing in [Drawing::AsBuilt, Drawing::Highest, Drawing::Lowest] {
        let mut comparison = Comparison {
            graph: Digraph::new(picture, centre, drawing),
            masses: masses(picture),
        };
        let order = match comparison.sort(neighbours, budget)? {
            Ok(order) => order,
            Err(reason) => return Ok(Ranking::Open(reason)),
        };
        if sorted.as_ref().is_some_and(|known| *known != order) {
            return Ok(Ranking::Open(Unranked::Drawing));
        }
        sorted = Some(order);
        if !comparison.graph.met_other_drawings {
            break;
        }
    }
    let sorted = sorted.unwrap_or_default();
    let places = sorted.iter().map(|spot| picture.at(*spot).place);
    Ok(Ranking::Sorted(places.collect()))
}

/// What rule 2 can do in a picture.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Masses {
    /// There is no isotope.
    AllUsual,
    Comparable,
    Unclear,
}

fn masses(picture: &Picture) -> Masses {
    let mut found = Masses::AllUsual;
    for spot in picture.spots() {
        let atom = picture.at(spot);
        let (Some(element), Some(isotope)) = (atom.element, atom.isotope) else {
            continue;
        };
        found = Masses::Comparable;
        let as_found = |spot| {
            let other = picture.at(spot);
            other.element == Some(element) && other.isotope.is_none()
        };
        if !is_comparable(element, isotope) && picture.spots().any(as_found) {
            return Masses::Unclear;
        }
    }
    found
}

/// The comparison of the neighbours of one atom.
#[derive(Debug)]
struct Comparison<'a> {
    graph: Digraph<'a>,
    masses: Masses,
}

impl Comparison<'_> {
    /// Puts each neighbour before the first one that it beats.
    fn sort(
        &mut self,
        neighbours: &[Spot],
        budget: &mut Budget,
    ) -> Result<Result<Vec<Spot>, Unranked>, Refusal> {
        let mut sorted: Vec<(Spot, NodeNumber)> = Vec::new();
        for spot in neighbours {
            let node = self.graph.branch(*spot);
            let mut place = 0;
            for (_, other) in &sorted {
                match self.compare(node, *other, budget)? {
                    Ok(Ordering::Greater) => break,
                    Ok(Ordering::Less | Ordering::Equal) => place += 1,
                    Err(reason) => return Ok(Err(reason)),
                }
            }
            sorted.insert(place, (*spot, node));
        }
        Ok(Ok(sorted.into_iter().map(|(spot, _)| spot).collect()))
    }

    /// `CipSequenceRules.SortByCipOrder.compare`
    fn compare(
        &mut self,
        first: NodeNumber,
        second: NodeNumber,
        budget: &mut Budget,
    ) -> Result<Result<Ordering, Unranked>, Refusal> {
        for rule in [Rule::AtomicNumber, Rule::Copies, Rule::Mass] {
            if rule == Rule::Mass {
                match self.masses {
                    Masses::AllUsual => break,
                    Masses::Comparable => {}
                    Masses::Unclear => return Ok(Err(Unranked::MassNumber)),
                }
            }
            let order = self.compare_by(rule, [first, second], budget)?;
            if order != Ordering::Equal {
                return Ok(Ok(order));
            }
        }
        Ok(Err(Unranked::LaterRules))
    }

    /// Goes outwards sphere by sphere, and inside a sphere from the highest branch to the lowest.
    fn compare_by(
        &mut self,
        rule: Rule,
        [first, second]: [NodeNumber; 2],
        budget: &mut Budget,
    ) -> Result<Ordering, Refusal> {
        let order = self
            .graph
            .rank(first, rule)
            .cmp(&self.graph.rank(second, rule));
        if order != Ordering::Equal {
            return Ok(order);
        }
        let mut waiting = VecDeque::from([(vec![first], vec![second])]);
        while let Some((first, second)) = waiting.pop_front() {
            let (first_ranks, first_sets) = self.next_sphere(&first, rule, budget)?;
            let (second_ranks, second_sets) = self.next_sphere(&second, rule, budget)?;
            let order = first_ranks.cmp(&second_ranks);
            if order != Ordering::Equal {
                return Ok(order);
            }
            waiting.extend(first_sets.into_iter().zip(second_sets));
        }
        Ok(Ordering::Equal)
    }

    /// The ranks of what follows a set of equal nodes, and the same nodes in sets of equal rank.
    ///
    /// The ranks are one list for each node of the set, the highest list first. `Vec` compares
    /// them as the rules do: at the first difference, and else the longer one is higher.
    /// `compareAtNextLevel` and `formListsWithSamePriority`
    fn next_sphere(
        &mut self,
        set: &[NodeNumber],
        rule: Rule,
        budget: &mut Budget,
    ) -> Result<(Vec<Vec<Rank>>, Sets), Refusal> {
        let mut lists = Vec::new();
        for node in set {
            let next = self.graph.next(*node, budget)?;
            budget.spend(u64::try_from(next.len() + 1).unwrap_or(u64::MAX))?;
            let ranked = next
                .iter()
                .map(|node| (self.graph.rank(*node, rule), *node));
            let mut ranked: Vec<_> = ranked.collect();
            ranked.sort_by_key(|(rank, _)| Reverse(*rank));
            let ranks: Vec<_> = ranked.iter().map(|(rank, _)| *rank).collect();
            lists.push((ranks, ranked));
        }
        lists.sort_by(|(one, _), (other, _)| other.cmp(one));
        let mut sets = Vec::new();
        for equal in lists.chunk_by(|(one, _), (other, _)| one == other) {
            let nodes = equal.iter().flat_map(|(_, ranked)| ranked);
            let mut nodes: Vec<_> = nodes.copied().collect();
            nodes.sort_by_key(|(rank, _)| Reverse(*rank));
            let same = nodes.chunk_by(|(one, _), (other, _)| one == other);
            sets.extend(same.map(|set| set.iter().map(|(_, node)| *node).collect()));
        }
        Ok((lists.into_iter().map(|(ranks, _)| ranks).collect(), sets))
    }
}
