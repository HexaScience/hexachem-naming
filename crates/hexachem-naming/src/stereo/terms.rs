//! The stereochemical terms of a name, in the order in which they are used.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::StereoTerm;

/// The terms of a name. The lists are used one after the other, so that a term without a position
/// does not take the centre that another one names.
/// `StereochemistryHandler.applyStereochemicalElements`
#[derive(Debug, Default)]
pub(super) struct Terms {
    /// Those with a position.
    pub(super) placed: Vec<NodeId>,
    /// `gluco` and the like.
    pub(super) sugar_prefixes: Vec<NodeId>,
    /// Those without a position.
    pub(super) unplaced: Vec<NodeId>,
    /// `rac` and `rel` for the whole compound.
    pub(super) whole: Vec<NodeId>,
}

impl Terms {
    pub(super) fn of(tree: &Tree, budget: &mut Budget) -> Result<Self, Refusal> {
        let mut terms = Self::default();
        for node in in_order(tree, budget)? {
            let Part::Stereo(term) = tree.part(node) else {
                continue;
            };
            let list = if !tree.node(node).locants.is_empty() {
                &mut terms.placed
            } else if matches!(term, StereoTerm::SugarPrefix(_)) {
                &mut terms.sugar_prefixes
            } else if matches!(term, StereoTerm::Racemic | StereoTerm::Relative) {
                &mut terms.whole
            } else {
                &mut terms.unplaced
            };
            list.push(node);
        }
        Ok(terms)
    }

    pub(super) fn is_empty(&self) -> bool {
        let lists = [
            &self.placed,
            &self.sugar_prefixes,
            &self.unplaced,
            &self.whole,
        ];
        lists.iter().all(|list| list.is_empty())
    }
}

/// The parts from right to left, each one after what it holds. Terms that stand side by side keep
/// the order of the name. `StructureBuilder.findStereochemistryElsInProcessingOrder`
fn in_order(tree: &Tree, budget: &mut Budget) -> Result<Vec<NodeId>, Refusal> {
    // A list that has each part before what it holds, from left to right, is the wanted order
    // read backwards.
    let mut found = Vec::new();
    let mut waiting = vec![Tree::root()];
    while let Some(node) = waiting.pop() {
        budget.spend(1)?;
        let children = tree.children(node).iter().rev().copied();
        let (terms, others): (Vec<_>, Vec<_>) =
            children.partition(|child| matches!(tree.part(*child), Part::Stereo(_)));
        found.extend(terms);
        waiting.extend(others);
    }
    found.reverse();
    Ok(found)
}

/// A term in a message, with its position when its letters do not have it: `2R` or `E at 3`.
pub(super) fn written(draft: &Draft, term: NodeId) -> String {
    let text = draft.title(term).trim_end_matches('-');
    match draft.tree.node(term).locants.first() {
        Some(locant) if !text.contains(locant.as_str()) => format!("{text} at {locant}"),
        _ => text.to_owned(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::symmetry::drawings::budget;
    use crate::tree::arena::Node;
    use crate::tree::part::BracketOrigin;
    use crate::tree::terms::{CisTrans, Fischer};

    #[test]
    fn terms_come_from_the_right_and_from_the_inside() {
        let mut tree = Tree::new("");
        let bracket = || Node::added(Part::Bracket(BracketOrigin::Written));
        let mut add = |parent, node| tree.append_new(parent, node).unwrap();
        let term = |text| Node::new(Part::Stereo(StereoTerm::CisTrans(CisTrans::Cis)), text);
        let left = add(Tree::root(), bracket());
        let right = add(Tree::root(), bracket());
        add(left, term("e"));
        let inside = add(left, bracket());
        add(left, term("f"));
        add(inside, term("c"));
        add(inside, term("d"));
        add(right, term("a"));
        add(right, term("b"));
        let order = in_order(&tree, &mut budget()).unwrap();
        let texts: Vec<_> = order
            .iter()
            .map(|id| tree.node(*id).text.as_ref())
            .collect();
        assert_eq!(texts, ["a", "b", "c", "d", "e", "f"]);
    }

    #[test]
    fn each_kind_has_its_list() {
        let mut tree = Tree::new("");
        let mut add = |term, position: Option<&str>| {
            let mut node = Node::new(Part::Stereo(term), "x");
            node.locants = position
                .map(crate::locant::Locant::from_normal)
                .into_iter()
                .collect();
            tree.append_new(Tree::root(), node).unwrap()
        };
        let whole = [
            add(StereoTerm::Racemic, None),
            add(StereoTerm::Relative, None),
        ];
        let unplaced = add(StereoTerm::OpenDoubleBond, None);
        let sugar = add(StereoTerm::SugarPrefix(vec![Fischer::Left]), None);
        let placed = add(StereoTerm::OpenDoubleBond, Some("2"));
        let terms = Terms::of(&tree, &mut budget()).unwrap();
        assert_eq!(terms.whole, whole);
        assert_eq!(terms.unplaced, [unplaced]);
        assert_eq!(terms.sugar_prefixes, [sugar]);
        assert_eq!(terms.placed, [placed]);
        assert!(!terms.is_empty());
        assert!(Terms::of(&Tree::new(""), &mut budget()).unwrap().is_empty());
    }
}
