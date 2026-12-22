//! The ways through a tree. None of them calls itself, so the depth of the brackets in a name does
//! not matter.

use std::iter;
use std::slice;

use super::arena::{NodeId, Tree};
use super::part::Part;

/// Everything inside a node, in the order of the name.
#[derive(Debug, Clone)]
pub(crate) struct Descendants<'tree> {
    tree: &'tree Tree,
    /// What is left at each level, the deepest last.
    levels: Vec<slice::Iter<'tree, NodeId>>,
}

impl Iterator for Descendants<'_> {
    type Item = NodeId;

    fn next(&mut self) -> Option<NodeId> {
        while let Some(level) = self.levels.last_mut() {
            if let Some(&node) = level.next() {
                self.levels.push(self.tree.children(node).iter());
                return Some(node);
            }
            self.levels.pop();
        }
        None
    }
}

impl Tree {
    /// Everything inside a node, without the node itself, in the order of the name: a part comes
    /// before what it holds.
    pub(crate) fn descendants(&self, node: NodeId) -> Descendants<'_> {
        Descendants {
            tree: self,
            levels: vec![self.children(node).iter()],
        }
    }

    /// The groups inside a node, in the order of the name.
    pub(crate) fn groups(&self, node: NodeId) -> impl Iterator<Item = NodeId> {
        self.descendants(node).filter(|id| self.is_group(*id))
    }

    /// What holds the node, then what holds that, up to the whole name.
    pub(crate) fn ancestors(&self, node: NodeId) -> impl Iterator<Item = NodeId> {
        iter::successors(self.parent(node), |above| self.parent(*above))
    }

    /// The words that belong together around a node. `OpsinTools.getParentWordRule`
    pub(crate) fn word_group_of(&self, node: NodeId) -> Option<NodeId> {
        self.ancestors(node)
            .find(|above| matches!(self.part(*above), Part::Words(_)))
    }

    /// The parts behind a node with the same parent, the nearest first.
    pub(crate) fn siblings_after(&self, node: NodeId) -> impl Iterator<Item = NodeId> {
        let siblings = self.siblings(node).iter().copied();
        siblings.skip_while(move |other| *other != node).skip(1)
    }

    /// The parts in front of a node with the same parent, the nearest first.
    pub(crate) fn siblings_before(&self, node: NodeId) -> impl Iterator<Item = NodeId> {
        let siblings = self.siblings(node).iter().rev().copied();
        siblings.skip_while(move |other| *other != node).skip(1)
    }

    pub(crate) fn next_sibling(&self, node: NodeId) -> Option<NodeId> {
        self.siblings_after(node).next()
    }

    pub(crate) fn previous_sibling(&self, node: NodeId) -> Option<NodeId> {
        self.siblings_before(node).next()
    }

    /// The nearest part behind a node that holds nothing, also outside its parent. It does not
    /// leave the group of words. `OpsinTools.getNext`
    pub(crate) fn next_leaf(&self, node: NodeId) -> Option<NodeId> {
        let next = self
            .upwards(node, |parent| !matches!(parent, Part::Name { .. }))
            .find_map(|id| self.next_sibling(id))?;
        Some(self.deepest(next, <[NodeId]>::first))
    }

    /// The nearest part in front of a node that holds nothing, also outside its parent. It does
    /// not leave the group of words. `OpsinTools.getPrevious`
    pub(crate) fn previous_leaf(&self, node: NodeId) -> Option<NodeId> {
        self.leaf_before(node, |parent| !matches!(parent, Part::Name { .. }))
    }

    /// The first group of the next part that has one, for a group or for what holds it. It may
    /// find a group of the next word. `OpsinTools.getNextGroup`
    pub(crate) fn next_group(&self, node: NodeId) -> Option<NodeId> {
        let start = self.around_group(node)?;
        iter::successors(self.next_leaf(start), |leaf| self.next_leaf(*leaf)).find_map(|leaf| {
            let mut near = self.siblings(leaf).iter().copied();
            near.find(|id| self.is_group(*id))
        })
    }

    /// The last group of the previous part that has one, for a group or for what holds it. It
    /// stays in the word. `OpsinTools.getPreviousGroup`
    pub(crate) fn previous_group(&self, node: NodeId) -> Option<NodeId> {
        let before = |id| self.leaf_before(id, |parent| !matches!(parent, Part::Words(_)));
        let start = self.around_group(node)?;
        iter::successors(before(start), |leaf| before(*leaf)).find_map(|leaf| {
            let mut near = self.siblings(leaf).iter().rev().copied();
            near.find(|id| self.is_group(*id))
        })
    }

    fn siblings(&self, node: NodeId) -> &[NodeId] {
        self.parent(node)
            .map_or(&[], |parent| self.children(parent))
    }

    fn is_group(&self, node: NodeId) -> bool {
        matches!(self.part(node), Part::Group(_))
    }

    /// The node, then what holds it, as long as `inside` accepts the parent.
    fn upwards(
        &self,
        node: NodeId,
        inside: impl Fn(&Part) -> bool,
    ) -> impl Iterator<Item = NodeId> {
        iter::once(node)
            .chain(self.ancestors(node))
            .take_while(move |id| {
                self.parent(*id)
                    .is_some_and(|parent| inside(self.part(parent)))
            })
    }

    fn leaf_before(&self, node: NodeId, inside: impl Fn(&Part) -> bool) -> Option<NodeId> {
        let previous = self
            .upwards(node, inside)
            .find_map(|id| self.previous_sibling(id))?;
        Some(self.deepest(previous, <[NodeId]>::last))
    }

    /// The part that holds a group, or the part itself when it is not a group.
    fn around_group(&self, node: NodeId) -> Option<NodeId> {
        if self.is_group(node) {
            self.parent(node)
        } else {
            Some(node)
        }
    }

    fn deepest(&self, from: NodeId, choose: impl Fn(&[NodeId]) -> Option<&NodeId>) -> NodeId {
        let deeper = |id: &NodeId| choose(self.children(*id)).copied();
        iter::successors(Some(from), deeper).last().unwrap_or(from)
    }
}

#[cfg(test)]
mod tests {
    use std::thread;

    use super::*;
    use crate::budget::Budget;
    use crate::options::Limits;
    use crate::tree::arena::Node;
    use crate::tree::groups::{Group, GroupKind, GroupSubkind, Notation};
    use crate::tree::part::BracketOrigin;
    use crate::tree::word_rules::{Word, WordGroup, WordKind, WordRule};

    fn group(name: &str) -> Node {
        let kind = GroupKind::Substituent;
        let group = Group::new(kind, GroupSubkind::Substituent, Notation::new("C"));
        Node::new(Part::Group(Box::new(group)), name)
    }

    fn texts(tree: &Tree, nodes: impl Iterator<Item = NodeId>) -> Vec<&str> {
        nodes.map(|id| tree.node(id).text.as_ref()).collect()
    }

    fn text(tree: &Tree, node: Option<NodeId>) -> Option<&str> {
        node.map(|id| tree.node(id).text.as_ref())
    }

    /// `(chloro-methyl)benzene acetate`: two words in one group of words.
    fn two_words() -> (Tree, Vec<NodeId>) {
        let mut tree = Tree::new("whole");
        let words = Part::Words(WordGroup {
            rule: WordRule::Ester,
            amount: None,
        });
        let word = |name| {
            let kind = WordKind::Full;
            let is_salt = false;
            Node::new(Part::Word(Word { kind, is_salt }), name)
        };
        let mut add = |parent, node| tree.append_new(parent, node).unwrap();
        let words = add(Tree::root(), Node::new(words, "words"));
        let first = add(words, word("first"));
        let bracket = add(
            first,
            Node::new(Part::Bracket(BracketOrigin::Written), "bracket"),
        );
        let chloro_part = add(bracket, Node::new(Part::Substituent, "chloro part"));
        let chloro = add(chloro_part, group("chloro"));
        add(chloro_part, Node::new(Part::Hyphen, "-"));
        let methyl_part = add(bracket, Node::new(Part::Substituent, "methyl part"));
        let methyl = add(methyl_part, group("methyl"));
        let root = add(first, Node::new(Part::Root, "root"));
        let benzene = add(root, group("benzene"));
        let second = add(words, word("second"));
        let other_root = add(second, Node::new(Part::Root, "other root"));
        let acetate = add(other_root, group("acetate"));
        (tree, vec![words, chloro, methyl, benzene, acetate])
    }

    #[test]
    fn a_walk_follows_the_name() {
        let (tree, _) = two_words();
        let all = texts(&tree, tree.descendants(Tree::root()));
        let expected = [
            "words",
            "first",
            "bracket",
            "chloro part",
            "chloro",
            "-",
            "methyl part",
            "methyl",
            "root",
            "benzene",
            "second",
            "other root",
            "acetate",
        ];
        assert_eq!(all, expected);
        let groups = texts(&tree, tree.groups(Tree::root()));
        assert_eq!(groups, ["chloro", "methyl", "benzene", "acetate"]);
    }

    #[test]
    fn leaves_are_found_outside_the_parent() {
        let (tree, ids) = two_words();
        let [words, chloro, methyl, benzene, acetate] = ids[..] else {
            panic!("five nodes");
        };
        assert_eq!(text(&tree, tree.next_leaf(chloro)), Some("-"));
        assert_eq!(text(&tree, tree.next_leaf(methyl)), Some("benzene"));
        assert_eq!(text(&tree, tree.next_leaf(benzene)), Some("acetate"));
        assert_eq!(tree.next_leaf(acetate), None);
        assert_eq!(tree.next_leaf(words), None);
        assert_eq!(text(&tree, tree.previous_leaf(acetate)), Some("benzene"));
        assert_eq!(text(&tree, tree.previous_leaf(methyl)), Some("-"));
        assert_eq!(tree.previous_leaf(chloro), None);
        assert_eq!(tree.word_group_of(chloro), Some(words));
    }

    /// `OpsinTools.getNextGroup` leaves the word, and `getPreviousGroup` does not.
    #[test]
    fn groups_are_found_from_group_to_group() {
        let (tree, ids) = two_words();
        let [words, chloro, methyl, benzene, acetate] = ids[..] else {
            panic!("five nodes");
        };
        assert_eq!(tree.next_group(chloro), Some(methyl));
        assert_eq!(tree.next_group(methyl), Some(benzene));
        assert_eq!(tree.next_group(benzene), Some(acetate));
        assert_eq!(tree.next_group(acetate), None);
        assert_eq!(tree.previous_group(acetate), None);
        assert_eq!(tree.previous_group(benzene), Some(methyl));
        assert_eq!(tree.previous_group(methyl), Some(chloro));
        assert_eq!(tree.previous_group(words), None);
    }

    #[test]
    fn siblings_come_nearest_first() {
        let mut tree = Tree::new("");
        let ids = ["a", "b", "c", "d"].map(|name| {
            let node = Node::new(Part::Hyphen, name);
            tree.append_new(Tree::root(), node).unwrap()
        });
        assert_eq!(texts(&tree, tree.siblings_after(ids[1])), ["c", "d"]);
        assert_eq!(texts(&tree, tree.siblings_before(ids[2])), ["b", "a"]);
        assert_eq!(tree.next_sibling(ids[3]), None);
        assert_eq!(tree.previous_sibling(ids[0]), None);
        assert_eq!(tree.next_sibling(Tree::root()), None);
    }

    /// The reader promises little stack. The bound is far below the 1 MB of package N.
    #[test]
    fn ten_thousand_nested_brackets_need_little_stack() {
        const DEPTH: usize = 10_000;
        let work = || {
            let mut tree = Tree::new("deep");
            let mut inside = Tree::root();
            for _ in 0..DEPTH {
                let bracket = Node::added(Part::Bracket(BracketOrigin::Written));
                inside = tree.append_new(inside, bracket).unwrap();
            }
            let last = tree.append_new(inside, group("methyl")).unwrap();
            assert_eq!(tree.descendants(Tree::root()).count(), DEPTH + 1);
            assert_eq!(tree.ancestors(last).count(), DEPTH + 1);
            assert_eq!(tree.next_leaf(last), None);
            assert_eq!(tree.previous_group(last), None);
            assert_eq!(tree.next_group(last), None);
            let mut budget = Budget::new(&Limits::default());
            let outer = tree.children(Tree::root())[0];
            let copied = tree.copy(outer, &mut budget).unwrap();
            assert_eq!(copied.len(), DEPTH + 1);
            assert_eq!(tree.descendants(copied[0].1).count(), DEPTH);
            assert_ne!(format!("{tree:?}"), "");
        };
        let small = thread::Builder::new().stack_size(64 * 1024);
        small.spawn(work).unwrap().join().unwrap();
    }
}
