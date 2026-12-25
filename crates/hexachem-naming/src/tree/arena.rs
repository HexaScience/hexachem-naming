//! The list of nodes, and the ways to change it.

use super::part::Part;
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;

/// A node of a [`Tree`]. The number of a removed node is never used again.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct NodeId(usize);

/// The parts of one interpretation of a name. The first node holds all the others.
///
/// A [`NodeId`] belongs to the tree that made it. With the number of another tree, a question
/// finds an empty [`Part::Hyphen`], which has no meaning, and a change is lost or refused.
#[derive(Debug)]
pub(crate) struct Tree {
    places: Vec<Place>,
    /// What a wrong number finds.
    nowhere: Place,
    pub(crate) surroundings: Surroundings,
    /// Whether a sign such as `; ` or `compound with` separates the compounds of the name.
    pub(crate) is_list: bool,
}

/// What stands around the text of a tree.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Surroundings {
    /// The text is the whole name.
    Alone,
    /// The text is one part of a salt such as `dipotassium;sulfate`, and the others are read by
    /// themselves. Words that need another compound beside them have one.
    InSalt,
}

#[derive(Debug)]
struct Place {
    node: Node,
    parent: Option<NodeId>,
    children: Vec<NodeId>,
}

/// A part of a name, with what any part may have.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Node {
    pub(crate) part: Part,
    /// The letters of the name that gave this part. Empty for a part that a rule added.
    pub(crate) text: Box<str>,
    /// Letters after this part that the grammar reads and that mean nothing, as the `e` of
    /// `propane-1,2-diol`.
    pub(crate) skipped: Box<str>,
    /// The positions that were given to this part. A part that a multiplier applies to may have
    /// several. The positions as a part of the name are [`Part::Locants`].
    pub(crate) locants: Vec<Locant>,
    /// How many times a word, a substituent, a root or a bracket is there, until the copies are
    /// made.
    pub(crate) copies: Option<u16>,
    /// The positions where a multiplied part binds to what multiplies it.
    pub(crate) inner: InnerPositions,
    /// Whether the part is a copy that a multiplier asked for.
    pub(crate) multiplied: bool,
}

/// Where a multiplied part binds, as `4,4'` in `4,4'-methylenedibenzoic acid`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum InnerPositions {
    /// The part is not multiplied in this way.
    None,
    /// The name leaves them to the usual rule.
    Usual,
    /// The name gives them.
    Given(Vec<Locant>),
}

impl Node {
    /// A part with the letters that gave it.
    pub(crate) fn new(part: Part, text: &str) -> Self {
        Self {
            part,
            text: text.into(),
            skipped: Box::default(),
            locants: Vec::new(),
            copies: None,
            inner: InnerPositions::None,
            multiplied: false,
        }
    }

    /// A part that a rule adds, without letters.
    pub(crate) fn added(part: Part) -> Self {
        Self::new(part, "")
    }
}

impl Place {
    fn detached(node: Node) -> Self {
        Self {
            node,
            parent: None,
            children: Vec::new(),
        }
    }
}

impl Tree {
    /// A tree with the whole name and nothing in it.
    pub(crate) fn new(name: &str) -> Self {
        Self {
            places: vec![Place::detached(Node::new(
                Part::Name { is_salt: false },
                name,
            ))],
            nowhere: Place::detached(Node::added(Part::Hyphen)),
            surroundings: Surroundings::Alone,
            is_list: false,
        }
    }

    /// The whole name.
    pub(crate) const fn root() -> NodeId {
        NodeId(0)
    }

    pub(crate) fn node(&self, id: NodeId) -> &Node {
        &self.place(id).node
    }

    pub(crate) fn node_mut(&mut self, id: NodeId) -> &mut Node {
        &mut self.place_mut(id).node
    }

    /// Short for `node(id).part`.
    pub(crate) fn part(&self, id: NodeId) -> &Part {
        &self.node(id).part
    }

    /// What holds the node. `None` for the whole name and for a node that has no place yet.
    pub(crate) fn parent(&self, id: NodeId) -> Option<NodeId> {
        self.place(id).parent
    }

    /// What the node holds, in the order of the name.
    pub(crate) fn children(&self, id: NodeId) -> &[NodeId] {
        &self.place(id).children
    }

    /// Makes a node that has no place yet. Give it one with [`Tree::append`] or one of the
    /// `put` functions.
    pub(crate) fn add(&mut self, node: Node) -> NodeId {
        let id = NodeId(self.places.len());
        self.places.push(Place::detached(node));
        id
    }

    /// Makes a node at the end of `parent`.
    pub(crate) fn append_new(&mut self, parent: NodeId, node: Node) -> Result<NodeId, Refusal> {
        let id = self.add(node);
        self.append(parent, id)?;
        Ok(id)
    }

    /// Moves a node with all it holds to the end of `parent`.
    ///
    /// Every move takes the node away from its old place first, and is refused when the node would
    /// stand inside itself.
    pub(crate) fn append(&mut self, parent: NodeId, node: NodeId) -> Result<(), Refusal> {
        self.put(parent, node, |children| Some(children.len()))
    }

    /// Moves a node with all it holds to the start of `parent`.
    pub(crate) fn prepend(&mut self, parent: NodeId, node: NodeId) -> Result<(), Refusal> {
        self.put(parent, node, |_| Some(0))
    }

    /// Moves a node with all it holds in front of `sibling`.
    pub(crate) fn put_before(&mut self, sibling: NodeId, node: NodeId) -> Result<(), Refusal> {
        let parent = self.parent(sibling).ok_or_else(misplaced)?;
        self.put(parent, node, |children| index_of(children, sibling))
    }

    /// Moves a node with all it holds behind `sibling`.
    pub(crate) fn put_after(&mut self, sibling: NodeId, node: NodeId) -> Result<(), Refusal> {
        let parent = self.parent(sibling).ok_or_else(misplaced)?;
        self.put(parent, node, |children| {
            index_of(children, sibling).map(|index| index + 1)
        })
    }

    /// Puts `new` where `old` was, and takes `old` out of the tree.
    pub(crate) fn replace(&mut self, old: NodeId, new: NodeId) -> Result<(), Refusal> {
        self.put_before(old, new)?;
        self.detach(old);
        Ok(())
    }

    /// Puts a new node in the place of a row of siblings, which it holds from then on. One step
    /// for the whole row: to move them one by one takes a search through all siblings for each.
    pub(crate) fn wrap(
        &mut self,
        [first, last]: [NodeId; 2],
        node: Node,
    ) -> Result<NodeId, Refusal> {
        let parent = self.parent(first).ok_or_else(misplaced)?;
        let place = |id| self.children(parent).iter().position(|child| *child == id);
        let (start, end) = place(first).zip(place(last)).ok_or_else(misplaced)?;
        if start > end {
            return Err(misplaced());
        }
        let holder = self.add(node);
        let children = &mut self.place_mut(parent).children;
        let row: Vec<_> = children.splice(start..=end, [holder]).collect();
        for child in &row {
            self.place_mut(*child).parent = Some(holder);
        }
        let place = self.place_mut(holder);
        place.parent = Some(parent);
        place.children = row;
        Ok(holder)
    }

    /// Takes a node with all it holds out of the tree. It can be put back later.
    pub(crate) fn detach(&mut self, node: NodeId) {
        if let Some(parent) = self.place_mut(node).parent.take() {
            self.place_mut(parent)
                .children
                .retain(|child| *child != node);
        }
    }

    /// Copies a node with all it holds. The copy has no place yet. The result lists each node with
    /// its copy, the node itself first, then the others in the order of the name.
    ///
    /// This copies letters only. For a part that has atoms already, use `Draft::copy`.
    pub(crate) fn copy(
        &mut self,
        node: NodeId,
        budget: &mut Budget,
    ) -> Result<Vec<(NodeId, NodeId)>, Refusal> {
        // Each copied child is written at the end of its parent's copy, so a list replaces the
        // recursion and the order stays.
        let mut pairs = Vec::new();
        let mut waiting = vec![(node, None)];
        while let Some((original, parent)) = waiting.pop() {
            budget.spend(1)?;
            let copy = self.add(self.node(original).clone());
            if let Some(parent) = parent {
                self.place_mut(copy).parent = Some(parent);
                self.place_mut(parent).children.push(copy);
            }
            let children = self.children(original).iter().rev();
            waiting.extend(children.map(|child| (*child, Some(copy))));
            pairs.push((original, copy));
        }
        Ok(pairs)
    }

    fn put(
        &mut self,
        parent: NodeId,
        node: NodeId,
        index: impl FnOnce(&[NodeId]) -> Option<usize>,
    ) -> Result<(), Refusal> {
        let known = parent.0 < self.places.len() && node.0 < self.places.len();
        // Only a node that holds something can stand above its new parent.
        let circle = parent == node
            || !self.children(node).is_empty() && self.ancestors(parent).any(|above| above == node);
        // The whole name stays at the top.
        if !known || circle || node == Self::root() {
            return Err(misplaced());
        }
        self.detach(node);
        let children = &mut self.place_mut(parent).children;
        // `None` when the sibling is the moved node itself.
        let index = index(children).ok_or_else(misplaced)?;
        children.insert(index, node);
        self.place_mut(node).parent = Some(parent);
        Ok(())
    }

    fn place(&self, id: NodeId) -> &Place {
        self.places.get(id.0).unwrap_or(&self.nowhere)
    }

    fn place_mut(&mut self, id: NodeId) -> &mut Place {
        if let Some(place) = self.places.get_mut(id.0) {
            return place;
        }
        self.nowhere = Place::detached(Node::added(Part::Hyphen));
        &mut self.nowhere
    }
}

fn index_of(children: &[NodeId], node: NodeId) -> Option<usize> {
    children.iter().position(|child| *child == node)
}

fn misplaced() -> Refusal {
    Refusal::Contradiction("a part of the name has no place among the others".to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::options::Limits;
    use crate::reading::Limit;
    use crate::tree::part::BracketOrigin;

    fn hyphen(name: &str) -> Node {
        Node::new(Part::Hyphen, name)
    }

    fn texts(tree: &Tree, parent: NodeId) -> Vec<&str> {
        let children = tree.children(parent).iter();
        children.map(|id| tree.node(*id).text.as_ref()).collect()
    }

    fn row(names: &[&str]) -> (Tree, Vec<NodeId>) {
        let mut tree = Tree::new("whole");
        let mut ids = Vec::new();
        for name in names {
            ids.push(tree.append_new(Tree::root(), hyphen(name)).unwrap());
        }
        (tree, ids)
    }

    #[test]
    fn a_node_moves_to_its_new_place() {
        let (mut tree, ids) = row(&["a", "b", "c"]);
        tree.put_before(ids[0], ids[2]).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["c", "a", "b"]);
        tree.put_after(ids[1], ids[2]).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["a", "b", "c"]);
        tree.prepend(Tree::root(), ids[1]).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["b", "a", "c"]);
        tree.append(ids[0], ids[1]).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["a", "c"]);
        assert_eq!(texts(&tree, ids[0]), ["b"]);
        assert_eq!(tree.parent(ids[1]), Some(ids[0]));
    }

    #[test]
    fn a_node_can_be_taken_out_and_replaced() {
        let (mut tree, ids) = row(&["a", "b", "c"]);
        tree.detach(ids[1]);
        assert_eq!(texts(&tree, Tree::root()), ["a", "c"]);
        assert_eq!(tree.parent(ids[1]), None);
        tree.replace(ids[0], ids[1]).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["b", "c"]);
        assert_eq!(tree.parent(ids[0]), None);
    }

    #[test]
    fn a_row_of_siblings_gets_a_part_around_it() {
        let (mut tree, ids) = row(&["a", "b", "c", "d"]);
        let holder = tree.wrap([ids[1], ids[2]], hyphen("holder")).unwrap();
        assert_eq!(texts(&tree, Tree::root()), ["a", "holder", "d"]);
        assert_eq!(texts(&tree, holder), ["b", "c"]);
        assert_eq!(tree.parent(holder), Some(Tree::root()));
        assert_eq!(tree.parent(ids[2]), Some(holder));
        // The wrong order, two parents, and the whole name.
        let refused = Err(misplaced());
        assert_eq!(tree.wrap([ids[3], ids[0]], hyphen("")), refused);
        assert_eq!(tree.wrap([ids[0], ids[1]], hyphen("")), refused);
        assert_eq!(tree.wrap([Tree::root(), Tree::root()], hyphen("")), refused);
        assert_eq!(texts(&tree, Tree::root()), ["a", "holder", "d"]);
    }

    #[test]
    fn a_node_never_stands_inside_itself() {
        let (mut tree, ids) = row(&["a"]);
        let inner = tree.append_new(ids[0], hyphen("inner")).unwrap();
        let refused = Err(misplaced());
        assert_eq!(tree.append(inner, ids[0]), refused);
        assert_eq!(tree.append(ids[0], ids[0]), refused);
        assert_eq!(tree.append(ids[0], Tree::root()), refused);
        assert_eq!(texts(&tree, Tree::root()), ["a"]);
        assert_eq!(texts(&tree, ids[0]), ["inner"]);
    }

    #[test]
    fn a_node_without_a_parent_has_no_place_beside_it() {
        let (mut tree, ids) = row(&["a"]);
        let free = tree.add(hyphen("free"));
        assert_eq!(tree.put_after(free, ids[0]), Err(misplaced()));
        assert_eq!(tree.put_before(Tree::root(), ids[0]), Err(misplaced()));
        assert_eq!(texts(&tree, Tree::root()), ["a"]);
    }

    #[test]
    fn a_number_of_another_tree_changes_nothing() {
        let (_, ids) = row(&["a", "b", "c"]);
        let mut tree = Tree::new("other");
        tree.node_mut(ids[2]).text = "changed".into();
        assert_eq!(tree.append(Tree::root(), ids[2]), Err(misplaced()));
        assert_eq!(tree.append_new(ids[2], hyphen("d")), Err(misplaced()));
        assert_eq!(tree.children(Tree::root()), []);
        assert_eq!(tree.part(ids[2]), &Part::Hyphen);
    }

    #[test]
    fn a_copy_has_the_same_parts_in_the_same_order() {
        let mut tree = Tree::new("whole");
        let bracket = Node::added(Part::Bracket(BracketOrigin::Implied));
        let outer = tree.append_new(Tree::root(), bracket).unwrap();
        let first = tree.append_new(outer, hyphen("first")).unwrap();
        tree.append_new(first, hyphen("inside")).unwrap();
        tree.append_new(outer, hyphen("second")).unwrap();
        let mut budget = Budget::new(&Limits::default());
        let pairs = tree.copy(outer, &mut budget).unwrap();
        assert_eq!(pairs.len(), 4);
        assert_eq!(pairs[0].0, outer);
        for (original, copy) in &pairs {
            assert_eq!(tree.node(*original), tree.node(*copy));
        }
        let copy = pairs[0].1;
        assert_eq!(tree.parent(copy), None);
        assert_eq!(texts(&tree, copy), ["first", "second"]);
        assert_eq!(texts(&tree, tree.children(copy)[0]), ["inside"]);
        let originals = pairs[1..].iter().map(|(original, _)| *original);
        assert!(originals.eq(tree.descendants(outer)));
    }

    #[test]
    fn a_copy_is_paid_for() {
        let (mut tree, _) = row(&["a", "b", "c"]);
        let limits = Limits {
            max_work: 3,
            ..Limits::default()
        };
        let refused = Err(Refusal::LimitReached(Limit::Work));
        assert_eq!(tree.copy(Tree::root(), &mut Budget::new(&limits)), refused);
    }
}
