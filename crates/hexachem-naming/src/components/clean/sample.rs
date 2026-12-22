//! Small trees for the tests of this step.

use std::sync::LazyLock;

use super::clean;
use crate::budget::Budget;
use crate::fragment::fragments::FragmentKind;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::notation::draw::fragment;
use crate::options::Limits;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::{Infix, InfixTarget, Suffix, SuffixKind, SuffixShape};
use crate::tree::terms::{LocantStyle, Multiplier, MultiplierKind};
use crate::tree::word_rules::{Word, WordGroup, WordKind, WordRule};
use crate::vocabulary::Vocabulary;

pub(super) static VOCABULARY: LazyLock<Vocabulary> = LazyLock::new(|| Vocabulary::load().unwrap());

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

/// A name of one word group with one word.
pub(super) struct Sample {
    pub(super) tree: Tree,
    pub(super) word: NodeId,
}

impl Sample {
    pub(super) fn new(rule: WordRule) -> Self {
        let mut tree = Tree::new("a test");
        let words = Part::Words(WordGroup { rule, amount: None });
        let words = tree.append_new(Tree::root(), Node::added(words)).unwrap();
        let word = Part::Word(Word {
            kind: WordKind::Full,
            is_salt: false,
        });
        let word = tree.append_new(words, Node::added(word)).unwrap();
        Self { tree, word }
    }

    /// Puts a substituent or a root at the end of the word.
    pub(super) fn with(mut self, holder: Part, parts: impl IntoIterator<Item = Node>) -> Self {
        let holder = self
            .tree
            .append_new(self.word, Node::added(holder))
            .unwrap();
        for part in parts {
            self.tree.append_new(holder, part).unwrap();
        }
        self
    }

    pub(super) fn clean(mut self) -> Result<Self, Refusal> {
        clean(&mut self.tree, &VOCABULARY, &mut budget())?;
        Ok(self)
    }

    /// The part at a place, as `[1, 0]` for the first part of the second substituent.
    pub(super) fn id(&self, path: &[usize]) -> NodeId {
        path.iter()
            .fold(self.word, |node, place| self.tree.children(node)[*place])
    }

    pub(super) fn node(&self, path: &[usize]) -> &Node {
        self.tree.node(self.id(path))
    }

    pub(super) fn group(&self, path: &[usize]) -> &Group {
        self.node(path).part.group().unwrap()
    }

    pub(super) fn structure(&self, path: &[usize]) -> &str {
        self.group(path).structure.as_str()
    }

    pub(super) fn suffix(&self, path: &[usize]) -> &Suffix {
        self.node(path).part.suffix().unwrap()
    }

    /// The texts of the parts of a substituent, or the positions for a list that was read.
    pub(super) fn texts(&self, path: &[usize]) -> Vec<String> {
        texts(&self.tree, self.id(path))
    }
}

pub(super) fn texts(tree: &Tree, holder: NodeId) -> Vec<String> {
    let text = |id: &NodeId| {
        if let Part::Locants { at, .. } = tree.part(*id) {
            listed(at)
        } else {
            tree.node(*id).text.to_string()
        }
    };
    tree.children(holder).iter().map(text).collect()
}

pub(super) fn listed(at: &[Locant]) -> String {
    at.iter().map(Locant::as_str).collect::<Vec<_>>().join(",")
}

/// A name of one substituent.
pub(super) fn substituent(parts: impl IntoIterator<Item = Node>) -> Sample {
    Sample::new(WordRule::Simple).with(Part::Substituent, parts)
}

/// A name of one root.
pub(super) fn root(parts: impl IntoIterator<Item = Node>) -> Sample {
    Sample::new(WordRule::Simple).with(Part::Root, parts)
}

pub(super) fn is_refused(sample: Sample) -> bool {
    matches!(sample.clean(), Err(Refusal::Contradiction(_)))
}

pub(super) fn is_not_covered(sample: Sample) -> bool {
    matches!(sample.clean(), Err(Refusal::NotCovered(_)))
}

pub(super) fn written(positions: &str) -> Node {
    Node::new(Part::WrittenLocants(LocantStyle::Plain), positions)
}

/// Positions that are read already.
pub(super) fn read(positions: &str) -> Node {
    let at = positions.split(',').map(Locant::from_normal).collect();
    let style = LocantStyle::Plain;
    Node::new(Part::Locants { style, at }, positions)
}

pub(super) fn number(text: &str, count: u16) -> Node {
    number_of(MultiplierKind::Basic, text, count)
}

pub(super) fn number_of(kind: MultiplierKind, text: &str, count: u16) -> Node {
    Node::new(Part::Multiplier(Multiplier { kind, count }), text)
}

pub(super) fn group(kind: GroupKind, subkind: GroupSubkind, texts: [&str; 2]) -> Node {
    let [text, structure] = texts;
    let group = Group::new(kind, subkind, Notation::new(structure));
    Node::new(Part::Group(Box::new(group)), text)
}

pub(super) fn change(mut node: Node, change: impl FnOnce(&mut Group)) -> Node {
    change(node.part.group_mut().unwrap());
    node
}

/// `prop`
pub(super) fn chain(text: &str, structure: &str) -> Node {
    let chain = group(
        GroupKind::Chain,
        GroupSubkind::AlkaneStem,
        [text, structure],
    );
    change(chain, |chain| {
        chain.labels = Labels::Numeric;
        chain.traits = vec![GroupTrait::Joiner];
    })
}

/// A group that no rule knows.
pub(super) fn ring() -> Node {
    group(GroupKind::Ring, GroupSubkind::Ring, ["benzen", "c1ccccc1"])
}

pub(super) fn simple(text: &str, structure: &str) -> Node {
    let kinds = (GroupKind::Substituent, GroupSubkind::SimpleSubstituent);
    group(kinds.0, kinds.1, [text, structure])
}

pub(super) fn suffix(text: &str, name: SuffixName) -> Node {
    let kind = if matches!(name, SuffixName::Yl | SuffixName::Ylidene) {
        SuffixKind::Inline
    } else {
        SuffixKind::Root
    };
    let suffix = Suffix::new(kind, SuffixShape::Usual, name);
    Node::new(Part::Suffix(Box::new(suffix)), text)
}

pub(super) fn infix(text: &str, replaces: InfixTarget, by: &str) -> Node {
    let by = Notation::new(by);
    Node::new(Part::Infix(Infix { replaces, by }), text)
}

pub(super) fn skipping(mut node: Node, skipped: &str) -> Node {
    node.skipped = skipped.into();
    node
}

pub(super) fn an() -> Node {
    Node::new(Part::Unsaturation(BondOrder::Single), "an")
}

pub(super) fn en() -> Node {
    Node::new(Part::Unsaturation(BondOrder::Double), "en")
}

/// The number of atoms of a text, and its bonds: `1-2 1-3 2-3`.
pub(super) fn bonds(structure: &str) -> (usize, String) {
    let mut shop = Workshop::default();
    let kind = FragmentKind::Other;
    let text = Notation::new(structure);
    let id = fragment(&mut shop, kind, &text, &Labels::None, &mut budget()).unwrap();
    let atoms = shop.fragment(id).atoms().to_vec();
    let mut found = Vec::new();
    for (one, atom) in atoms.iter().enumerate() {
        for next in shop.neighbours(*atom) {
            let other = atoms.iter().position(|known| *known == next).unwrap();
            if one < other {
                found.push([one + 1, other + 1]);
            }
        }
    }
    found.sort_unstable();
    let found: Vec<_> = found
        .iter()
        .map(|[one, other]| format!("{one}-{other}"))
        .collect();
    (atoms.len(), found.join(" "))
}
