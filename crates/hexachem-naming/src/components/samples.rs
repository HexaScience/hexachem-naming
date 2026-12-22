//! Names as trees, for the tests of this module.
//!
//! The words come from the parser. What the step before this one does is written here in short:
//! only plain positions and round brackets are read.

use std::fmt::Write as _;
use std::sync::LazyLock;

use super::place::parts::{children, is_locants};
use super::steps::process;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::grammar::Grammar;
use crate::locant::Locant;
use crate::options::{Limits, Radicals};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};
use crate::vocabulary::Vocabulary;
use crate::words;

pub(super) static VOCABULARY: LazyLock<Vocabulary> = LazyLock::new(|| Vocabulary::load().unwrap());
static GRAMMAR: LazyLock<Grammar> = LazyLock::new(|| Grammar::new(VOCABULARY.rules()).unwrap());

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

pub(super) fn locants(text: &str) -> Vec<Locant> {
    text.split(',').map(Locant::from_normal).collect()
}

pub(super) struct Sample {
    pub(super) draft: Draft,
    pub(super) words: Vec<NodeId>,
}

impl Sample {
    /// The first interpretation of a name.
    pub(super) fn read(name: &str) -> Self {
        let radicals = Radicals::Accept;
        let trees = words::interpretations(name, &VOCABULARY, &GRAMMAR, radicals, &mut budget());
        let trees = trees.unwrap_or_else(|refusal| panic!("{name}: {refusal}"));
        let mut tree = trees.into_iter().next().unwrap();
        clean(&mut tree);
        let is_word = |id: &NodeId| matches!(tree.part(*id), Part::Word(_));
        let words: Vec<_> = tree.descendants(Tree::root()).filter(is_word).collect();
        Self {
            words,
            draft: Draft::new(tree),
        }
    }

    pub(super) fn brackets(&self, word: NodeId) -> Vec<NodeId> {
        let tree = &self.draft.tree;
        let all = tree.descendants(word);
        all.filter(|id| matches!(tree.part(*id), Part::Bracket(_)))
            .collect()
    }

    /// All steps behind the cleaning of the tree.
    pub(super) fn place(mut self) -> Result<Self, Refusal> {
        process(&mut self.draft, &VOCABULARY, &mut budget())?;
        Ok(self)
    }

    /// The words with `{}` around a substituent, `<>` around a root, `()` around a bracket of the
    /// name and `[]` around one that the rules added. `x2` is the number of copies and `@1,4` the
    /// positions.
    pub(super) fn drawing(&self) -> String {
        let is_word = |id: &NodeId| matches!(self.draft.tree.part(*id), Part::Word(_));
        let words = self.draft.tree.descendants(Tree::root()).filter(is_word);
        words
            .map(|word| self.draw_node(word))
            .collect::<Vec<_>>()
            .join(" | ")
    }

    fn draw_node(&self, id: NodeId) -> String {
        let tree = &self.draft.tree;
        let node = tree.node(id);
        let mut marks = String::new();
        if let Some(count) = node.copies {
            write!(marks, "x{count}").unwrap();
        }
        if !node.locants.is_empty() {
            let at: Vec<_> = node.locants.iter().map(Locant::as_str).collect();
            write!(marks, "@{}", at.join(",")).unwrap();
        }
        if !marks.is_empty() {
            marks.push(' ');
        }
        let inside = tree.children(id).iter();
        let inside: Vec<_> = inside
            .filter(|child| *tree.part(**child) != Part::Hyphen)
            .map(|child| self.draw_node(*child))
            .collect();
        let inside = inside.join(" ");
        if let Part::Locants { at, .. } = &node.part {
            let at: Vec<_> = at.iter().map(Locant::as_str).collect();
            return at.join(",");
        }
        let around = if matches!(node.part, Part::Word(_)) {
            ["", ""]
        } else if node.part == Part::Substituent {
            ["{", "}"]
        } else if node.part == Part::Root {
            ["<", ">"]
        } else if node.part == Part::Bracket(BracketOrigin::Written) {
            ["(", ")"]
        } else if node.part == Part::Bracket(BracketOrigin::Implied) {
            ["[", "]"]
        } else {
            return format!("{}{}", node.text, marks.trim_end());
        };
        format!("{marks}{}{inside}{}", around[0], around[1])
    }
}

/// The steps for a name, and its drawing or the reason why it is refused.
pub(super) fn placed(name: &str) -> String {
    match Sample::read(name).place() {
        Ok(sample) => sample.drawing(),
        Err(refusal) => format!("refused: {refusal}"),
    }
}

fn clean(tree: &mut Tree) {
    for id in tree.descendants(Tree::root()).collect::<Vec<_>>() {
        if let Part::WrittenLocants(style) = *tree.part(id) {
            let at = locants(tree.node(id).text.trim_end_matches('-'));
            tree.node_mut(id).part = Part::Locants { style, at };
        }
    }
    while nest(tree) {}
}

/// Makes a part of the innermost pair of brackets that comes first.
fn nest(tree: &mut Tree) -> bool {
    let all: Vec<_> = tree.descendants(Tree::root()).collect();
    let is = |id: &NodeId, part: Part| *tree.part(*id) == part;
    let Some(end) = all.iter().position(|id| is(id, Part::CloseBracket)) else {
        return false;
    };
    let start = all[..end].iter().rposition(|id| is(id, Part::OpenBracket));
    let (open, close) = (all[start.unwrap()], all[end]);
    let (first, last) = (tree.parent(open).unwrap(), tree.parent(close).unwrap());
    let mut front: Vec<_> = tree.siblings_before(open).collect();
    front.reverse();
    let mut inside = vec![first];
    if first != last {
        inside.extend(tree.siblings_after(first).take_while(|id| *id != last));
        inside.push(last);
    }
    let bracket = tree.add(Node::added(Part::Bracket(BracketOrigin::Written)));
    tree.put_before(first, bracket).unwrap();
    for part in front.into_iter().chain(inside) {
        tree.append(bracket, part).unwrap();
    }
    tree.detach(open);
    tree.detach(close);
    true
}

#[test]
fn positions_and_brackets_are_read() {
    let sample = Sample::read("4-(2-chlorophenyl)pyridine");
    assert_eq!(sample.drawing(), "(4 {2 chloro} {phenyl}) <pyridin>");
    let word = sample.words[0];
    let unit = sample.brackets(word)[0];
    assert_eq!(children(&sample.draft.tree, unit, is_locants).len(), 1);
}
