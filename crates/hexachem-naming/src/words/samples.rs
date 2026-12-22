//! The tables and short ways to use them, for the tests of this module.

use super::interpretations;
use crate::budget::Budget;
use crate::grammar::Grammar;
use crate::options::{Limits, Radicals};
use crate::reading::Refusal;
use crate::tokens::{Cuts, Cutter};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::WordRule;
use crate::vocabulary::Vocabulary;

pub(super) struct Tables {
    pub(super) vocabulary: Vocabulary,
    pub(super) grammar: Grammar,
}

impl Tables {
    pub(super) fn load() -> Self {
        let vocabulary = Vocabulary::load().unwrap();
        let grammar = Grammar::new(vocabulary.rules()).unwrap();
        Self {
            vocabulary,
            grammar,
        }
    }

    pub(super) fn with_cutter<T>(&self, work: impl FnOnce(&mut Cutter<'_>) -> T) -> T {
        let mut budget = Budget::new(&Limits::default());
        work(&mut Cutter::new(&self.vocabulary, &self.grammar, &mut budget).unwrap())
    }

    pub(super) fn cut(&self, text: &str) -> Cuts {
        self.with_cutter(|cutter| cutter.cut(text)).unwrap()
    }

    pub(super) fn read(&self, name: &str, radicals: Radicals) -> Result<Vec<Tree>, Refusal> {
        let mut budget = Budget::new(&Limits::default());
        interpretations(name, &self.vocabulary, &self.grammar, radicals, &mut budget)
    }

    /// The trees of a name that has some.
    #[track_caller]
    pub(super) fn trees(&self, name: &str) -> Vec<Tree> {
        self.read(name, Radicals::Refuse)
            .unwrap_or_else(|refusal| panic!("{name}: {refusal}"))
    }
}

/// The word rules of a tree, from left to right, without those inside others.
pub(super) fn rules(tree: &Tree) -> Vec<WordRule> {
    let children = tree.children(Tree::root()).iter();
    let rule = |id: &NodeId| {
        let Part::Words(group) = tree.part(*id) else {
            panic!("a word has no rule");
        };
        group.rule
    };
    children.map(rule).collect()
}

/// The tree with one part on each line: the kind, the letters, the positions and the skipped
/// letters.
pub(super) fn drawing(tree: &Tree) -> String {
    let mut lines = String::new();
    for id in tree.descendants(Tree::root()) {
        let depth = tree.ancestors(id).count() - 1;
        let node = tree.node(id);
        let part = if let Part::Words(group) = &node.part {
            format!("{:?}", group.rule)
        } else if let Part::Word(word) = &node.part {
            format!("{:?}", word.kind)
        } else {
            let text = format!("{:?}", node.part);
            text.split(['(', ' ']).next().unwrap().to_owned()
        };
        let mut line = format!("{}{part}", "  ".repeat(depth));
        for text in [&node.text, &node.skipped] {
            if !text.is_empty() {
                line.push(' ');
                line.push_str(text);
            }
        }
        lines.push_str(line.trim_end());
        lines.push('\n');
    }
    lines
}
