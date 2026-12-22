//! Names as trees, for the tests of this module.

use std::fmt::Write as _;
use std::sync::LazyLock;

use super::steps::resolve;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::grammar::Grammar;
use crate::locant::Locant;
use crate::options::{Limits, Radicals};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};
use crate::vocabulary::Vocabulary;
use crate::words;

pub(super) static VOCABULARY: LazyLock<Vocabulary> = LazyLock::new(|| Vocabulary::load().unwrap());
static GRAMMAR: LazyLock<Grammar> = LazyLock::new(|| Grammar::new(VOCABULARY.rules()).unwrap());

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

pub(super) struct Sample {
    pub(super) draft: Draft,
}

impl Sample {
    /// The interpretations of a name, the best one first.
    fn all(name: &str) -> Vec<Self> {
        let radicals = Radicals::Accept;
        let trees = words::interpretations(name, &VOCABULARY, &GRAMMAR, radicals, &mut budget());
        let trees = trees.unwrap_or_else(|refusal| panic!("{name}: {refusal}"));
        let trees = trees.into_iter();
        trees
            .map(|tree| Self {
                draft: Draft::new(tree),
            })
            .collect()
    }

    fn resolve(mut self) -> Result<Self, Refusal> {
        resolve(&mut self.draft, &VOCABULARY, &mut budget())?;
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

/// All steps for a name.
///
/// This is the first interpretation that is not refused, or else the reason for the first one.
pub(super) fn sample(name: &str) -> Result<Sample, Refusal> {
    let mut reason = None;
    for sample in Sample::all(name) {
        match sample.resolve() {
            Ok(sample) => return Ok(sample),
            Err(refusal) => reason = reason.or(Some(refusal)),
        }
    }
    Err(reason.unwrap())
}

/// The drawing of a name, or the reason why it is refused.
pub(super) fn placed(name: &str) -> String {
    match sample(name) {
        Ok(sample) => sample.drawing(),
        Err(refusal) => format!("refused: {refusal}"),
    }
}
