//! Finding words, and what stands in a functional term.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::locant::Locant;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::functions::FunctionalGroup;
use crate::tree::groups::{Labels, Notation};
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

impl Tree {
    /// The word groups directly under the whole name.
    pub(super) fn word_groups(&self) -> Vec<NodeId> {
        let children = self.children(Self::root()).iter().copied();
        children
            .filter(|child| matches!(self.part(*child), Part::Words(_)))
            .collect()
    }

    /// The words and the inner word groups of a word group.
    pub(super) fn words(&self, node: NodeId) -> Vec<NodeId> {
        let children = self.children(node).iter().copied();
        children
            .filter(|child| matches!(self.part(*child), Part::Word(_) | Part::Words(_)))
            .collect()
    }

    /// What a word is. Words that belong together are a compound. The table has one rule that
    /// makes a substituent of them, and an ester tells it by its open ends.
    pub(super) fn word_kind(&self, node: NodeId) -> Option<WordKind> {
        if let Part::Word(word) = self.part(node) {
            Some(word.kind)
        } else {
            matches!(self.part(node), Part::Words(_)).then_some(WordKind::Full)
        }
    }

    /// The last group of a word, or of the last word of a word group that is no functional term.
    /// `StructureBuilder.findRightMostGroupInWordOrWordRule`
    pub(super) fn main_group(&self, node: NodeId) -> Option<NodeId> {
        let word = if matches!(self.part(node), Part::Words(_)) {
            let words = self.descendants(node);
            let words = words.filter(|word| matches!(self.part(*word), Part::Word(_)));
            words
                .filter(|word| self.word_kind(*word) != Some(WordKind::FunctionalTerm))
                .last()?
        } else {
            node
        };
        self.last_group(word)
    }

    /// The first part of a word, however deep it is.
    pub(super) fn first_leaf(&self, node: NodeId) -> NodeId {
        let next = |node: &NodeId| self.children(*node).first().copied();
        std::iter::successors(Some(node), next)
            .last()
            .unwrap_or(node)
    }
}

/// Whether every node is a word of this kind.
pub(super) fn children_are(tree: &Tree, words: &[NodeId], kind: WordKind) -> bool {
    let mut words = words.iter().map(|word| tree.part(*word));
    words.all(|part| matches!(part, Part::Word(word) if word.kind == kind))
}

impl Draft {
    /// The letters of a word or of a word group.
    pub(super) fn letters(&self, node: NodeId) -> String {
        if !self.title(node).is_empty() || !matches!(self.tree.part(node), Part::Words(_)) {
            return self.title(node).to_owned();
        }
        let words = self.tree.words(node);
        let words: Vec<_> = words.iter().map(|word| self.title(*word)).collect();
        words.join(" ")
    }

    pub(super) fn main_group_of(&self, node: NodeId) -> Result<NodeId, Refusal> {
        let group = self.tree.main_group(node);
        group.ok_or_else(|| refused(format!("\"{}\" has no group", self.letters(node))))
    }

    /// Refuses a word that is not what its rule needs.
    pub(super) fn expect_kind(&self, node: NodeId, kind: WordKind) -> Result<(), Refusal> {
        if self.tree.word_kind(node) == Some(kind) {
            return Ok(());
        }
        let letters = self.letters(node);
        let reason = format!("\"{letters}\" does not fit beside the other words");
        Err(refused(reason))
    }

    /// The word at a place that its rule needs.
    pub(super) fn word_at(&self, words: &[NodeId], index: usize) -> Result<NodeId, Refusal> {
        let word = words.get(index).copied();
        word.ok_or_else(|| {
            let last = words
                .last()
                .map_or_else(String::new, |word| self.letters(*word));
            refused(format!("a word is missing after \"{last}\""))
        })
    }

    /// The only functional group of a word, such as `oxime`.
    pub(super) fn functional_group(
        &self,
        word: NodeId,
    ) -> Result<(NodeId, FunctionalGroup), Refusal> {
        let nodes = self.tree.descendants(word);
        let mut found = nodes.filter_map(|node| {
            if let Part::FunctionalGroup(group) = self.tree.part(node) {
                Some((node, group))
            } else {
                None
            }
        });
        if let (Some((node, group)), None) = (found.next(), found.next()) {
            Ok((node, group.clone()))
        } else {
            let letters = self.letters(word);
            let reason = format!("\"{letters}\" does not have one functional group");
            Err(refused(reason))
        }
    }

    /// Takes the multiplier out of a functional term, as `di` of `dioxide`.
    pub(super) fn take_multiplier_of(&mut self, word: NodeId) -> Result<Option<usize>, Refusal> {
        let nodes = self.tree.descendants(word);
        let found: Vec<_> = nodes
            .filter_map(|node| Some((node, self.multiplier(node)?)))
            .collect();
        match found.as_slice() {
            [] => Ok(None),
            [(node, count)] => {
                self.tree.detach(*node);
                Ok(Some(*count))
            }
            _ => {
                let letters = self.letters(word);
                Err(refused(format!("\"{letters}\" has several multipliers")))
            }
        }
    }

    /// The number of a multiplier.
    pub(super) fn multiplier(&self, node: NodeId) -> Option<usize> {
        if let Part::Multiplier(multiplier) = self.tree.part(node) {
            Some(usize::from(multiplier.count))
        } else {
            None
        }
    }

    /// Takes the positions out of a functional term, as `5,5` of `5,5-dioxide`.
    pub(super) fn take_locants_of(&mut self, word: NodeId) -> Result<Vec<Locant>, Refusal> {
        let nodes: Vec<_> = self.tree.descendants(word).collect();
        let mut found = None;
        for node in nodes {
            let part = self.tree.part(node);
            let is_unread = matches!(part, Part::WrittenLocants(_) | Part::WrittenLocantSets);
            if let Part::Locants { at, .. } = part {
                if found.is_none() {
                    found = Some(at.clone());
                    self.tree.detach(node);
                    continue;
                }
            } else if !is_unread {
                continue;
            }
            let title = self.title(node);
            return Err(refused(format!("the positions \"{title}\" have no use")));
        }
        Ok(found.unwrap_or_default())
    }

    /// Draws what a functional term stands for.
    pub(super) fn draw(
        &mut self,
        structure: &Notation,
        labels: &Labels,
        budget: &mut Budget,
    ) -> Result<FragmentId, Refusal> {
        let kind = FragmentKind::Other;
        draw::fragment(&mut self.workshop, kind, structure, labels, budget)
    }
}
