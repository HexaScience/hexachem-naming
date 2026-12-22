//! Puts the words of a name under the word rules that join them.

use super::matching::{last_part, passes};
use super::phrase::Spaces;
use crate::budget::Budget;
use crate::options::Radicals;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordGroup, WordKind, WordRule};
use crate::vocabulary::word_rules::WordPattern;

/// A word, or words that a rule has joined and that act as one word for the other rules.
#[derive(Debug, Clone, Copy)]
pub(super) struct Entry {
    pub(super) node: NodeId,
    pub(super) kind: WordKind,
    /// Whether the word `salt` came after it.
    is_salt: bool,
}

impl Entry {
    pub(super) const fn new(node: NodeId, kind: WordKind) -> Self {
        Self {
            node,
            kind,
            is_salt: false,
        }
    }
}

/// What the rules have to know about the name.
#[derive(Debug, Clone, Copy)]
pub(super) struct Setting<'tables> {
    pub(super) patterns: &'tables [WordPattern],
    pub(super) radicals: Radicals,
    pub(super) spaces: Spaces,
    /// The number of compounds, when the name gives their ratio.
    pub(super) compounds: Option<usize>,
}

/// One tree while its words are joined. `WordRulesInstance`
#[derive(Debug)]
pub(super) struct Grouping<'name> {
    pub(super) tree: &'name mut Tree,
    pub(super) setting: Setting<'name>,
    pub(super) budget: &'name mut Budget,
}

/// The words that a pattern has found.
#[derive(Debug, Clone, Copy)]
pub(super) struct Found {
    pub(super) rule: WordRule,
    /// The place of the first word.
    pub(super) first: usize,
    /// The number of words.
    pub(super) count: usize,
}

impl Grouping<'_> {
    /// Puts every word under a word rule, or says why that is not possible. Each list holds the
    /// words of one compound of a mixture. `WordRules.groupWordsIntoWordRules`
    pub(super) fn run(&mut self, compounds: Vec<Vec<Entry>>) -> Result<(), Refusal> {
        for mut words in compounds {
            let mut first = 0;
            while first < words.len() {
                // After a change the first words may match again.
                first = if self.join_at(&mut words, first)? {
                    0
                } else {
                    first + 1
                };
            }
        }
        let mut words = self.tree.children(Tree::root()).iter();
        let is_free = |id: &&NodeId| !matches!(self.tree.part(**id), Part::Words(_));
        let Some(free) = words.find(is_free) else {
            return Ok(());
        };
        let only = self.tree.children(Tree::root()).len() == 1;
        let node = self.tree.node(*free);
        if let Part::Word(word) = node.part
            && word.kind == WordKind::Substituent
            && only
        {
            return Err(Refusal::Radical);
        }
        let reason = format!("no rule joins \"{}\" to the other words", node.text);
        Err(Refusal::Contradiction(reason))
    }

    /// Joins the words at one place, and says whether something has changed.
    /// `WordRulesInstance.matchWordRule`
    fn join_at(&mut self, words: &mut Vec<Entry>, first: usize) -> Result<bool, Refusal> {
        for pattern in self.setting.patterns {
            self.budget.spend(1)?;
            let count = pattern.words.len();
            let Some(row) = words.get(first..first + count) else {
                continue;
            };
            let mut pairs = row.iter().zip(&pattern.words);
            let matches = pairs.all(|(entry, test)| {
                entry.kind == test.kind && passes(self.tree, entry.node, test)
            });
            if !matches {
                continue;
            }
            let rule = pattern.rule;
            let found = Found { rule, first, count };
            if let Some(found) = self.adjust(words, found)? {
                self.group(words, found, pattern.gives)?;
                return Ok(true);
            }
        }
        self.join_without_rule(words, first)
    }

    /// What happens to a word that no rule wants.
    fn join_without_rule(&mut self, words: &mut Vec<Entry>, first: usize) -> Result<bool, Refusal> {
        let Some(entry) = words.get(first).copied() else {
            return Ok(false);
        };
        let is_word = matches!(self.tree.part(entry.node), Part::Word(_));
        if is_word && entry.kind == WordKind::Full {
            self.group_one(words, first, WordRule::Simple)?;
            return Ok(false);
        }
        if entry.kind == WordKind::Substituent && self.setting.spaces == Spaces::Remove {
            // `2-ethyl toluene`, or `1-chloro 2-bromo ethane`
            let next = words.get(first + 1).map(|next| next.kind);
            if matches!(next, Some(WordKind::Full | WordKind::Substituent)) {
                self.join(words, first)?;
                return Ok(true);
            }
        } else if self.is_word_salt(entry) {
            let before = first
                .checked_sub(1)
                .and_then(|before| words.get_mut(before));
            let Some(before) = before else {
                let reason = "the word salt has no compound before it".to_owned();
                return Err(Refusal::Contradiction(reason));
            };
            before.is_salt = true;
            if let Part::Word(word) = &mut self.tree.node_mut(before.node).part {
                word.is_salt = true;
            }
            words.remove(first);
            self.tree.detach(entry.node);
            self.tree.node_mut(Tree::root()).part = Part::Name { is_salt: true };
            return Ok(true);
        }
        if is_word && words.len() == 1 && entry.kind == WordKind::Substituent {
            if self
                .tree
                .node(entry.node)
                .text
                .eq_ignore_ascii_case("dihydrogen")
            {
                self.make_dihydrogen(words, first)?;
                return Ok(true);
            }
            if self.setting.radicals == Radicals::Accept {
                self.group_one(words, first, WordRule::Substituent)?;
            }
        }
        Ok(false)
    }

    /// Whether this is the functional term `salt`.
    pub(super) fn is_word_salt(&self, entry: Entry) -> bool {
        let text = &self.tree.node(entry.node).text;
        entry.kind == WordKind::FunctionalTerm && text.eq_ignore_ascii_case("salt")
    }

    /// Whether an alcohol and an acid may be an ester: not when the name says that they are a
    /// salt, or counts them as two compounds.
    pub(super) fn may_be_ester(&self, words: &[Entry], found: Found) -> bool {
        let end = found.first + found.count;
        let last = end.checked_sub(1).and_then(|last| words.get(last));
        let compounds = self.tree.children(Tree::root()).len();
        self.setting.compounds != Some(compounds)
            && !last.is_some_and(|last| last.is_salt)
            && !words.get(end).is_some_and(|next| self.is_word_salt(*next))
    }

    /// Whether the last letters of a word are `oxy` or `oxo`, which no functional term follows.
    pub(super) fn ends_in_oxygen(&self, entry: Entry) -> bool {
        let last = self.tree.node(last_part(self.tree, entry.node));
        matches!(&*last.text, "oxy" | "oxo")
    }

    /// Puts one word under a rule. `applySimpleWordRule`, `applySubstituentWordRule`
    pub(super) fn group_one(
        &mut self,
        words: &mut Vec<Entry>,
        first: usize,
        rule: WordRule,
    ) -> Result<(), Refusal> {
        let count = 1;
        self.group(words, Found { rule, first, count }, WordKind::Full)
    }

    /// Puts the words that were found under their rule, in the place of the first one.
    fn group(
        &mut self,
        words: &mut Vec<Entry>,
        found: Found,
        gives: WordKind,
    ) -> Result<(), Refusal> {
        let Found { rule, first, count } = found;
        let row = words.get(first..first + count).unwrap_or_default().to_vec();
        let texts: Vec<_> = row
            .iter()
            .map(|entry| &*self.tree.node(entry.node).text)
            .collect();
        let part = Part::Words(WordGroup { rule, amount: None });
        let group = self.tree.add(Node::new(part, &texts.join(" ")));
        for (place, entry) in row.iter().enumerate() {
            if place == 0 {
                self.tree.put_before(entry.node, group)?;
            }
            self.tree.append(group, entry.node)?;
        }
        words.splice(first..first + row.len(), [Entry::new(group, gives)]);
        Ok(())
    }
}
