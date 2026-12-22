//! The steps that turn the parts of a word into fragments, in the order of OPSIN.
//!
//! The order matters: many steps look at what an earlier one has moved or labelled. The comment
//! of a step in its own module names the method of `ComponentProcessor`.

use super::pending;
use super::place::parts::{children, is_suffix, is_unit, refused};
use super::place::{
    amino_acids, brackets, conjunctive, direct, groups, handed, implied, indirect, irregular,
    meaning, moved_prefixes, multipliers, omitted_spaces, open_ends, outer_positions, phenones,
    rings, suffix_atoms, word_level,
};
use super::ring_systems::{assemblies, bridges, fusion, hantzsch_widman, spiro};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::replacement::prefixes::replace_by_prefixes;
use crate::replacement::preparation::prepare_suffixes;
use crate::replacement::words::replace_by_words;
use crate::suffixes::attach::attach_suffixes;
use crate::sugars::{linkages, stems};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};
use crate::vocabulary::Vocabulary;

/// Gives each group of the tree its fragment, with suffixes, rings and positions.
pub(crate) fn resolve(
    draft: &mut Draft,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    pending::clean(draft, vocabulary, budget)?;
    process(draft, vocabulary, budget)
}

/// The part of [`resolve`] behind the cleaning of the tree. `ComponentProcessor.processParse`
pub(super) fn process(
    draft: &mut Draft,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let inside = tree.descendants(Tree::root());
    let words: Vec<_> = inside
        .filter(|id| matches!(tree.part(*id), Part::Word(_)))
        .collect();
    for word in words.iter().rev() {
        if let Some(mut parts) = Parts::of(&draft.tree, *word)? {
            parts.make_fragments(draft, vocabulary, budget)?;
            parts.build_rings(draft, vocabulary, budget)?;
            parts.add_brackets(draft, vocabulary, budget)?;
            parts.join_suffixes(draft, vocabulary, budget)?;
            parts.give_positions(draft, budget)?;
            let (root, rule) = (parts.root, parts.rule);
            word_level::write_out(draft, *word, root, rule, words.len(), budget)?;
        }
    }
    omitted_spaces::correct(draft, budget)
}

/// The parts of one word, each list in the order of the name.
#[derive(Debug)]
struct Parts {
    word: NodeId,
    rule: WordRule,
    substituents: Vec<NodeId>,
    root: Option<NodeId>,
    brackets: Vec<NodeId>,
    groups: Vec<NodeId>,
}

impl Parts {
    /// `None` for a word such as `ether`, which the rules for words use.
    fn of(tree: &Tree, word: NodeId) -> Result<Option<Self>, Refusal> {
        let Part::Word(data) = tree.part(word) else {
            return Ok(None);
        };
        if data.kind == WordKind::FunctionalTerm {
            return Ok(None);
        }
        let words = tree.word_group_of(word).map(|words| tree.part(words));
        let Some(Part::Words(words)) = words else {
            return Err(refused("a word has no rule"));
        };
        let mut parts = Self {
            word,
            rule: words.rule,
            substituents: Vec::new(),
            root: None,
            brackets: Vec::new(),
            groups: tree.groups(word).collect(),
        };
        for node in tree.descendants(word) {
            let part = tree.part(node);
            if *part == Part::Substituent {
                parts.substituents.push(node);
            } else if matches!(part, Part::Bracket(_)) {
                parts.brackets.push(node);
            } else if *part == Part::Root && parts.root.replace(node).is_some() {
                return Err(refused("a word has two roots"));
            }
        }
        Ok(Some(parts))
    }

    /// The substituents, then the root.
    fn units(&self) -> Vec<NodeId> {
        self.substituents.iter().copied().chain(self.root).collect()
    }

    /// The substituents, the root, then the brackets.
    fn all(&self) -> Vec<NodeId> {
        let mut all = self.units();
        all.extend(&self.brackets);
        all
    }

    /// Draws the groups, and finds out which part each position and multiplier is about.
    fn make_fragments(
        &mut self,
        draft: &mut Draft,
        vocabulary: &Vocabulary,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for group in &self.groups {
            budget.spend(1)?;
            groups::draw_group(draft, *group, vocabulary, budget)?;
            groups::set_charge(draft, *group)?;
        }
        for unit in self.units() {
            handed::apply(draft, unit, budget)?;
            stems::settle(draft, unit, budget)?;
        }
        let last = brackets::last_unit(&draft.tree, self.word)?;
        for unit in self.all() {
            meaning::settle(draft, unit, last, budget)?;
        }
        for unit in self.units() {
            multipliers::write_out(draft, unit, budget)?;
            let joined = conjunctive::detect(draft, unit, vocabulary, budget)?;
            self.groups.retain(|group| Some(*group) != joined);
            direct::give(draft, unit)?;
            let groups = children(&draft.tree, unit, |part| matches!(part, Part::Group(_)));
            if let Some(group) = groups.last() {
                prepare_suffixes(draft, *group, vocabulary, budget)?;
            }
        }
        for substituent in self.substituents.clone().into_iter().rev() {
            if draft.tree.group_in(substituent).is_none() {
                moved_prefixes::give_to_group(draft, substituent)?;
                self.substituents.retain(|other| *other != substituent);
            }
        }
        replace_by_words(draft, last, self.word, budget)?;
        replace_by_prefixes(draft, &mut self.groups, &mut self.substituents, budget)?;
        Ok(())
    }

    fn build_rings(
        &self,
        draft: &mut Draft,
        vocabulary: &Vocabulary,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        irregular::settle(draft, &self.groups, self.rule, budget)?;
        for unit in self.units() {
            hantzsch_widman::build(draft, unit, budget)?;
            fusion::build(draft, unit, budget)?;
            bridges::build(draft, unit, budget)?;
            pending::build_phane(draft, unit)?;
            rings::label_elements(draft, unit)?;
            assemblies::build(draft, unit, vocabulary, budget)?;
            spiro::build(draft, unit, vocabulary, budget)?;
            rings::expect_one_group(draft, unit)?;
        }
        for unit in self.units() {
            rings::set_valences(draft, unit)?;
            open_ends::settle(draft, unit, self.rule, vocabulary, budget)?;
        }
        Ok(())
    }

    fn add_brackets(
        &mut self,
        draft: &mut Draft,
        vocabulary: &Vocabulary,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let brackets = &mut self.brackets;
        amino_acids::enclose_acids(draft, &self.groups, brackets, budget)?;
        for unit in &self.substituents {
            indirect::give(draft, *unit, self.rule, budget)?;
            brackets::enclose_after_position(draft, *unit, brackets)?;
            implied::enclose_pair(draft, *unit, self.rule, brackets, vocabulary, budget)?;
        }
        if let Some(root) = self.root {
            indirect::give(draft, root, self.rule, budget)?;
        }
        Ok(())
    }

    fn join_suffixes(
        &self,
        draft: &mut Draft,
        vocabulary: &Vocabulary,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for unit in self.units() {
            suffix_atoms::place_at_ends(draft, unit)?;
            conjunctive::join(draft, unit, budget)?;
            if let Some(group) = draft.tree.group_in(unit) {
                let suffixes = children(&draft.tree, unit, is_suffix);
                attach_suffixes(draft, group, &suffixes, vocabulary, budget)?;
            }
            if *draft.tree.part(unit) == Part::Substituent {
                brackets::give_heteroatoms(draft, unit)?;
            }
        }
        Ok(())
    }

    /// Notes what the positions and multipliers of whole parts are about.
    fn give_positions(&mut self, draft: &mut Draft, budget: &mut Budget) -> Result<(), Refusal> {
        brackets::move_out(draft, &self.brackets, budget)?;
        if let Some(first) = children(&draft.tree, self.word, is_unit).first() {
            brackets::enclose_after_multiplier(draft, *first, &mut self.brackets)?;
        }
        if let Some(last) = brackets::parts_of_word(&draft.tree, self.word).last() {
            brackets::place_multiplied_root(draft, *last)?;
        }
        for unit in self.all() {
            outer_positions::give(draft, unit, self.rule, budget)?;
        }
        linkages::apply(draft, &self.substituents, &mut self.brackets, budget)?;
        phenones::number_rings(draft, self.word, budget)
    }
}
