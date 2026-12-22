//! What some word rules change in the words that they join.

use super::grouping::{Entry, Found, Grouping};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Notation};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};

impl Grouping<'_> {
    /// Prepares the words for their rule. The rule and the number of words may be others
    /// afterwards. `None` when the rule does not fit after all.
    pub(super) fn adjust(
        &mut self,
        words: &mut Vec<Entry>,
        found: Found,
    ) -> Result<Option<Found>, Refusal> {
        let first = entry(words, found.first)?;
        Ok(match found.rule {
            WordRule::FunctionalGroupAsGroup => Some(self.make_compound(words, found)?),
            WordRule::CarbonylDerivative | WordRule::AcidReplacingGroup => {
                Some(self.join_substituents(words, found)?)
            }
            WordRule::AdditionCompound => (!self.is_salt(words, found)?).then_some(found),
            WordRule::Oxide => {
                if let Some(metal) = self.metal_of_salt(words, found)? {
                    self.make_oxide_ion(words, found.first + 1, metal)?;
                    self.group_one(words, found.first, WordRule::Simple)?;
                    // The other rules are tried with the changed words.
                    None
                } else {
                    Some(found)
                }
            }
            WordRule::PotentialAlcoholEster => self.may_be_ester(words, found).then_some(found),
            WordRule::MonovalentGroup if self.ends_in_oxygen(first) => {
                let text = &self.tree.node(first.node).text;
                let reason = format!("\"{text}\" and the word after it are not a molecule");
                return Err(Refusal::Contradiction(reason));
            }
            WordRule::Acetal
            | WordRule::AcidHalide
            | WordRule::AmineDiConjunctiveSuffix
            | WordRule::Anhydride
            | WordRule::CyclicPeptide
            | WordRule::DivalentGroup
            | WordRule::Ester
            | WordRule::FunctionalClassEster
            | WordRule::Glycol
            | WordRule::GlycolEther
            | WordRule::MonovalentGroup
            | WordRule::MultiEster
            | WordRule::Polymer
            | WordRule::Simple
            | WordRule::Substituent => Some(found),
        })
    }

    /// Makes a compound of a functional term that stands alone, or joins it to the substituent
    /// before it.
    fn make_compound(&mut self, words: &mut Vec<Entry>, found: Found) -> Result<Found, Refusal> {
        let last = found.first + found.count.saturating_sub(1);
        self.term_to_group(words, last)?;
        for _ in 1..found.count {
            self.join(words, found.first)?;
        }
        Ok(Found {
            rule: WordRule::Simple,
            count: 1,
            ..found
        })
    }

    /// Joins the substituents behind the first word to their functional terms: in `acetone
    /// 4-phenylsemicarbazone` the positions belong to the semicarbazone.
    fn join_substituents(
        &mut self,
        words: &mut Vec<Entry>,
        mut found: Found,
    ) -> Result<Found, Refusal> {
        let mut place = 1;
        while place + 1 < found.count {
            let at = found.first + place;
            if entry(words, at)?.kind == WordKind::Substituent {
                self.term_to_group(words, at + 1)?;
                self.join(words, at)?;
                found.count -= 1;
            }
            place += 1;
        }
        Ok(found)
    }

    /// Turns a functional term into a main part with a group, and gives the group.
    /// `convertFunctionalGroupIntoGroup`
    pub(super) fn term_to_group(
        &mut self,
        words: &mut [Entry],
        place: usize,
    ) -> Result<NodeId, Refusal> {
        let word = entry(words, place)?.node;
        let id = self.functional_group(word)?;
        let part = self.tree.part(id);
        let Part::FunctionalGroup(old) = part else {
            return Err(without_function());
        };
        // OPSIN keeps the type of some functional terms. No rule asks for one of these types, and
        // none asks for the type of a simple group.
        let (kind, subkind) = (GroupKind::SimpleGroup, GroupSubkind::SimpleGroup);
        let mut group = Group::new(kind, subkind, old.structure.clone());
        group.labels = old.labels.clone();
        self.tree.node_mut(id).part = Part::Group(Box::new(group));
        let term = self.tree.parent(id).ok_or_else(without_function)?;
        self.tree.node_mut(term).part = Part::Root;
        self.set_kind(words, place, WordKind::Full);
        Ok(id)
    }

    /// The only functional group of a word.
    pub(super) fn functional_group(&self, word: NodeId) -> Result<NodeId, Refusal> {
        let is_function = |id: &NodeId| matches!(self.tree.part(*id), Part::FunctionalGroup(_));
        let mut groups = self.tree.descendants(word).filter(is_function);
        let group = groups.next().ok_or_else(without_function)?;
        if groups.next().is_some() {
            return Err(without_function());
        }
        Ok(group)
    }

    fn set_kind(&mut self, words: &mut [Entry], place: usize, kind: WordKind) {
        if let Some(entry) = words.get_mut(place) {
            entry.kind = kind;
            if let Part::Word(word) = &mut self.tree.node_mut(entry.node).part {
                word.kind = kind;
            }
        }
    }

    /// Adds a word to the end of the substituent before it. `joinWords`
    pub(super) fn join(&mut self, words: &mut Vec<Entry>, place: usize) -> Result<(), Refusal> {
        let (one, other) = (entry(words, place)?, entry(words, place + 1)?);
        let is_word = |entry: Entry| matches!(self.tree.part(entry.node), Part::Word(_));
        let mut parts = self.tree.children(one.node).iter().rev();
        let is_substituent = |id: &&NodeId| matches!(self.tree.part(**id), Part::Substituent);
        let last = parts.find(is_substituent).copied();
        let (Some(last), true, true) = (last, is_word(one), is_word(other)) else {
            let text = &self.tree.node(other.node).text;
            let reason = format!("\"{text}\" cannot follow a substituent");
            return Err(Refusal::Contradiction(reason));
        };
        let end = self.tree.children(last).last();
        if !end.is_some_and(|end| *self.tree.part(*end) == Part::Hyphen) {
            self.tree.append_new(last, Node::new(Part::Hyphen, "-"))?;
        }
        let mut before = last;
        for part in self.tree.children(other.node).to_vec() {
            self.budget.spend(1)?;
            self.tree.put_after(before, part)?;
            before = part;
        }
        let texts = [one, other].map(|entry| &*self.tree.node(entry.node).text);
        self.tree.node_mut(one.node).text = texts.concat().into();
        self.tree.detach(other.node);
        words.remove(place + 1);
        if other.kind == WordKind::Full {
            self.set_kind(words, place, WordKind::Full);
        }
        Ok(())
    }

    /// Reads the substituent `dihydrogen` as the molecule. `convertToDihydrogenMolecule`
    pub(super) fn make_dihydrogen(
        &mut self,
        words: &mut [Entry],
        place: usize,
    ) -> Result<(), Refusal> {
        let word = entry(words, place)?.node;
        for part in self.tree.children(word).to_vec() {
            self.tree.detach(part);
        }
        let root = self.tree.append_new(word, Node::added(Part::Root))?;
        let (kind, subkind) = (GroupKind::SimpleGroup, GroupSubkind::SimpleGroup);
        let group = Group::new(kind, subkind, Notation::new("[H][H]"));
        let group = Part::Group(Box::new(group));
        self.tree.append_new(root, Node::new(group, "dihydrogen"))?;
        self.set_kind(words, place, WordKind::Full);
        Ok(())
    }
}

pub(super) fn entry(words: &[Entry], place: usize) -> Result<Entry, Refusal> {
    let missing = || Refusal::Contradiction("a word is missing".to_owned());
    words.get(place).copied().ok_or_else(missing)
}

fn without_function() -> Refusal {
    Refusal::Contradiction("a functional term has no group, or several".to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::budget::Budget;
    use crate::options::{Limits, Radicals};
    use crate::tree::arena::Tree;
    use crate::tree::groups::AtomRank;
    use crate::tree::suffix_names::SuffixName;
    use crate::tree::suffixes::{Suffix, SuffixKind, SuffixShape};
    use crate::tree::table_enum::TableValue as _;
    use crate::tree::word_rules::Word;
    use crate::words::grouping::Setting;
    use crate::words::phrase::Spaces;
    use crate::words::samples::{Tables, drawing, rules};

    /// The rules of a tree with the word `methanol` and a word with this part only.
    /// `WordRulesTest.groupWithAlcohol`
    fn rules_after_alcohol(tables: &Tables, end: Node) -> Vec<WordRule> {
        let mut tree = Tree::new("name");
        let kind = GroupKind::SimpleGroup;
        let group = Group::new(kind, GroupSubkind::SimpleGroup, Notation::new("CO"));
        let alcohol = Node::new(Part::Group(Box::new(group)), "methanol");
        let mut words = Vec::new();
        for (text, part) in [("methanol", alcohol), ("example", end)] {
            let kind = WordKind::Full;
            let word = Part::Word(Word {
                kind,
                is_salt: false,
            });
            let word = tree
                .append_new(Tree::root(), Node::new(word, text))
                .unwrap();
            let root = tree.append_new(word, Node::added(Part::Root)).unwrap();
            tree.append_new(root, part).unwrap();
            words.push(Entry::new(word, kind));
        }
        let setting = Setting {
            patterns: tables.vocabulary.word_patterns(),
            radicals: Radicals::Refuse,
            spaces: Spaces::Keep,
            compounds: None,
        };
        Grouping {
            tree: &mut tree,
            setting,
            budget: &mut Budget::new(&Limits::default()),
        }
        .run(vec![words])
        .unwrap();
        rules(&tree)
    }

    /// `WordRulesTest`: `testOlateSuffixDoesNotMatchAteGroup` and
    /// `testEsterFormingSuffixesMatchAteGroup`
    #[test]
    fn a_suffix_decides_whether_an_alcohol_forms_an_ester() {
        let tables = Tables::load();
        let cases = [
            (SuffixName::Olate, false),
            (SuffixName::Ate, true),
            (SuffixName::Carboxylate, true),
            (SuffixName::Ite, true),
            (SuffixName::Amide, true),
            (SuffixName::Glycoside, true),
        ];
        for (name, is_ester) in cases {
            let suffix = Suffix::new(SuffixKind::Root, SuffixShape::Usual, name);
            let suffix = Part::Suffix(Box::new(suffix));
            let expected: &[_] = if is_ester {
                &[WordRule::PotentialAlcoholEster]
            } else {
                &[WordRule::Simple, WordRule::Simple]
            };
            let found = rules_after_alcohol(&tables, Node::new(suffix, name.as_table()));
            assert_eq!(found, expected, "{name:?}");
        }
    }

    /// `WordRulesTest.testPidolateGroupStillMatchesAteGroup`
    #[test]
    fn a_group_with_an_acid_oxygen_forms_an_ester() {
        let tables = Tables::load();
        for text in ["pidolate", "pidolat"] {
            let kind = GroupKind::AminoAcid;
            let mut group = Group::new(kind, GroupSubkind::None, Notation::new("C"));
            group.acid_sites.extend(AtomRank::new(9));
            let group = Node::new(Part::Group(Box::new(group)), text);
            let found = rules_after_alcohol(&tables, group);
            assert_eq!(found, [WordRule::PotentialAlcoholEster], "{text}");
        }
    }

    #[test]
    fn a_functional_term_becomes_a_group() {
        let tables = Tables::load();
        let trees = tables.trees("acetone 4-phenylsemicarbazone");
        let expected = "\
CarbonylDerivative acetone 4-phenylsemicarbazone
  Full acetone
    Root
      Group aceton e
  Full 4-phenylsemicarbazone
    Substituent
      WrittenLocants 4-
      Group phenyl
      Hyphen -
    Root
      Group semicarbazone
";
        assert_eq!(drawing(&trees[0]), expected);
    }

    #[test]
    fn hydrogen_is_a_molecule() {
        let tables = Tables::load();
        let trees = tables.trees("dihydrogen");
        let expected = "\
Simple dihydrogen
  Full dihydrogen
    Root
      Group dihydrogen
";
        assert_eq!(drawing(&trees[0]), expected);
    }
}
