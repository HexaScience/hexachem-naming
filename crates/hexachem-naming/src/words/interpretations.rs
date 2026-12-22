//! The ways to understand a name, from its text to the sorted trees.

use super::grouping::{Grouping, Setting};
use super::index_names::turn_round;
use super::phrase::{Phrase, Spaces, split};
use super::spaces::{SplitWord, match_brackets};
use super::trees::write;
use crate::budget::Budget;
use crate::grammar::Grammar;
use crate::options::Radicals;
use crate::reading::Refusal;
use crate::tokens::{Cut, Cutter};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::WordRule;
use crate::vocabulary::Vocabulary;

/// The most ways to choose one cut for each word.
const MAX_CHOICES: usize = 128;

/// Every way to understand the text, the most likely one first. The list is never empty.
/// `Parser.parse`
pub(crate) fn interpretations(
    text: &str,
    vocabulary: &Vocabulary,
    grammar: &Grammar,
    radicals: Radicals,
    budget: &mut Budget,
) -> Result<Vec<Tree>, Refusal> {
    match_brackets(text)?;
    let (name, ratio) = split_ratio(text)?;
    // The cutter gives the budget back at once.
    let (words, spaces) = words_of(name, &mut Cutter::new(vocabulary, grammar, budget)?)?;
    let setting = Setting {
        patterns: vocabulary.word_patterns(),
        radicals,
        spaces,
        compounds: ratio.as_ref().map(Vec::len),
    };
    let mut trees = Vec::new();
    // The first reason of a word rule, and the last one about the compounds, as in OPSIN.
    let mut no_rule = None;
    let mut wrong_count = None;
    for choice in choices(&words)? {
        let (mut tree, compounds) = write(name, &choice, vocabulary, budget)?;
        let grouped = Grouping {
            tree: &mut tree,
            setting,
            budget: &mut *budget,
        }
        .run(compounds);
        match grouped {
            Ok(()) => match count_compounds(&mut tree, ratio.as_deref()) {
                Ok(()) => trees.push(tree),
                Err(refusal) => wrong_count = Some(refusal),
            },
            Err(refusal @ Refusal::LimitReached(_)) => return Err(refusal),
            Err(refusal) => {
                no_rule.get_or_insert(refusal);
            }
        }
    }
    if trees.is_empty() {
        let nothing = || Refusal::Contradiction("the name has no words".to_owned());
        return Err(wrong_count.or(no_rule).unwrap_or_else(nothing));
    }
    trees.sort_by_cached_key(rank);
    Ok(trees)
}

/// The words of a name, and whether spaces without a meaning may still be removed.
fn words_of(name: &str, cutter: &mut Cutter<'_>) -> Result<(Vec<SplitWord>, Spaces), Refusal> {
    if name.contains(", ") {
        let turned = turn_round(name, cutter);
        match turned.and_then(|turned| split(&turned, Spaces::Keep, cutter)) {
            Ok(Phrase::Words(words)) => return Ok((words, Spaces::Keep)),
            Err(refusal @ Refusal::LimitReached(_)) => return Err(refusal),
            // It is not a name of the index, and is read as it is written.
            Ok(Phrase::Stuck(_)) | Err(_) => {}
        }
    }
    match split(name, Spaces::Remove, cutter)? {
        Phrase::Words(words) => Ok((words, Spaces::Remove)),
        Phrase::Stuck(stuck) => Err(stuck.refusal()),
    }
}

/// Takes the ratio of the compounds, such as `(1:2)`, from the end of a name.
/// `matchStoichiometryIndication`, `Parser.processStoichiometryIndication`
fn split_ratio(name: &str) -> Result<(&str, Option<Vec<u16>>), Refusal> {
    let without = Ok((name, None));
    let Some(open) = name.strip_suffix(['}', ']', ')']) else {
        return without;
    };
    let Some((before, ratio)) = open.rsplit_once(['{', '[', '(']) else {
        return without;
    };
    let is_number = |part: &str| {
        part == "?" || !part.is_empty() && part.bytes().all(|digit| digit.is_ascii_digit())
    };
    if !ratio.contains([':', '/']) || !ratio.split([':', '/']).all(is_number) {
        return without;
    }
    let sign = if ratio.contains(':') { ':' } else { '/' };
    let amounts = ratio.split(sign).map(|part| match part {
        "?" => Some(1),
        _ => part.parse().ok().filter(|amount| *amount > 0),
    });
    let amounts = amounts.collect::<Option<Vec<u16>>>();
    let wrong = || Refusal::Contradiction(format!("the ratio {ratio} has no meaning"));
    let before = before.strip_suffix(' ').unwrap_or(before);
    Ok((before, Some(amounts.ok_or_else(wrong)?)))
}

/// One cut for each word, in every way. The last cut of a word comes first, and the last word
/// changes first. `Parser.generateParseCombinations`
fn choices(words: &[SplitWord]) -> Result<Vec<Vec<(&SplitWord, &Cut)>>, Refusal> {
    let mut count = 1_usize;
    for word in words {
        count = count.saturating_mul(word.ways.len());
        if count > MAX_CHOICES {
            let reason = "its words can be understood in too many ways".to_owned();
            return Err(Refusal::Contradiction(reason));
        }
    }
    let mut choices = vec![Vec::new()];
    for word in words {
        let longer = choices.iter().flat_map(|choice: &Vec<_>| {
            word.ways.iter().rev().map(|way| {
                let mut longer = choice.clone();
                longer.push((word, way));
                longer
            })
        });
        choices = longer.collect();
    }
    Ok(choices)
}

/// Compares the number of compounds with what the name says, and writes their amounts.
/// `Parser.applyStoichiometryIndicationToWordRules`
fn count_compounds(tree: &mut Tree, ratio: Option<&[u16]>) -> Result<(), Refusal> {
    let compounds = tree.children(Tree::root()).to_vec();
    if let Some(ratio) = ratio {
        let (found, written) = (compounds.len(), ratio.len());
        if found != written {
            let reason =
                format!("the ratio is about {written} compounds, and the name has {found}");
            return Err(Refusal::Contradiction(reason));
        }
        for (compound, amount) in compounds.iter().zip(ratio) {
            if let Part::Words(words) = &mut tree.node_mut(*compound).part {
                words.amount = Some(*amount);
            }
        }
    }
    if compounds.is_empty() {
        return Err(Refusal::Empty);
    }
    if compounds.len() < 2 && *tree.part(Tree::root()) == (Part::Name { is_salt: true }) {
        let reason = "it is a salt, and only one compound is given".to_owned();
        return Err(Refusal::Contradiction(reason));
    }
    Ok(())
}

/// The place of a tree among the others, the smallest first: compounds before substituents, then
/// few parts that hold nothing, then few parts. `SortParses`
fn rank(tree: &Tree) -> (bool, usize, usize) {
    let first = tree.children(Tree::root()).first();
    let rule = first.map(|first| tree.part(*first));
    let is_substituent =
        matches!(rule, Some(Part::Words(words)) if words.rule == WordRule::Substituent);
    let is_empty = |id: &NodeId| tree.children(*id).is_empty();
    let empty = tree.descendants(Tree::root()).filter(is_empty).count();
    let all = tree.descendants(Tree::root()).count();
    (is_substituent, empty, all)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reading::Limit;
    use crate::words::samples::{Tables, rules};

    /// `ParserTest`: the tests of `compound with`, of the semicolon, of salts and of esters.
    #[test]
    fn each_compound_has_its_own_word_rule() {
        let tables = Tables::load();
        for (name, expected) in [
            ("methanol compound with acetate", 2),
            ("methanol compd. with acetate", 2),
            ("methanol and acetate", 2),
            ("methanol COMPOUND WITH acetate", 2),
            (
                "ethyl acetate compound with methyl acetate compound with methanol",
                3,
            ),
            ("methanol acetate", 1),
            ("methanol; acetate", 2),
            ("ethyl acetate; methyl acetate; methanol", 3),
            ("benzene; ethane", 2),
            ("Piperidine, 1-(1-oxopropyl)-", 1),
            ("methanol acetate (1:1)", 2),
            ("benzamide, trifluoroacetic acid salt", 2),
        ] {
            for tree in tables.trees(name) {
                assert_eq!(rules(&tree).len(), expected, "{name}");
            }
        }
    }

    /// `ParserTest`: the tests of names without a meaning, and
    /// `NameToStructureConfigurationsTest.testAllowRadicals`
    #[test]
    fn a_name_without_a_compound_is_refused() {
        let tables = Tables::load();
        let read = |name| tables.read(name, Radicals::Refuse).map(|trees| trees.len());
        let rest = "bacon".to_owned();
        assert!(
            matches!(read("chunky bacon"), Err(Refusal::Unknown { .. })),
            "{rest}"
        );
        assert_eq!(read("chloro"), Err(Refusal::Radical));
        for name in ["pyridine salt", "salt", "(1:2)", "ethyl(benzene"] {
            assert!(
                matches!(read(name), Err(Refusal::Contradiction(_))),
                "{name}"
            );
        }
        let trees = tables.read("methyl", Radicals::Accept).unwrap();
        assert_eq!(rules(&trees[0]), [WordRule::Substituent]);
    }

    /// `ParserTest`: the tests of `processStoichiometryIndication`
    #[test]
    fn a_ratio_ends_a_name() {
        for (text, amounts) in [
            ("x (1:2)", vec![1, 2]),
            ("x[1/1/2]", vec![1, 1, 2]),
            ("x {1:2:?}", vec![1, 2, 1]),
        ] {
            assert_eq!(split_ratio(text), Ok(("x", Some(amounts))), "{text}");
        }
        for text in [
            "x (0:1)",
            "x (1:0)",
            "x [1/0]",
            "x (1:99999999999)",
            "x (1:2/3)",
        ] {
            let refused = split_ratio(text);
            assert!(matches!(refused, Err(Refusal::Contradiction(_))), "{text}");
        }
        for text in [
            "x",
            "x (1)",
            "x (-1:1)",
            "x (1:1.5)",
            "x (1:abc)",
            "x (:)",
            "x 1:2)",
        ] {
            assert_eq!(split_ratio(text), Ok((text, None)), "{text}");
        }
    }

    #[test]
    fn a_ratio_gives_each_compound_its_amount() {
        let tables = Tables::load();
        let trees = tables.trees("methanol compound with ethanol (1:2)");
        let compounds = trees[0].children(Tree::root()).iter();
        let amounts = compounds.map(|id| {
            let Part::Words(words) = trees[0].part(*id) else {
                panic!("not a group of words");
            };
            words.amount
        });
        assert_eq!(amounts.collect::<Vec<_>>(), [Some(1), Some(2)]);
        let refused = tables.read("methanol (1:2)", Radicals::Refuse);
        assert!(matches!(refused, Err(Refusal::Contradiction(_))));
    }

    #[test]
    fn the_simplest_tree_comes_first() {
        let tables = Tables::load();
        for name in ["ethylene", "acrylamide", "benzal chloride"] {
            let trees = tables.read(name, Radicals::Accept).unwrap();
            let ranks: Vec<_> = trees.iter().map(rank).collect();
            assert!(ranks.is_sorted(), "{name}: {ranks:?}");
            assert!(!ranks[0].0, "{name}");
        }
    }

    /// Text of a hostile name costs work, and the work has a limit.
    #[test]
    fn long_names_end() {
        let tables = Tables::load();
        for part in [
            "ethyl ", "benzene ", "(", "chloro", "eth ", "salt ", "1,", "oxy-",
        ] {
            let name = part.repeat(2_048 / part.len());
            match tables.read(name.trim(), Radicals::Accept) {
                Ok(trees) => assert!(!trees.is_empty()),
                Err(Refusal::LimitReached(limit)) => assert_eq!(limit, Limit::Work),
                Err(_) => {}
            }
        }
    }
}
