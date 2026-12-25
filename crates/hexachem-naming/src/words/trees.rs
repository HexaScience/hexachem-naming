//! Writes the words of a name into a tree.

use super::grouping::Entry;
use super::spaces::SplitWord;
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tokens::{Cut, Piece};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::{Word, WordKind};
use crate::vocabulary::Vocabulary;

/// Writes the words, each cut in the given way. The result has one list of words for each
/// compound of a mixture. `Parser.parse`
pub(super) fn write(
    name: &str,
    words: &[(&SplitWord, &Cut)],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(Tree, Vec<Vec<Entry>>), Refusal> {
    let mut tree = Tree::new(name);
    let mut compounds = vec![Vec::new()];
    for (word, cut) in words {
        // The hyphen before a functional term means nothing.
        let text = word.text.strip_prefix('-').unwrap_or(&word.text);
        let kind = cut.kind();
        let part = Part::Word(Word {
            kind,
            is_salt: false,
        });
        let node = tree.append_new(Tree::root(), Node::new(part, text))?;
        write_word(&mut tree, node, cut, vocabulary, budget)?;
        if let Some(compound) = compounds.last_mut() {
            compound.push(Entry::new(node, kind));
        }
        if word.ends_component {
            compounds.push(Vec::new());
        }
    }
    let separated = compounds.iter().filter(|words| !words.is_empty());
    tree.is_list = separated.count() > 1;
    Ok((tree, compounds))
}

/// `Parser.writeWordXML`
fn write_word(
    tree: &mut Tree,
    word: NodeId,
    cut: &Cut,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut parts = cut.parts().peekable();
    while let Some(pieces) = parts.next() {
        // Only the last part says what the word is.
        let part = match cut.kind() {
            _ if parts.peek().is_some() => Part::Substituent,
            WordKind::Full => Part::Root,
            WordKind::FunctionalTerm => Part::FunctionalTerm,
            WordKind::Substituent | WordKind::Polymer => Part::Substituent,
        };
        let holder = tree.append_new(word, Node::added(part))?;
        let mut last = None;
        for Piece { token, text, .. } in pieces {
            budget.spend(1)?;
            let token = vocabulary.token(*token);
            if let Some(part) = &token.part {
                let mut node = Node::new(part.clone(), text);
                node.locants.extend(token.locant.clone());
                last = Some(tree.append_new(holder, node)?);
            } else if let Some(last) = last
                && !text.is_empty()
            {
                let skipped = &mut tree.node_mut(last).skipped;
                *skipped = [&**skipped, text].concat().into();
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::locant::Locant;
    use crate::tree::arena::Tree;
    use crate::tree::part::Part;
    use crate::words::samples::{Tables, drawing};

    #[test]
    fn a_word_holds_its_substituents_and_its_main_part() {
        let tables = Tables::load();
        let trees = tables.trees("2-Chloropropane-1,2-diol");
        let expected = "\
Simple 2-Chloropropane-1,2-diol
  Full 2-Chloropropane-1,2-diol
    Substituent
      WrittenLocants 2-
      Group chloro
    Root
      Group prop
      Unsaturation ane -
      WrittenLocants 1,2-
      Multiplier di
      Suffix ol
";
        assert_eq!(drawing(&trees[0]), expected);
    }

    #[test]
    fn a_token_brings_its_position() {
        let tables = Tables::load();
        let trees = tables.trees("D-gluconic acid");
        let positions = trees.iter().any(|tree| {
            tree.descendants(Tree::root()).any(|id| {
                let node = tree.node(id);
                matches!(node.part, Part::Suffix(_)) && node.locants == [Locant::from_normal("1")]
            })
        });
        assert!(positions, "{}", drawing(&trees[0]));
    }
}
