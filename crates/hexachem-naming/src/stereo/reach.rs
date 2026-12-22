//! Which fragments a term can be about, the most likely one first.

use std::collections::BTreeSet;

use crate::draft::Draft;
use crate::fragment::fragments::FragmentId;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

/// The fragments behind the part that a term stands in, as for a substituent, then those in that
/// part itself, the last one first. `(5S)-5-ethyl-6-methylheptane` is about the heptane.
pub(super) fn near(draft: &Draft, term: NodeId) -> Vec<FragmentId> {
    let Some(holder) = draft.tree.parent(term) else {
        return Vec::new();
    };
    let mut found = draft.fragments_in_reach(holder);
    found.extend(inside(draft, holder));
    once(found)
}

/// The fragments of the words behind, for a term in the first part of its word:
/// `(3R)-ethyl 3-aminobutanoate`
pub(super) fn in_words_behind(draft: &Draft, term: NodeId) -> Vec<FragmentId> {
    let tree = &draft.tree;
    let Some((holder, word)) = word_around(tree, term) else {
        return Vec::new();
    };
    if tree.children(word).first() != Some(&holder) {
        return Vec::new();
    }
    of_words(draft, tree.siblings_after(word), |_| true)
}

/// The fragments of the compounds beside a word that is only a substituent, for the terms of
/// double bonds. OPSIN looks for them in another way than for the terms of atoms.
pub(super) fn in_compounds_beside(draft: &Draft, term: NodeId) -> Vec<FragmentId> {
    let tree = &draft.tree;
    let Some((_, word)) = word_around(tree, term) else {
        return Vec::new();
    };
    let words = tree.parent(word).map(|words| tree.children(words));
    let is_kind = |node: NodeId, kind: WordKind| matches!(tree.part(node), Part::Word(word) if word.kind == kind);
    if !is_kind(word, WordKind::Substituent) {
        return Vec::new();
    }
    let words = words.unwrap_or_default().iter().copied();
    of_words(draft, words, |word| is_kind(word, WordKind::Full))
}

/// The fragments that `rac` or `rel` is about: those of the term, and those of all words behind.
pub(super) fn in_whole(draft: &Draft, term: NodeId) -> Vec<FragmentId> {
    let tree = &draft.tree;
    let mut found = near(draft, term);
    let is_word = |node: &NodeId| matches!(tree.part(*node), Part::Word(_));
    if let Some(word) = tree.ancestors(term).find(is_word) {
        found.extend(of_words(draft, tree.siblings_after(word), |_| true));
    }
    once(found)
}

/// The part that holds a term and the word that holds the part.
fn word_around(tree: &Tree, term: NodeId) -> Option<(NodeId, NodeId)> {
    let holder = tree.parent(term)?;
    let word = tree.parent(holder)?;
    matches!(tree.part(word), Part::Word(_)).then_some((holder, word))
}

fn of_words(
    draft: &Draft,
    words: impl Iterator<Item = NodeId>,
    wanted: impl Fn(NodeId) -> bool,
) -> Vec<FragmentId> {
    let words = words.filter(|node| {
        let is_word = matches!(draft.tree.part(*node), Part::Word(_));
        is_word && wanted(*node)
    });
    once(words.flat_map(|word| inside(draft, word)).collect())
}

/// The fragments of the groups in a part, the last one first.
fn inside(draft: &Draft, holder: NodeId) -> Vec<FragmentId> {
    let groups: Vec<_> = draft.tree.groups(holder).collect();
    let fragments = groups.iter().rev().map(|group| draft.fragment(*group));
    fragments.flatten().collect()
}

/// Two groups of a ring system can have the same fragment. It counts once.
fn once(mut fragments: Vec<FragmentId>) -> Vec<FragmentId> {
    let mut seen = BTreeSet::new();
    fragments.retain(|fragment| seen.insert(*fragment));
    fragments
}
