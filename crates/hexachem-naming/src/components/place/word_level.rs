//! Multipliers of whole words, as in `diethyl butanedioate`.

use super::outer_positions::{are_for_word, unused};
use super::parts::{children, group, is_locants, multiplier, positions, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Surroundings, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::word_rules::WordRule;

/// Writes a multiplied word several times: `diethyl` becomes `ethyl ethyl`. `count` is the number
/// of words in the name. `processWordLevelMultiplierIfApplicable`
pub(in crate::components) fn write_out(
    draft: &mut Draft,
    word: NodeId,
    root: Option<NodeId>,
    rule: WordRule,
    words: usize,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let &[unit] = tree.children(word) else {
        let is_fraction = |id| matches!(tree.part(id), Part::Fraction(_));
        if root.is_some_and(|root| tree.descendants(root).any(is_fraction)) {
            return Err(refused("a fraction stands inside a chemical name"));
        }
        return Ok(());
    };
    let times = children(tree, unit, |part| matches!(part, Part::Multiplier(_)));
    let times = times.first().copied();
    let Some((times, count)) = times.and_then(|id| Some((id, multiplier(tree, id)?))) else {
        return Ok(());
    };
    let at = positions_of_copies(draft, unit, count, rule, budget)?;
    let tree = &draft.tree;
    expect_nine(tree, times)?;
    let is_clear = count == 1 && is_before_element(tree, times) || counts_ions(draft, unit);
    if words == 1 && !is_clear {
        let reason = "a multiplier starts the name, as in triphosgene, which may be another name";
        return Err(refused(reason));
    }
    if let Some((node, first)) = at
        .as_ref()
        .and_then(|(node, at)| Some((*node, at.first()?)))
    {
        draft.tree.node_mut(word).locants = vec![first.clone()];
        draft.tree.detach(node);
    }
    if count == 1 {
        return Ok(());
    }
    // What stands before the multiplier is there once.
    let kept: Vec<_> = draft.tree.siblings_before(times).collect();
    for part in &kept {
        draft.tree.detach(*part);
    }
    draft.tree.detach(times);
    let mut last = word;
    for place in 1..usize::from(count) {
        let copy = draft.copy(word, 0, budget)?;
        if let Some(locant) = at.as_ref().and_then(|(_, at)| at.get(place)) {
            draft.tree.node_mut(copy).locants = vec![locant.clone()];
        }
        draft.tree.put_after(last, copy)?;
        last = copy;
    }
    for part in kept {
        draft.tree.prepend(unit, part)?;
    }
    Ok(())
}

/// Whether the multiplier in front of a part of a salt says how often that part is there, as in
/// `dichloride`, `trisodium`, `dihydrate` and `bis(acetic acid)`. Any other word keeps its doubt:
/// `triphosgene` is not three molecules of phosgene.
fn counts_ions(draft: &Draft, unit: NodeId) -> bool {
    let tree = &draft.tree;
    if tree.surroundings == Surroundings::Alone {
        return false;
    }
    if matches!(tree.part(unit), Part::Bracket(_)) {
        return true;
    }
    let fragments = tree.groups(unit).filter_map(|group| draft.fragment(group));
    let charge: i32 = fragments
        .map(|fragment| draft.workshop.charge_of(fragment))
        .sum();
    let mut groups = tree.groups(unit);
    let (Some(only), None) = (groups.next(), groups.next()) else {
        return charge != 0;
    };
    let kinds = group(tree, only).map(|group| (group.kind, group.subkind));
    let atoms = draft
        .fragment(only)
        .map(|fragment| draft.workshop.fragment(fragment).atoms());
    let lone_atom = match atoms {
        Some([atom]) => draft.workshop.atom(*atom).element.known(),
        _ => None,
    };
    charge != 0
        || match kinds {
            Some((_, GroupSubkind::SaltComponent)) => true,
            Some((GroupKind::ElementaryAtom, _)) => lone_atom.is_some_and(Element::is_metal),
            // `hydrochloride`
            Some((GroupKind::SimpleGroup, _)) => lone_atom.is_some_and(Element::is_halogen),
            _ => false,
        }
}

/// One position for each copy, as in `O,S-dimethyl phosphorothioate`, with its node.
fn positions_of_copies(
    draft: &Draft,
    unit: NodeId,
    count: u16,
    rule: WordRule,
    budget: &mut Budget,
) -> Result<Option<(NodeId, Vec<crate::locant::Locant>)>, Refusal> {
    let tree = &draft.tree;
    let nodes = children(tree, unit, is_locants);
    let [node] = *nodes.as_slice() else {
        return if nodes.is_empty() {
            Ok(None)
        } else {
            Err(unused(tree, &nodes))
        };
    };
    let at = positions(tree, node).unwrap_or_default();
    if at.len() != usize::from(count) || !are_for_word(draft, unit, &nodes, rule, budget)? {
        return Err(unused(tree, &nodes));
    }
    Ok(Some((node, at.to_vec())))
}

/// `non` alone means "not", and `nona` means 9. `checkForNonConfusedWithNona`
fn expect_nine(tree: &Tree, times: NodeId) -> Result<(), Refusal> {
    let data = tree.node(times);
    let is_nona = data.skipped.starts_with(['a', 'A']);
    if data.text.as_ref() == "non" && !is_nona {
        return Err(refused(
            "\"non\" probably means \"not\", and nine is \"nona\"",
        ));
    }
    Ok(())
}

/// `monooxygen` says that single atoms are meant. `isMonoFollowedByElement`
fn is_before_element(tree: &Tree, times: NodeId) -> bool {
    tree.next_sibling(times).is_some_and(|next| {
        let kind = group(tree, next).map(|group| group.kind);
        kind == Some(GroupKind::ElementaryAtom)
            || kind.is_some() && tree.node(next).text.as_ref() == "hydrogen"
    })
}
