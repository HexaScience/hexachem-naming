//! Two suffixes at the ends of one chain, as in `butanedioic acid`.

use super::parts::{children, group, is_group, is_suffix, previous_of};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffixes::{SuffixKind, SuffixShape};

/// Puts the first of two suffixes that end a chain at its start and the second at its end.
/// `assignImplicitLocantsToDiTerminalSuffixes`
pub(in crate::components) fn place_at_ends(draft: &mut Draft, unit: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let first = children(tree, unit, is_suffix).first().copied();
    let first = first.filter(|first| ends_chain(tree, *first));
    let Some(first) = first else {
        return Ok(());
    };
    let second = tree
        .next_sibling(first)
        .filter(|next| ends_chain(tree, *next));
    let is_chain = |id: &NodeId| group(tree, *id).is_some_and(|it| it.kind == GroupKind::Chain);
    let chain = previous_of(tree, first, is_group).filter(is_chain);
    let (Some(second), Some(chain)) = (second, chain) else {
        return Ok(());
    };
    let length = draft.workshop.chain_length(draft.fragment_of(chain)?);
    if length >= 2 {
        let tree = &mut draft.tree;
        tree.node_mut(first).locants = vec![Locant::from_normal("1")];
        tree.node_mut(second).locants = vec![Locant::from_normal(&length.to_string())];
    }
    Ok(())
}

/// `isATerminalSuffix`
fn ends_chain(tree: &Tree, node: NodeId) -> bool {
    let Part::Suffix(suffix) = tree.part(node) else {
        return false;
    };
    let is_at_end = suffix.kind == SuffixKind::Inline || suffix.shape == SuffixShape::Terminal;
    is_at_end && tree.node(node).locants.is_empty()
}
