//! What the rules ask about the parts of a name.

use crate::draft::Draft;
use crate::fragment::fragments::FragmentId;
use crate::reading::{Doubt, Refusal};
use crate::tree::arena::NodeId;
use crate::tree::groups::Group;
use crate::tree::part::Part;
use crate::tree::suffixes::{Suffix, SuffixKind};
use crate::vocabulary::lookup::Vocabulary;
use crate::vocabulary::suffix_rules::{NoSuffixRule, SuffixStep};

pub(crate) fn refused(reason: impl Into<String>) -> Refusal {
    Refusal::Contradiction(reason.into())
}

/// Notes that the name does not say something. `BuildState.addIsAmbiguous`
pub(super) fn doubt(draft: &mut Draft, reason: String) {
    draft.doubts.push(Doubt::Ambiguous(reason));
}

pub(crate) fn group_at(draft: &Draft, node: NodeId) -> Result<&Group, Refusal> {
    let group = draft.tree.part(node).group();
    group.ok_or_else(|| refused("a suffix has no group before it"))
}

pub(crate) fn fragment_of(draft: &Draft, group: NodeId) -> Result<FragmentId, Refusal> {
    let fragment = draft.fragment(group);
    fragment.ok_or_else(|| refused(format!("{} has no atoms", draft.tree.node(group).text)))
}

pub(crate) fn suffix_at(draft: &Draft, node: NodeId) -> Result<&Suffix, Refusal> {
    let suffix = draft.tree.part(node).suffix();
    suffix.ok_or_else(|| refused("a suffix was expected"))
}

pub(crate) fn suffix_mut(draft: &mut Draft, node: NodeId) -> Result<&mut Suffix, Refusal> {
    let suffix = draft.tree.node_mut(node).part.suffix_mut();
    suffix.ok_or_else(|| refused("a suffix was expected"))
}

/// The letters of a suffix for a reason, or its name in the tables when a rule added it.
pub(super) fn title(draft: &Draft, suffix: NodeId) -> String {
    let node = draft.tree.node(suffix);
    match node.part.suffix() {
        Some(part) if node.text.is_empty() => part.name.as_table().to_owned(),
        Some(_) | None => node.text.to_string(),
    }
}

/// All suffixes behind a group, in the order of the name.
pub(crate) fn suffixes_after(draft: &Draft, group: NodeId) -> impl Iterator<Item = NodeId> {
    let tree = &draft.tree;
    let siblings = tree.siblings_after(group);
    siblings.filter(|node| matches!(tree.part(*node), Part::Suffix(_)))
}

/// The suffixes behind a group that do more than change a charge.
/// `OpsinTools.getNextNonChargeSuffix`
pub(super) fn uncharged_after(draft: &Draft, group: NodeId) -> impl Iterator<Item = NodeId> {
    suffixes_after(draft, group).filter(|node| {
        let suffix = draft.tree.part(*node).suffix();
        suffix.is_some_and(|suffix| suffix.kind != SuffixKind::Charge)
    })
}

/// What a suffix does to its group. `SuffixRules.getSuffixRuleTags`
pub(super) fn steps_of<'tables>(
    draft: &Draft,
    group: NodeId,
    suffix: NodeId,
    vocabulary: &'tables Vocabulary,
) -> Result<&'tables [SuffixStep], Refusal> {
    let data = group_at(draft, group)?;
    let name = suffix_at(draft, suffix)?.name;
    let family = vocabulary.suffix_family(data.kind);
    let steps = vocabulary.suffix_steps(family, name, data.subkind);
    steps.map_err(|missing| {
        let which = match missing {
            NoSuffixRule::Family => "this kind of group",
            NoSuffixRule::Subkind => "this group",
        };
        let group = &draft.tree.node(group).text;
        let suffix = title(draft, suffix);
        refused(format!("{which} takes no such suffix: {group}, {suffix}"))
    })
}
