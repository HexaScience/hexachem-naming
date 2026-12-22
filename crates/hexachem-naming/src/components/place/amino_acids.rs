//! Brackets for peptides: a substituent goes to the last amino acid before it, and the acids
//! bind to each other.

use super::parts::{enclose, group, is_locants, units_before};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::part::{BracketOrigin, Part};

/// Turns `alanyl-glycyl-O-phosphono-seryl-alanine` into
/// `((alanyl-glycyl)-O-phosphono-seryl)-alanine`. `addImplicitBracketsToAminoAcids`
pub(in crate::components) fn enclose_acids(
    draft: &mut Draft,
    groups: &[NodeId],
    brackets: &mut Vec<NodeId>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    for node in groups.iter().rev() {
        budget.spend(1)?;
        let is_acid = group(tree, *node).is_some_and(|it| it.kind == GroupKind::AminoAcid);
        if !is_acid || tree.next_group(*node).is_none() {
            continue;
        }
        let first = {
            let mut before = tree.siblings_before(*node);
            before.find(|id| !matches!(tree.part(*id), Part::Multiplier(_)))
        };
        if first.is_some_and(|first| is_locants(tree.part(first))) {
            continue;
        }
        let Some(unit) = tree.parent(*node) else {
            continue;
        };
        let mut parts = units_before(tree, unit);
        if !parts.is_empty() {
            parts.push(unit);
            brackets.push(enclose(tree, &parts, BracketOrigin::Implied)?);
        }
    }
    Ok(())
}
