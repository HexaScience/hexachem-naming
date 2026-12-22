//! `methylene`, `ethylene` and `propylene`, when they are a part of a longer name.

use super::look::{contradiction, count, is_multiplier, pay, text};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{AtomRank, GroupSubkind, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::word_rules::WordRule;

/// `3,4-methylenedioxyphenyl` has one bridge, not a CH2 with two oxygen atoms beside it.
pub(super) fn correct_methylene(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let is_multiplied = tree
        .previous_sibling(node)
        .is_some_and(|before| is_multiplier(tree.part(before)));
    if is_multiplied {
        return Ok(());
    }
    join_dioxy(tree, node, ("C(O)O", [2, 3]))
}

/// The part behind the one that holds a group.
fn next_holder(tree: &Tree, node: NodeId) -> Option<NodeId> {
    tree.next_sibling(tree.parent(node)?)
}

/// The number in front of a group.
fn number_before(tree: &Tree, node: NodeId) -> Option<(NodeId, usize)> {
    let before = tree.previous_sibling(node)?;
    Some((before, usize::from(count(tree, before)?)))
}

fn join_dioxy(
    tree: &mut Tree,
    node: NodeId,
    (structure, ends): (&str, [usize; 2]),
) -> Result<(), Refusal> {
    let next = next_holder(tree, node)
        .filter(|next| matches!(tree.part(*next), Part::Substituent))
        .filter(|_| tree.next_sibling(node).is_none());
    let Some(next) = next else {
        return Ok(());
    };
    let parts = tree.children(next).to_vec();
    let [di, oxy, others @ ..] = parts.as_slice() else {
        return Ok(());
    };
    if text(tree, *di) != "di" || text(tree, *oxy) != "oxy" {
        return Ok(());
    }
    let name = format!("{}dioxy", text(tree, node));
    rebuild(tree, node, structure, Some(ends))?;
    tree.node_mut(node).text = name.into();
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.subkind = GroupSubkind::EpoxyLike;
        group.labels = Labels::None;
    }
    tree.detach(next);
    for other in others.iter().rev() {
        tree.put_after(node, *other)?;
    }
    Ok(())
}

/// Gives a group another structure, with the atoms where it binds.
fn rebuild(
    tree: &mut Tree,
    node: NodeId,
    structure: &str,
    ends: Option<[usize; 2]>,
) -> Result<(), Refusal> {
    let rank = |end: usize| u16::try_from(end).ok().and_then(AtomRank::new);
    let ends: Option<Vec<_>> = ends.into_iter().flatten().map(rank).collect();
    let ends = ends.ok_or_else(|| {
        let name = text(tree, node);
        contradiction(format!("the chain of \"{name}\" is too long"))
    })?;
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.structure = Notation::new(structure);
        group.open_ends = ends;
    }
    Ok(())
}

fn is_glycol(tree: &Tree, node: NodeId) -> bool {
    let words = tree.word_group_of(node);
    words.is_some_and(
        |words| matches!(tree.part(words), Part::Words(words) if words.rule == WordRule::Glycol),
    )
}

/// `tetraethylene glycol` has oxygen between its units, and `triethylenetetramine` has nitrogen.
pub(super) fn correct_ethylene(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some((multiplier, units)) = number_before(tree, node) else {
        return join_dioxy(tree, node, ("C(O)CO", [2, 4]));
    };
    let Some(next) = next_holder(tree, node) else {
        if is_glycol(tree, node) {
            let structure = with_oxygen("CC", units, budget)?;
            // Each unit has two atoms of carbon and one of oxygen, the last one has no oxygen.
            let last = units.saturating_sub(1) * 3 + 2;
            rebuild(tree, node, &structure, Some([1, last]))?;
            label(tree, node, Labels::Numeric);
            tree.detach(multiplier);
        }
        return Ok(());
    };
    let [amines, amine] = tree.children(next) else {
        return Ok(());
    };
    let is_amine = matches!(text(tree, *amine), "amine" | "amin");
    let Some(amines) = count(tree, *amines) else {
        return Ok(());
    };
    if !is_amine || !matches!(tree.part(next), Part::Root) {
        return Ok(());
    }
    if usize::from(amines) != units + 1 {
        return Err(contradiction(format!(
            "{units} units of ethylene do not have {amines} amines between and around them"
        )));
    }
    pay(budget, units)?;
    let structure = format!("{}N", "NCC".repeat(units));
    rebuild(tree, node, &structure, None)?;
    label(tree, node, Labels::Numeric);
    tree.detach(multiplier);
    tree.detach(next);
    if let Some(holder) = tree.parent(node) {
        tree.node_mut(holder).part = Part::Root;
    }
    Ok(())
}

/// `tripropylene glycol` has oxygen between its units.
pub(super) fn correct_propylene(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some((multiplier, units)) = number_before(tree, node) else {
        return Ok(());
    };
    if next_holder(tree, node).is_some() || !is_glycol(tree, node) {
        return Ok(());
    }
    let structure = with_oxygen("CCC", units, budget)?.replace("OCCC", "OC(C)C");
    let last = units.saturating_sub(1) * 4 + 3;
    rebuild(tree, node, &structure, Some([2, last]))?;
    label(tree, node, Labels::None);
    tree.detach(multiplier);
    Ok(())
}

fn with_oxygen(unit: &str, units: usize, budget: &mut Budget) -> Result<String, Refusal> {
    pay(budget, units)?;
    Ok(vec![unit; units.max(1)].join("O"))
}

fn label(tree: &mut Tree, node: NodeId, labels: Labels) {
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.labels = labels;
    }
}
