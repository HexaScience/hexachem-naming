//! Puts what stands between two brackets into one part.

use super::look::{contradiction, group, move_to_front, pay, text};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};

/// Nests the substituents and roots, and gives the new brackets.
/// `ComponentGenerator.findAndStructureBrackets`
///
/// The outer bracket comes first, because it takes what stands between it and an inner one. OPSIN
/// calls itself for the inner ones. Here they wait in a list, so their depth takes no stack.
pub(super) fn nest(
    tree: &mut Tree,
    holders: &[NodeId],
    budget: &mut Budget,
) -> Result<Vec<NodeId>, Refusal> {
    let mut brackets = Vec::new();
    let mut waiting = vec![holders.to_vec()];
    while let Some(holders) = waiting.pop() {
        for bracket in nest_outer(tree, &holders, budget)? {
            brackets.push(bracket.node);
            if bracket.has_inner {
                let inside = tree.descendants(bracket.node);
                let is_holder =
                    |id: &NodeId| matches!(tree.part(*id), Part::Substituent | Part::Root);
                waiting.push(inside.filter(is_holder).collect());
            }
        }
    }
    Ok(brackets)
}

struct Outer {
    node: NodeId,
    has_inner: bool,
}

/// Finds the pairs of brackets that stand in no other pair.
fn nest_outer(
    tree: &mut Tree,
    holders: &[NodeId],
    budget: &mut Budget,
) -> Result<Vec<Outer>, Refusal> {
    let mut found = Vec::new();
    let mut open = None;
    let mut inner: usize = 0;
    let mut has_inner = false;
    for holder in holders {
        let children = tree.children(*holder).to_vec();
        pay(budget, children.len() + 1)?;
        for child in children {
            let Some(start) = open else {
                if matches!(tree.part(child), Part::OpenBracket) {
                    open = Some(child);
                } else if matches!(tree.part(child), Part::CloseBracket) {
                    return Err(no_match());
                }
                continue;
            };
            if matches!(tree.part(child), Part::OpenBracket) {
                inner += 1;
                has_inner = true;
            } else if matches!(tree.part(child), Part::CloseBracket) {
                if let Some(less) = inner.checked_sub(1) {
                    inner = less;
                    continue;
                }
                let node = wrap(tree, start, child)?;
                found.push(Outer { node, has_inner });
                open = None;
                has_inner = false;
            }
        }
    }
    if open.is_some() {
        return Err(no_match());
    }
    Ok(found)
}

fn no_match() -> Refusal {
    contradiction("the brackets do not match")
}

/// Puts the substituents from the one with the opening bracket to the one with the closing bracket
/// into a new part. `ComponentGenerator.structureBrackets`
fn wrap(tree: &mut Tree, open: NodeId, close: NodeId) -> Result<NodeId, Refusal> {
    let (Some(first), Some(last)) = (tree.parent(open), tree.parent(close)) else {
        return Err(no_match());
    };
    if tree.parent(first) != tree.parent(last) {
        return Err(contradiction(
            "a bracket opens in one word and closes in another",
        ));
    }
    let bracket = Node::added(Part::Bracket(BracketOrigin::Written));
    let bracket = tree.wrap([first, last], bracket)?;
    // A position or a multiplier in front of the bracket is about all of it.
    let before: Vec<_> = tree.siblings_before(open).collect();
    for node in before {
        tree.prepend(bracket, node)?;
    }
    let after: Vec<_> = tree.siblings_after(close).collect();
    for node in after {
        tree.append(bracket, node)?;
    }
    tree.detach(open);
    tree.detach(close);
    Ok(bracket)
}

/// Replacements in front of a bracket, as `oxa` in `2-oxa-(...)`, belong to the last group behind
/// it. `ComponentGenerator.moveDetachableHetAtomRepl`
pub(super) fn move_replacements(tree: &mut Tree, bracket: NodeId) -> Result<(), Refusal> {
    let children = tree.children(bracket);
    let is_atom = |node: &NodeId| matches!(tree.part(*node), Part::Heteroatom(_));
    let Some(last) = children.iter().rposition(is_atom) else {
        return Ok(());
    };
    let moved = children.get(..=last).unwrap_or(&[]).to_vec();
    let has_group = |holder: &NodeId| {
        let mut parts = tree.children(*holder).iter();
        parts.any(|part| group(tree, *part).is_some())
    };
    let target = tree.siblings_after(bracket).filter(has_group).last();
    let target = target.ok_or_else(|| {
        let name = moved.first().map_or("", |first| text(tree, *first));
        contradiction(format!("no group follows that \"{name}\" could change"))
    })?;
    move_to_front(tree, target, &moved)
}
