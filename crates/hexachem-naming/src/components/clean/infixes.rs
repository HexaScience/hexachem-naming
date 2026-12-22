//! Gives a suffix the letters inside it that replace its oxygen, such as `thio` in `thioic`.

use std::iter;

use super::look::{
    children_where, contradiction, count, is_multiplier, is_suffix, joined, next_except, pay,
    previous_except, suffix, suffix_mut, text,
};
use super::peroxo::orient_peroxy_groups;
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::MultiplierKind;

/// `ComponentGenerator.processInfixes`
///
/// An infix that is still in the tree afterwards has a multiplier whose meaning depends on the
/// atoms: `ethanedithioic` has one acid with two sulfur atoms, or two acids. The suffix has the
/// infix once then, and the package that applies suffixes decides.
pub(super) fn give_infixes(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    orient_peroxy_groups(tree, holder)?;
    for node in children_where(tree, holder, is_infix) {
        let passed = |part: &Part| {
            matches!(
                part,
                Part::Infix(_)
                    | Part::SuffixPrefix(_)
                    | Part::Multiplier(_)
                    | Part::StructuralOpenBracket
                    | Part::StructuralCloseBracket
            )
        };
        let suffix = next_except(tree, node, passed).filter(|next| is_suffix(tree.part(*next)));
        let suffix = suffix
            .ok_or_else(|| contradiction(format!("no suffix follows \"{}\"", text(tree, node))))?;
        give_infix(tree, node, suffix, budget)?;
    }
    Ok(())
}

const fn is_infix(part: &Part) -> bool {
    matches!(part, Part::Infix(_))
}

fn give_infix(
    tree: &mut Tree,
    node: NodeId,
    owner: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Part::Infix(infix) = tree.part(node) else {
        return Ok(());
    };
    let infix = infix.clone();
    let name = text(tree, node).to_owned();
    let misplaced = || contradiction(format!("\"{name}\" stands behind no group"));
    let before = tree.previous_sibling(node).ok_or_else(misplaced)?;
    let is_second = suffix(tree, owner).is_some_and(|owner| !owner.infixes.is_empty());
    let mut times = 1;
    if let Some(number) = count(tree, before) {
        let front = tree.previous_sibling(before).ok_or_else(misplaced)?;
        let is_bracketed = is_open(tree, front);
        if is_bracketed || is_second || counts_infix(tree, node, front) {
            if is_bracketed {
                take_brackets(tree, front, owner)?;
            }
            times = number;
            tree.detach(before);
            tree.detach(node);
        } else if is_for_groups(tree, before) {
            // `ethanebisthioic`: two acids, each with one sulfur atom.
            tree.detach(node);
        }
    } else {
        tree.detach(node);
        if is_open(tree, before) {
            take_brackets(tree, before, owner)?;
        }
    }
    // `acetamidooxy` has an amide and an oxygen. Other suffixes cannot make a substituent here.
    if matches!(name.as_str(), "amid" | "hydrazid")
        && &*tree.node(node).skipped == "o"
        && text(tree, owner) == "oxy"
    {
        let written = joined(tree, node, owner);
        return Err(contradiction(format!(
            "\"{name}\" in \"{written}\" is a suffix of its own"
        )));
    }
    pay(budget, usize::from(times))?;
    if let Some(owner) = suffix_mut(tree, owner) {
        owner
            .infixes
            .extend(iter::repeat_n(infix, usize::from(times)));
    }
    Ok(())
}

fn is_open(tree: &Tree, node: NodeId) -> bool {
    matches!(tree.part(node), Part::StructuralOpenBracket)
}

fn is_for_groups(tree: &Tree, node: NodeId) -> bool {
    matches!(
        tree.part(node),
        Part::Multiplier(multiplier) if multiplier.kind == MultiplierKind::Group
    )
}

/// Whether a multiplier can only mean the infix behind it: a second multiplier counts the suffix,
/// or a part such as `phosphono` says where the oxygen atoms are.
fn counts_infix(tree: &Tree, infix: NodeId, front: NodeId) -> bool {
    let passed = |part: &Part| matches!(part, Part::Multiplier(_) | Part::Infix(_));
    let has_prefix = previous_except(tree, infix, passed)
        .is_some_and(|before| matches!(tree.part(before), Part::SuffixPrefix(_)));
    has_prefix || is_multiplier(tree.part(front))
}

/// Takes away the brackets around an infix with its suffix, as in `(dithioate)`, or around infixes
/// alone, as in `carbo(dithioperoxo)thioic`. `ComponentGenerator.findCloseBracketBeforeSuffix`
fn take_brackets(tree: &mut Tree, open: NodeId, suffix: NodeId) -> Result<(), Refusal> {
    let is_close = |node: &NodeId| matches!(tree.part(*node), Part::StructuralCloseBracket);
    let close = tree
        .siblings_after(open)
        .take_while(|node| *node != suffix)
        .find(is_close)
        .or_else(|| tree.next_sibling(suffix).filter(is_close));
    let close = close.ok_or_else(|| {
        contradiction(format!(
            "the bracket around \"{}\" does not close",
            text(tree, suffix)
        ))
    })?;
    tree.detach(open);
    tree.detach(close);
    Ok(())
}

/// Gives a suffix what stands between it and its group, as `sulfon` in `sulfonamide`.
/// `ComponentGenerator.processSuffixPrefixes`
pub(super) fn give_prefixes(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::SuffixPrefix(_))) {
        let Part::SuffixPrefix(prefix) = tree.part(node) else {
            continue;
        };
        let prefix = prefix.clone();
        let next = tree.next_sibling(node);
        let Some(suffix) = next.and_then(|next| suffix_mut(tree, next)) else {
            let name = text(tree, node);
            return Err(contradiction(format!("no suffix follows \"{name}\"")));
        };
        suffix.prefix = Some(prefix);
        tree.detach(node);
    }
    Ok(())
}
