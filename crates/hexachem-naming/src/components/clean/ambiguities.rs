//! Refuses the cuts of a name that the grammar allows and that nobody means.

use super::look::{
    contradiction, count, group, is_multiplier, is_suffix, joined, next_except, position_count,
    text,
};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::terms::MultiplierKind;

/// Groups that are also the end of a chain name, so that `pentoxy` is one chain with one oxygen.
const ALSO_SUFFIXES: [&str; 11] = [
    "carbonyl",
    "oxy",
    "sulfenyl",
    "sulfinyl",
    "sulfonyl",
    "selenenyl",
    "seleninyl",
    "selenonyl",
    "tellurenyl",
    "tellurinyl",
    "telluronyl",
];

/// `ComponentGenerator.resolveAmbiguities`
pub(super) fn refuse_wrong_cuts(tree: &Tree, holder: NodeId) -> Result<(), Refusal> {
    for child in tree.children(holder) {
        if is_multiplier(tree.part(*child)) {
            check_multiplier(tree, *child)?;
        }
    }
    for child in tree.children(holder) {
        if matches!(tree.part(*child), Part::WrittenFusion) {
            check_fusion(tree, *child)?;
        }
    }
    let mut children = tree.children(holder).iter().copied();
    match children.find(|child| group(tree, *child).is_some()) {
        Some(first) => check_group(tree, first),
        None => Ok(()),
    }
}

fn wrong_cut(tree: &Tree, first: NodeId, second: NodeId) -> Refusal {
    contradiction(format!(
        "\"{}\" does not mean \"{}\" times \"{}\" here",
        joined(tree, first, second),
        text(tree, first),
        text(tree, second)
    ))
}

fn check_multiplier(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let Part::Multiplier(multiplier) = tree.part(node) else {
        return Ok(());
    };
    let Some(next) = tree.next_sibling(node) else {
        return Ok(());
    };
    if multiplier.kind == MultiplierKind::Group {
        return Ok(());
    }
    let count = multiplier.count;
    let before = tree.previous_sibling(node);
    let positions = before.and_then(|before| position_count(tree, before));
    // `tetradec` is a chain of 14, unless there is a position for each of four chains of 10.
    let is_longer_chain = matches!(
        tree.part(next),
        Part::AlkaneCount(length) if count >= 3 && *length >= 10 && *length > count
    ) && positions != Some(usize::from(count));
    // `tetraphenyl` is four times phenyl. `tetraphen-2-yl` and `2-tetraphenyl` are one ring system.
    let is_phenyl = matches!(tree.part(next), Part::HydrocarbonRings(_))
        && count >= 4
        && text(tree, next) == "phen"
        && &*tree.node(next).skipped != "e"
        && tree
            .next_sibling(next)
            .is_some_and(|after| is_suffix(tree.part(after)))
        && positions != Some(1);
    // `pentoxy` is a chain of five with oxygen.
    let is_chain = count > 4
        && !text(tree, node).ends_with('a')
        && group(tree, next).is_some()
        && ALSO_SUFFIXES.contains(&text(tree, next));
    if is_longer_chain || is_phenyl || is_chain {
        return Err(wrong_cut(tree, node, next));
    }
    Ok(())
}

/// `[1,3]` in front of a Hantzsch-Widman name most often gives the places of its atoms, and not
/// the bond where two rings meet.
fn check_fusion(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let written = text(tree, node);
    let Some(inside) = written
        .strip_prefix('[')
        .and_then(|rest| rest.strip_suffix(']'))
    else {
        return Ok(());
    };
    let numbers: Option<Vec<usize>> = inside.split(',').map(|text| text.parse().ok()).collect();
    let Some(numbers) = numbers else {
        return Ok(());
    };
    let passed = |part: &Part| matches!(part, Part::Multiplier(_) | Part::Heteroatom(_));
    let ring = next_except(tree, node, passed).and_then(|ring| group(tree, ring));
    let Some(ring) = ring.filter(|ring| ring.subkind == GroupSubkind::HantzschWidman) else {
        return Ok(());
    };
    let mut atoms = 0;
    let mut times = 1;
    for sibling in tree.siblings_after(node) {
        if group(tree, sibling).is_some() {
            break;
        }
        if matches!(tree.part(sibling), Part::Heteroatom(_)) {
            atoms += times;
            times = 1;
        } else if let Some(count) = count(tree, sibling) {
            times = usize::from(count);
        }
    }
    // The text of such a ring has a letter for each atom, and the ring number twice.
    let size = ring.structure.as_str().len().saturating_sub(2);
    if numbers.len() == atoms && numbers.iter().all(|number| *number <= size) {
        return Err(contradiction(format!(
            "\"{written}\" gives the places of atoms in one ring, not a bond between two rings"
        )));
    }
    Ok(())
}

fn check_group(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let name = text(tree, node);
    let refuse = |before: NodeId, meant: &str| {
        let written = joined(tree, before, node);
        Err(contradiction(format!("\"{written}\" means {meant}")))
    };
    if name == "then"
        && let Some(before) = tree.previous_leaf(node)
        && is_suffix(tree.part(before))
        && tree.node(before).skipped.is_empty()
        && matches!(text(tree, before), "ylidene" | "ylidyne")
    {
        return refuse(before, "ethenyl, not thenyl");
    }
    let is_nonane = name == "non"
        && group(tree, node).is_some_and(|chain| chain.subkind == GroupSubkind::AlkaneStem);
    if is_nonane
        && let Some(before) = tree.previous_sibling(node)
        && matches!(tree.part(before), Part::Heteroatom(_))
        && tree.node(before).skipped.is_empty()
        && matches!(text(tree, before), "inda" | "chroma")
        && !tree
            .next_sibling(node)
            .is_some_and(|after| matches!(tree.part(after), Part::Unsaturation(_)))
    {
        return refuse(before, "a ring with a ketone, not a chain of nine atoms");
    }
    Ok(())
}
