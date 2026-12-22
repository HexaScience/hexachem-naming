//! `keto` and `aldehydo` in front of a sugar name its open chain.

use super::look::{
    children_where, contradiction, group, is_group, is_locants, move_to_front, positions,
    previous_except, suffix, text,
};
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

pub(super) fn open_sugar(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let name = text(tree, node).to_owned();
    let is_aldehydo = name == "aldehydo";
    let has_position = tree
        .previous_sibling(node)
        .is_some_and(|before| is_locants(tree.part(before)));
    if has_position && !is_aldehydo {
        // `3-keto` is a ketone.
        return Ok(());
    }
    let Some(holder) = tree.parent(node) else {
        return Ok(());
    };
    let Some(sugar) = sugar_behind(tree, holder) else {
        if is_aldehydo {
            return Err(contradiction(
                "\"aldehydo\" needs the name of a sugar behind it",
            ));
        }
        return Ok(());
    };
    check_open(tree, sugar, &name)?;
    let Some(next) = tree.next_sibling(holder) else {
        return Ok(());
    };
    tree.detach(node);
    let others = children_where(tree, holder, |part| !matches!(part, Part::Hyphen));
    move_to_front(tree, next, &others)?;
    tree.detach(holder);
    let sugar_name = text(tree, sugar).to_owned();
    if let Some(sugar) = tree.node_mut(sugar).part.group_mut()
        && sugar.subkind == GroupSubkind::Ring
    {
        // A few common names stand for the ring in the tables, with the chain beside it.
        let chain = sugar.open_chain.clone().ok_or_else(|| {
            contradiction(format!(
                "\"{sugar_name}\" is a ring, and \"{name}\" asks for a chain"
            ))
        })?;
        sugar.structure = chain;
    }
    Ok(())
}

/// The first sugar behind a substituent. Only the first group of each part counts.
fn sugar_behind(tree: &Tree, holder: NodeId) -> Option<NodeId> {
    let first_group = |next: NodeId| {
        let mut parts = tree.children(next).iter().copied();
        parts.find(|part| is_group(tree.part(*part)))
    };
    let mut groups = tree.siblings_after(holder).filter_map(first_group);
    groups.find(|id| group(tree, *id).is_some_and(|group| group.kind == GroupKind::Carbohydrate))
}

/// Refuses a sugar that the name also describes as a ring.
fn check_open(tree: &Tree, sugar: NodeId, name: &str) -> Result<(), Refusal> {
    let refuse = |what: &str| {
        let sugar = text(tree, sugar);
        Err(contradiction(format!(
            "\"{name}\" asks for the open chain of \"{sugar}\", and the name gives {what}"
        )))
    };
    let Some(holder) = tree.parent(sugar) else {
        return Ok(());
    };
    let mut parts = tree.children(holder).iter().copied();
    if parts
        .clone()
        .any(|part| matches!(tree.part(part), Part::SugarRing(_)))
    {
        return refuse("the size of its ring");
    }
    let is_glycosyl =
        |part: NodeId| suffix(tree, part).is_some_and(|suffix| suffix.name == SuffixName::Yl);
    if parts.any(is_glycosyl) {
        return refuse("a bond at its ring");
    }
    let before = previous_except(tree, sugar, |part| matches!(part, Part::Stereo(_)));
    let faces = before.and_then(|before| positions(tree, before));
    let is_face = |at: &[Locant]| {
        let mut words = at.iter().map(Locant::as_str);
        !at.is_empty() && words.all(|word| matches!(word, "alpha" | "beta"))
    };
    if faces.is_some_and(is_face) {
        return refuse("a side of its ring");
    }
    Ok(())
}
