//! `(1->4)` between two sugars or nucleosides.

use super::parts::{atom_at, contradiction, sugar};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::{BracketOrigin, Part};

/// The two positions of a linkage.
#[derive(Debug, PartialEq, Eq)]
struct Linkage {
    node: NodeId,
    from: Locant,
    to: Locant,
}

/// Turns each linkage into the position of the part before it, such as `O4`. With other parts
/// before that one in the same scope, all go into a new bracket, which is added to `brackets`.
///
/// Both lists hold the parts of one word in the order of the name.
/// `ComponentProcessor.processBiochemicalLinkageDescriptors`
pub(crate) fn apply(
    draft: &mut Draft,
    substituents: &[NodeId],
    brackets: &mut Vec<NodeId>,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for substituent in substituents {
        budget.spend(1)?;
        if let Some(linkage) = linkage_in(&draft.tree, *substituent)? {
            check_start(draft, *substituent, &linkage)?;
            let end = Locant::from_normal(&format!("O{}", linkage.to));
            let linked = linked_part(&mut draft.tree, *substituent, budget)?;
            if let Linked::New(bracket) = linked {
                brackets.push(bracket);
                // A position of the substituent itself would be lost inside the bracket.
                expect_no_position(&draft.tree, *substituent)?;
            }
            let (Linked::New(part) | Linked::There(part)) = linked;
            give_position(&mut draft.tree, part, end)?;
            draft.tree.detach(linkage.node);
        }
    }
    for bracket in brackets.iter() {
        budget.spend(1)?;
        if let Some(linkage) = linkage_in(&draft.tree, *bracket)? {
            let before = draft.tree.previous_sibling(linkage.node);
            let is_substituent = |id: &NodeId| matches!(draft.tree.part(*id), Part::Substituent);
            let missing = || contradiction("a linkage such as (1->4) needs a sugar before it");
            let substituent = before.filter(is_substituent).ok_or_else(missing)?;
            check_start(draft, substituent, &linkage)?;
            let end = Locant::from_normal(&format!("O{}", linkage.to));
            give_position(&mut draft.tree, *bracket, end)?;
            draft.tree.detach(linkage.node);
        }
    }
    Ok(())
}

/// The linkage that stands directly in a part.
fn linkage_in(tree: &Tree, part: NodeId) -> Result<Option<Linkage>, Refusal> {
    let children = tree.children(part).iter().copied();
    let mut linkages = children.filter(|id| matches!(tree.part(*id), Part::WrittenLinkage));
    let Some(node) = linkages.next() else {
        return Ok(None);
    };
    if linkages.next().is_some() {
        return Err(contradiction("a sugar has two linkages such as (1->4)"));
    }
    let text = tree.node(node).text.as_ref();
    let wrong = || contradiction(format!("{text} is no linkage of two positions"));
    let inside = text
        .get(1..text.len().saturating_sub(1))
        .ok_or_else(wrong)?;
    let (from, to) = inside.split_once('-').ok_or_else(wrong)?;
    let to = to.strip_prefix('>').unwrap_or(to);
    let [from, to] = [from, to].map(Locant::from_normal);
    if !from.is_numeric() || !to.is_numeric() {
        return Err(wrong());
    }
    Ok(Some(Linkage { node, from, to }))
}

/// The part that gets the position of a linkage.
#[derive(Debug, Clone, Copy)]
enum Linked {
    There(NodeId),
    /// A bracket that was made for it.
    New(NodeId),
}

/// Finds the part that a linkage binds: a new bracket around the substituent and all before it, the
/// bracket that ends with the substituent, or the substituent itself.
fn linked_part(
    tree: &mut Tree,
    substituent: NodeId,
    budget: &mut Budget,
) -> Result<Linked, Refusal> {
    let next = tree.next_sibling(substituent).map(|id| tree.part(id));
    let is_followed =
        next.is_some_and(|part| matches!(part, Part::Substituent | Part::Bracket(_) | Part::Root));
    let parent = tree.parent(substituent);
    let bracket = parent.filter(|id| matches!(tree.part(*id), Part::Bracket(_)));
    if !is_followed {
        return Ok(Linked::There(bracket.unwrap_or(substituent)));
    }
    let before = tree.siblings_before(substituent);
    let before =
        before.take_while(|id| matches!(tree.part(*id), Part::Substituent | Part::Bracket(_)));
    let mut inside: Vec<_> = before.collect();
    let Some(first) = inside.last().copied() else {
        return Ok(Linked::There(substituent));
    };
    inside.reverse();
    inside.push(substituent);
    // OPSIN does not mark this bracket as an implied one, so its rules take it for a written one.
    let new = tree.add(Node::added(Part::Bracket(BracketOrigin::Written)));
    tree.put_before(first, new)?;
    for part in inside {
        budget.spend(1)?;
        tree.append(new, part)?;
    }
    Ok(Linked::New(new))
}

fn give_position(tree: &mut Tree, part: NodeId, position: Locant) -> Result<(), Refusal> {
    expect_no_position(tree, part)?;
    tree.node_mut(part).locants = vec![position];
    Ok(())
}

fn expect_no_position(tree: &Tree, part: NodeId) -> Result<(), Refusal> {
    if let Some(locant) = tree.node(part).locants.first() {
        let reason = format!("a part has the position {locant} and a linkage such as (1->4)");
        return Err(contradiction(reason));
    }
    Ok(())
}

/// Checks that a sugar binds with its anomeric carbon. A nucleotide such as `uridylyl` gets the bond
/// between its phosphorus and the named hydroxy group.
/// `ComponentProcessor.checkAndApplyFirstLocantOfBiochemicalLinkage`
fn check_start(draft: &mut Draft, substituent: NodeId, linkage: &Linkage) -> Result<(), Refusal> {
    let from = &linkage.from;
    let mut children = draft.tree.children(substituent).iter().copied();
    let group = children.find(|id| matches!(draft.tree.part(*id), Part::Group(_)));
    let missing = || contradiction("a linkage such as (1->4) has no group before it");
    let group = group.ok_or_else(missing)?;
    let fragment = draft.fragment(group).ok_or_else(missing)?;
    if draft.tree.next_group(group).is_none() {
        let reason = "a linkage such as (1->4) needs a second sugar or nucleoside behind it";
        return Err(contradiction(reason));
    }
    let shop = &mut draft.workshop;
    let ends = &shop.fragment(fragment).open_ends;
    if sugar(&draft.tree, group).is_some() {
        let atom = atom_at(shop, fragment, from)?;
        if ends.iter().any(|end| end.atom == atom) {
            return Ok(());
        }
        let reason = format!("the linkage starts at {from}, which is not the anomeric carbon");
        return Err(contradiction(reason));
    }
    let oxygen = atom_at(shop, fragment, &Locant::from_normal(&format!("O{from}")))?;
    let [end] = ends.as_slice() else {
        return Err(contradiction(
            "a linkage starts at a group without one open end",
        ));
    };
    if shop.atom(oxygen).bonds().len() != 1 {
        let reason = format!("the linkage starts at {from}, which has no hydroxy group");
        return Err(contradiction(reason));
    }
    let end = end.atom;
    shop.add_bond(oxygen, end, BondOrder::Single)?;
    Ok(())
}
