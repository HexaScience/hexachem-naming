//! Rings of carbon whose name counts them: `[10]annulen`, `pentacen`, `hexahelicen`.

use super::look::{children_where, contradiction, count, joined, pay, text};
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::rings::hydrocarbons::{Annulene, annulene, hydrocarbon_rings};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Labels, Notation};
use crate::tree::part::Part;

/// `ComponentGenerator.processHydroCarbonRings`
pub(super) fn build_hydrocarbons(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::Annulen)) {
        let name = text(tree, node).to_owned();
        let structure = read_annulene(&name, budget)?;
        put_ring(tree, node, (&name, structure), Labels::Numeric)?;
    }
    for node in children_where(tree, holder, |part| {
        matches!(part, Part::HydrocarbonRings(_))
    }) {
        let Part::HydrocarbonRings(family) = tree.part(node) else {
            continue;
        };
        let family = *family;
        let multiplier = tree.previous_sibling(node);
        let counted = multiplier.and_then(|before| Some((before, count(tree, before)?)));
        let Some((multiplier, count)) = counted else {
            let name = text(tree, node);
            return Err(contradiction(format!("\"{name}\" needs a number of rings")));
        };
        let name = joined(tree, multiplier, node);
        let count = usize::from(count);
        // The largest unit, of a polynaphthylene, has fourteen letters.
        pay(budget, count.saturating_mul(14))?;
        let structure = hydrocarbon_rings(family, count)?;
        put_ring(tree, node, (&name, structure), Labels::FusedRing)?;
        tree.detach(multiplier);
    }
    Ok(())
}

fn put_ring(
    tree: &mut Tree,
    node: NodeId,
    (name, structure): (&str, Notation),
    labels: Labels,
) -> Result<(), Refusal> {
    let mut ring = Group::new(GroupKind::Ring, GroupSubkind::Ring, structure);
    ring.labels = labels;
    let ring = tree.add(Node::new(Part::Group(Box::new(ring)), name));
    tree.replace(node, ring)
}

/// `[10]annulen` is a ring of ten atoms with alternating bonds, `[10]annulyn` has a triple bond.
fn read_annulene(name: &str, budget: &mut Budget) -> Result<Notation, Refusal> {
    let read = || {
        let inside = name.strip_prefix(['[', '(', '{'])?;
        let (size, word) = inside.split_once([']', ')', '}'])?;
        Some((size.parse::<usize>().ok()?, word))
    };
    let (size, word) = read().ok_or_else(|| Refusal::Unknown {
        rest: name.to_owned(),
    })?;
    // Before the text is written: the name may ask for any number.
    pay(budget, size)?;
    let kind = if word.eq_ignore_ascii_case("annulyn") {
        Annulene::Yne
    } else {
        Annulene::Ene
    };
    annulene(size, kind)
}
