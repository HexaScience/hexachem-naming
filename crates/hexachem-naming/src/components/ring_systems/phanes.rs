//! Cyclophanes such as `1,4(1,4)-dibenzenacyclohexaphane`: which rings stand where in the
//! skeleton.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::components::place::parts::{children, group, is_group, multiplier, refused};
use crate::draft::Draft;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::rings::phanes::{Amplificant, amplify, read_sites};
use crate::tree::arena::{InnerPositions, NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;

/// Puts the rings in front of `phan` into its skeleton. `clean` has drawn the skeleton from its
/// multiplier, with `cyclo`, `bicyclo` or `spiro` in front of it.
/// `PhaneAmplifier.processPhaneAmplification`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let is_skeleton = |id: &NodeId| {
        let group = group(tree, *id);
        group.is_some_and(|group| group.subkind == GroupSubkind::Phane)
    };
    let groups = children(tree, unit, is_group);
    let first = children(tree, unit, |part| *part == Part::WrittenPhaneLocants);
    let (skeleton, first) = match (groups.iter().copied().find(is_skeleton), first.first()) {
        (None, None) => return Ok(()),
        (Some(skeleton), Some(first)) => (skeleton, *first),
        (Some(_), None) => return Err(refused("a phane has no rings")),
        (None, Some(_)) => return Err(refused("rings with places have no phane")),
    };
    let mut used = vec![first];
    let behind = tree.siblings_after(first);
    used.extend(behind.take_while(|part| *part != skeleton));
    let rings = read_rings(draft, &used, budget)?;
    let skeleton = draft.fragment_of(skeleton)?;
    let unclear = amplify(&mut draft.workshop, skeleton, &rings, budget)?;
    for part in used {
        draft.tree.detach(part);
    }
    doubt_unclear(draft, unit, &unclear, budget)
}

/// Reads rows of places, a number, and a ring that may stand in brackets.
///
/// OPSIN passes over every other part, and a double bond of `cyclohexena` then goes into the
/// skeleton. Here such a part is refused.
fn read_rings(
    draft: &Draft,
    parts: &[NodeId],
    budget: &mut Budget,
) -> Result<Vec<Amplificant>, Refusal> {
    let tree = &draft.tree;
    let mut rings = Vec::new();
    let mut sites = None;
    let mut count = None;
    for node in parts {
        budget.spend(1)?;
        let part = tree.part(*node);
        let text = &tree.node(*node).text;
        if *part == Part::WrittenPhaneLocants {
            if sites.replace(read_sites(text)?).is_some() {
                return Err(refused(format!("no ring stands in front of {text}")));
            }
        } else if let (Some(times), true) = (multiplier(tree, *node), sites.is_some()) {
            if count.replace(usize::from(times)).is_some() {
                return Err(refused(format!(
                    "two numbers stand before a ring at {text}"
                )));
            }
        } else if is_group(part) {
            let missing = || refused(format!("the phane has no place for {text}"));
            rings.push(Amplificant {
                ring: draft.fragment_of(*node)?,
                sites: sites.take().ok_or_else(missing)?,
                count: count.take().unwrap_or(1),
            });
        } else if !is_silent(part) {
            return Err(Refusal::NotCovered(format!(
                "\"{text}\" at a ring inside of a phane"
            )));
        }
    }
    if sites.is_some() {
        return Err(refused("the last places of a phane have no ring"));
    }
    Ok(rings)
}

/// Brackets around a ring, and the `an` of `cyclohexana`, which adds no double bond.
fn is_silent(part: &Part) -> bool {
    matches!(
        part,
        Part::StructuralOpenBracket
            | Part::StructuralCloseBracket
            | Part::Hyphen
            | Part::Unsaturation(BondOrder::Single)
    )
}

/// `12` can be an atom of the skeleton, or the atom 2 of the ring at 1. A name that writes one
/// superscript writes them all, so its `12` is in the skeleton.
/// `PhaneAmplifier.warnIfAmbiguousLocantsAreUsed`
fn doubt_unclear(
    draft: &mut Draft,
    unit: NodeId,
    unclear: &[Locant],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    if unclear.is_empty() {
        return Ok(());
    }
    let tree = &draft.tree;
    let scope = tree.word_group_of(unit).unwrap_or(unit);
    let mut numbers = BTreeSet::new();
    for node in tree.descendants(scope) {
        for locant in written(tree, node) {
            budget.spend(1)?;
            if locant.as_str().contains('^') {
                return Ok(());
            }
            let parts = locant.as_str().split(|sign: char| !sign.is_ascii_digit());
            numbers.extend(parts.map(str::to_owned));
        }
    }
    for locant in unclear {
        if numbers.contains(locant.as_str()) {
            draft.doubt(format!(
                "the position {locant}, in the large ring of a phane or in a ring inside of it"
            ));
        }
    }
    Ok(())
}

/// All positions that a part has, given to it or still on their own.
fn written(tree: &Tree, node: NodeId) -> impl Iterator<Item = &Locant> {
    let data = tree.node(node);
    let own = if let Part::Locants { at, .. } | Part::MultiplicativeLocants(at) = &data.part {
        at.as_slice()
    } else {
        &[]
    };
    let inner = if let InnerPositions::Given(at) = &data.inner {
        at.as_slice()
    } else {
        &[]
    };
    data.locants.iter().chain(own).chain(inner)
}
