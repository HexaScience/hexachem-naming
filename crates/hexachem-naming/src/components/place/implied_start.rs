//! The positions and multipliers at the start of an implied bracket: some are about the whole
//! bracket, as the 2 of `2-aminomethyl-1-chlorobenzene`.

use super::pair::{Pair, is_perhalogen};
use super::parts::{is_group, multiplier, positions};
use super::reach::is_ahead;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::{LocantStyle, MultiplierKind};

/// What a list of positions at the start of the bracket is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Meaning {
    /// The whole bracket, with the multiplier behind the positions.
    WholeAndMultiplier,
    /// The whole bracket. The multiplier stays inside.
    Whole,
    Inside,
    /// Not clear enough to add a bracket.
    Unclear,
}

/// The parts that go to the front of the bracket, in this order. `None` when it is not clear that
/// a bracket is meant.
pub(super) fn parts_to_move(
    draft: &mut Draft,
    pair: Pair,
    budget: &mut Budget,
) -> Result<Option<Vec<NodeId>>, Refusal> {
    let tree = &draft.tree;
    let mut moved = Vec::new();
    let mut found = None;
    for child in tree.children(pair.before) {
        if let Some(at) = positions(tree, *child).filter(|_| found.is_none()) {
            found = Some((*child, at.to_vec()));
        } else if matches!(tree.part(*child), Part::Stereo(_)) {
            moved.push(*child);
        } else {
            break;
        }
    }
    let Some((node, at)) = found else {
        moved.extend(multiplier_for_whole(tree, pair));
        return Ok(Some(moved));
    };
    match meaning(draft, pair, node, &at, budget)? {
        Meaning::Unclear => return Ok(None),
        Meaning::Inside => {}
        Meaning::Whole => {
            moved.push(node);
            // `p-dimethylaminobenzene`: `p` stands for 1 and 4, and 4 is the one of the bracket.
            if let (Part::Locants { at, .. }, [_, second]) =
                (&mut draft.tree.node_mut(node).part, at.as_slice())
            {
                *at = vec![second.clone()];
            }
        }
        Meaning::WholeAndMultiplier => {
            moved.push(node);
            moved.extend(draft.tree.next_sibling(node));
        }
    }
    Ok(Some(moved))
}

/// The multiplier of `trispropan-2-ylaminophosphane`, which is tris(propan-2-ylamino)phosphane.
fn multiplier_for_whole(tree: &Tree, pair: Pair) -> Option<NodeId> {
    let first = tree.children(pair.before).first().copied()?;
    multiplier(tree, first)?;
    let is_followed = is_group(tree.part(behind_multipliers(tree, first)?));
    let is_wanted = pair.expected == 1 || is_for_groups(tree, first);
    (is_wanted && is_followed).then_some(first)
}

fn behind_multipliers(tree: &Tree, node: NodeId) -> Option<NodeId> {
    let mut after = tree.siblings_after(node);
    after.find(|id| multiplier(tree, *id).is_none())
}

/// `bis` and not `di`.
fn is_for_groups(tree: &Tree, node: NodeId) -> bool {
    matches!(tree.part(node), Part::Multiplier(it) if it.kind == MultiplierKind::Group)
}

fn meaning(
    draft: &Draft,
    pair: Pair,
    node: NodeId,
    at: &[Locant],
    budget: &mut Budget,
) -> Result<Meaning, Refusal> {
    let tree = &draft.tree;
    let next = tree.next_sibling(node);
    let times = next.filter(|next| multiplier(tree, *next).is_some());
    let fragment = draft.fragment_of(pair.joiner)?;
    let is_single = draft.workshop.fragment(fragment).atoms().len() == 1;
    let mut is_outside = is_perhalogen(tree, pair);
    for locant in at {
        let is_inside = draft.workshop.atom_at(fragment, locant).is_some();
        let names_element = locant.as_str().contains(|it: char| it.is_ascii_uppercase());
        let may_be_outside =
            is_single || !is_inside || names_element || at.len() == 1 && times.is_some();
        if may_be_outside && !is_outside {
            is_outside =
                is_ahead(draft, pair.substituent, locant, budget)? || !(is_single && is_inside);
        }
    }
    if !is_outside {
        return Ok(Meaning::Inside);
    }
    if at.len() < 2 {
        return Ok(Meaning::Whole);
    }
    let behind = times.and_then(|times| behind_multipliers(tree, times));
    let (Some(times), Some(behind)) = (times, behind) else {
        return Ok(Meaning::Inside);
    };
    let is_relative = matches!(
        tree.part(node),
        Part::Locants { style, .. } if *style == LocantStyle::OrthoMetaPara
    );
    // `2,5-bisaminothiobenzene`, `4,4'-dimethoxycarbonyl-2,2'-bioxazole`
    let is_multiplied = is_group(tree.part(behind)) && is_for_groups(tree, times);
    Ok(if is_multiplied || pair.expected == 1 {
        Meaning::WholeAndMultiplier
    } else if is_relative {
        Meaning::Whole
    } else if is_single {
        // `1,3,4-trimethylthiobenzene`
        Meaning::WholeAndMultiplier
    } else {
        Meaning::Unclear
    })
}
