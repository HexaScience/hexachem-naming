//! Whether a position exists on something that comes later in the name.

use super::parts::is_unit;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::{BracketOrigin, Part};

/// The brackets that a search looks into.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Look {
    /// Those that the rules added. The name does not hide a position in one of its own brackets.
    Implied,
    All,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Found {
    /// Something that could take a substituent, and the position.
    Position,
    /// Something without the position.
    Other,
    Nothing,
}

/// The groups that a search asks for the position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Asked {
    Every,
    /// Not those of one atom, such as `methyl`, which need no position.
    OfSeveralAtoms,
}

/// Whether a group behind `start` has this position, so that `start` may be about it.
/// `checkLocantPresentOnPotentialRoot`
pub(in crate::components) fn is_ahead(
    draft: &Draft,
    start: NodeId,
    locant: &Locant,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    is_ahead_on(draft, start, (locant, Asked::Every), budget)
}

/// The same for a position that `methyl` and the like do not need.
pub(in crate::components) fn is_ahead_on_several(
    draft: &Draft,
    start: NodeId,
    locant: &Locant,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    is_ahead_on(draft, start, (locant, Asked::OfSeveralAtoms), budget)
}

fn is_ahead_on(
    draft: &Draft,
    start: NodeId,
    wanted: (&Locant, Asked),
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let found = match look(draft, start, wanted, Look::Implied, budget)? {
        Found::Nothing => look(draft, start, wanted, Look::All, budget)?,
        found @ (Found::Position | Found::Other) => found,
    };
    Ok(found == Found::Position)
}

fn look(
    draft: &Draft,
    start: NodeId,
    wanted: (&Locant, Asked),
    mode: Look,
    budget: &mut Budget,
) -> Result<Found, Refusal> {
    let tree = &draft.tree;
    let mut found = Found::Nothing;
    let mut waiting: Vec<_> = tree.siblings_after(start).collect();
    while let Some(node) = waiting.pop() {
        budget.spend(1)?;
        let part = tree.part(node);
        if !is_unit(part) {
            continue;
        }
        if let Part::Bracket(origin) = part {
            if mode == Look::Implied && *origin == BracketOrigin::Written {
                continue;
            }
            waiting.extend(tree.children(node));
        } else if has_position(draft, node, wanted)? {
            return Ok(Found::Position);
        }
        found = Found::Other;
    }
    Ok(found)
}

/// Whether the group of a substituent or a root, or what stands for its suffixes, has a position.
fn has_position(
    draft: &Draft,
    unit: NodeId,
    (locant, asked): (&Locant, Asked),
) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let Some(group) = draft.tree.group_in(unit) else {
        return Ok(false);
    };
    let own = draft.fragment_of(group)?;
    if asked == Asked::OfSeveralAtoms && shop.fragment(own).atoms().len() == 1 {
        return Ok(false);
    }
    let has = |fragment| shop.atom_at(fragment, locant).is_some();
    if has(own) || draft.suffixes(group).iter().any(|it| has(*it)) {
        return Ok(true);
    }
    for after in draft.tree.siblings_after(group) {
        if matches!(draft.tree.part(after), Part::ConjunctiveGroup(_))
            && has(draft.fragment_of(after)?)
        {
            return Ok(true);
        }
    }
    Ok(false)
}
