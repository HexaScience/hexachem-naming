//! Multiplied suffixes, double bonds, heteroatoms and prefixes: `triol` becomes three `ol`.

use super::parts::{children, positions};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::MultiplierKind;

/// Writes out each multiplier of a substituent or a root, and gives each copy its positions. The
/// multiplier of a group stays. `processMultipliers`
pub(in crate::components) fn write_out(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in children(&draft.tree, unit, |part| {
        matches!(part, Part::Multiplier(_))
    }) {
        budget.spend(1)?;
        let tree = &draft.tree;
        let (&Part::Multiplier(multiplier), Some(feature)) =
            (tree.part(node), tree.next_sibling(node))
        else {
            continue;
        };
        if !can_be_copied(tree.part(feature), multiplier.kind) {
            continue;
        }
        let before = tree.previous_sibling(node);
        let sets = before.and_then(|before| Some((before, sets_of(tree, before)?)));
        let sets = sets.filter(|(_, sets)| sets.len() == usize::from(multiplier.count));

        let tree = &mut draft.tree;
        if multiplier.count > 1 {
            tree.node_mut(feature).multiplied = true;
        }
        let mut parts = vec![feature];
        for _ in 1..multiplier.count {
            let copies = tree.copy(feature, budget)?;
            let last = parts.last().copied().unwrap_or(feature);
            if let Some((_, copy)) = copies.first() {
                tree.put_after(last, *copy)?;
                parts.push(*copy);
            }
        }
        tree.detach(node);
        if let Some((before, sets)) = sets {
            for (part, at) in parts.into_iter().zip(sets) {
                tree.node_mut(part).locants = at;
            }
            tree.detach(before);
        }
    }
    Ok(())
}

fn can_be_copied(part: &Part, kind: MultiplierKind) -> bool {
    matches!(
        part,
        Part::Unsaturation(_) | Part::Suffix(_) | Part::Subtraction(_) | Part::Hydro(_)
    ) || matches!(part, Part::Heteroatom(_)) && kind != MultiplierKind::Group
}

/// The positions for each copy: one for each in `2,3-diol`, two for each in `1,2:3,4-dianhydro`.
fn sets_of(tree: &Tree, node: NodeId) -> Option<Vec<Vec<Locant>>> {
    if let Some(at) = positions(tree, node) {
        return Some(at.iter().map(|locant| vec![locant.clone()]).collect());
    }
    if *tree.part(node) != Part::WrittenLocantSets {
        return None;
    }
    let text = tree.node(node).text.as_ref();
    let sets = text.strip_suffix('-').unwrap_or(text).split(':');
    let read = |set: &str| set.split(',').map(Locant::from_normal).collect();
    Some(sets.map(read).collect())
}
