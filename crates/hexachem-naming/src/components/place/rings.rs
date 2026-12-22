//! Labels, valences and checks around the steps that build ring systems.

use super::parts::{children, is_group, refused};
use crate::draft::Draft;
use crate::fragment::atoms::Valence;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;

/// Labels the atoms of a substituent or a root by their elements. The suffixes choose first, and
/// a compound in the place of a suffix counts as one. `assignElementSymbolLocants`
pub(in crate::components) fn label_elements(
    draft: &mut Draft,
    unit: NodeId,
) -> Result<(), Refusal> {
    let groups = children(&draft.tree, unit, is_group);
    let is_joined = |part: &Part| matches!(part, Part::ConjunctiveGroup(_));
    let joined = children(&draft.tree, unit, is_joined);
    let Some((last, others)) = groups.split_last() else {
        return Err(refused("a part of the name has no group"));
    };
    let mut suffixes = draft.suffixes(*last).to_vec();
    for node in joined {
        suffixes.push(draft.fragment_of(node)?);
    }
    let main = draft.fragment_of(*last)?;
    draft.workshop.label_elements(main, &suffixes)?;
    for other in others.iter().rev() {
        let fragment = draft.fragment_of(*other)?;
        draft.workshop.label_elements(fragment, &[])?;
    }
    Ok(())
}

/// Refuses a part with several groups: the rules for rings have not made one ring system of them.
/// `checkRingComponentsWereCombined`
pub(in crate::components) fn expect_one_group(draft: &Draft, unit: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    if let [first, .., last] = children(tree, unit, is_group).as_slice() {
        let (first, last) = (&tree.node(*first).text, &tree.node(*last).text);
        return Err(refused(format!("{first} and {last} do not make one ring")));
    }
    Ok(())
}

/// Gives atoms the valence that a name such as `1lambda4-thiopyran` says. `applyLambdaConvention`
pub(in crate::components) fn set_valences(draft: &mut Draft, unit: NodeId) -> Result<(), Refusal> {
    for node in children(&draft.tree, unit, |part| matches!(part, Part::Lambda(_))) {
        let Part::Lambda(valence) = *draft.tree.part(node) else {
            continue;
        };
        let missing = || refused("a lambda has no group");
        let ring = draft.tree.group_in(unit).ok_or_else(missing)?;
        let fragment = draft.fragment_of(ring)?;
        let shop = &draft.workshop;
        let atoms = shop.fragment(fragment).atoms();
        let atom = match (draft.tree.node(node).locants.first(), atoms) {
            (Some(locant), _) => shop
                .atom_at(fragment, locant)
                .ok_or_else(|| refused(format!("a lambda has no atom at {locant}")))?,
            (None, [only]) => *only,
            (None, _) => return Err(refused("a lambda needs a position")),
        };
        draft.workshop.atom_mut(atom).valence = Valence::Exactly(valence);
        draft.tree.detach(node);
    }
    Ok(())
}
