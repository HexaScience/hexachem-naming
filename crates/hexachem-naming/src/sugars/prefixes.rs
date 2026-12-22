//! `gluco`, `erythro` and the like: the configurations of a chain such as `hex`.

use std::collections::BTreeSet;

use super::parts::{contradiction, sugar};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, AtomMark};
use crate::fragment::turns::opposite;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::terms::{Fischer, StereoTerm};

/// The prefixes in front of one chain, in the order of the name.
#[derive(Debug)]
struct Prefixed {
    group: NodeId,
    prefixes: Vec<NodeId>,
}

/// Gives the centres of sugar chains the configurations of their prefixes, and takes the prefixes
/// out of the tree. `prefixes` has every [`StereoTerm::SugarPrefix`] of the name, in its order.
/// `open_centres` are the centres that no term was used for yet. The result lists those that are
/// settled now.
///
/// It needs the finished structure, because a prefix names only the centres that are left: the two
/// of `2-deoxy-D-erythro-pentose` are at 3 and 4.
/// `StereochemistryHandler.processCarbohydrateStereochemistry`
pub(crate) fn apply(
    draft: &mut Draft,
    prefixes: &[NodeId],
    open_centres: &BTreeSet<AtomId>,
    budget: &mut Budget,
) -> Result<BTreeSet<AtomId>, Refusal> {
    let mut chains: Vec<Prefixed> = Vec::new();
    for prefix in prefixes {
        budget.spend(1)?;
        let group = chain_behind(&draft.tree, *prefix)?;
        // The prefixes of one chain follow each other.
        match chains.last_mut().filter(|chain| chain.group == group) {
            Some(chain) => chain.prefixes.push(*prefix),
            None => chains.push(Prefixed {
                group,
                prefixes: vec![*prefix],
            }),
        }
    }
    let mut settled = BTreeSet::new();
    for chain in &chains {
        settled.extend(chain.apply(draft, open_centres, budget)?);
    }
    Ok(settled)
}

fn chain_behind(tree: &Tree, prefix: NodeId) -> Result<NodeId, Refusal> {
    let mut after = tree.siblings_after(prefix);
    let group = after.find(|id| matches!(tree.part(*id), Part::Group(_)));
    let systematic = [
        GroupSubkind::SystematicAldose,
        GroupSubkind::SystematicKetose,
    ];
    let is_chain =
        |id: &NodeId| sugar(tree, *id).is_some_and(|sugar| systematic.contains(&sugar.subkind));
    group.filter(is_chain).ok_or_else(|| {
        let prefix = &tree.node(prefix).text;
        contradiction(format!("no chain such as hex follows {prefix}"))
    })
}

impl Prefixed {
    /// The first prefix is about the centres that are farthest from carbon 1, and the sides inside
    /// a prefix start at the centre that is nearest to it.
    /// `StereochemistryHandler.assignCarbohydratePrefixStereochem`
    fn apply(
        &self,
        draft: &mut Draft,
        open_centres: &BTreeSet<AtomId>,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let mut sides = Vec::new();
        for prefix in self.prefixes.iter().rev() {
            if let Part::Stereo(StereoTerm::SugarPrefix(found)) = draft.tree.part(*prefix) {
                sides.extend_from_slice(found);
            }
        }
        let missing = || contradiction("a sugar has no fragment");
        let fragment = draft.fragment(self.group).ok_or_else(missing)?;
        let shop = &mut draft.workshop;
        let mut centres = Vec::new();
        for atom in shop.fragment(fragment).atoms() {
            budget.spend(1)?;
            let data = shop.atom(*atom);
            if open_centres.contains(atom) && !data.has(AtomMark::Anomeric) {
                let place = data.locants().first();
                let place = place.and_then(Locant::ring_place);
                let missing = || contradiction("a stereocentre of a sugar has no number");
                centres.push((place.ok_or_else(missing)?, *atom));
            }
        }
        centres.sort_by_key(|(place, _)| *place);
        if centres.len() != sides.len() {
            return Err(contradiction(format!(
                "the prefixes of a sugar name {} stereocentres, and it has {}",
                sides.len(),
                centres.len()
            )));
        }
        let centres: Vec<_> = centres.into_iter().map(|(_, atom)| atom).collect();
        for (atom, side) in centres.iter().zip(sides) {
            let atom = shop.atom_mut(*atom);
            let missing = || contradiction("a centre of a sugar chain is not one of its table");
            let centre = atom.configuration.as_mut().ok_or_else(missing)?;
            match side {
                // The chains of the tables have every hydroxy group on the right.
                Fischer::Right => {}
                Fischer::Left => centre.turn = opposite(centre.turn),
                Fischer::Unknown => atom.configuration = None,
            }
        }
        for prefix in &self.prefixes {
            draft.tree.detach(*prefix);
        }
        Ok(centres)
    }
}
