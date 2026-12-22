//! Suffixes that change the chain of a sugar before its ring is closed.

use super::parts::{atom_at, contradiction, end_oxygen, not_covered, positions};
use super::stems::{Family, Stem};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Place, WorkAtom};
use crate::fragment::fragments::FragmentKind;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

impl Stem {
    /// Makes ketones of hydroxy groups. `-ulose` takes the aldehyde away, and its first ketone is
    /// the new carbonyl group. `-osulose` keeps the aldehyde.
    /// `ComponentProcessor.processUloseSuffix`
    pub(super) fn make_ketones(
        &mut self,
        draft: &mut Draft,
        suffix: NodeId,
        name: SuffixName,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let ketones = take_ketone_positions(&mut draft.tree, self.group, suffix)?;
        let shop = &mut draft.workshop;
        let atoms: Result<Vec<_>, _> = ketones
            .iter()
            .map(|locant| atom_at(shop, self.fragment, locant))
            .collect();
        let atoms = atoms?;
        if name == SuffixName::Ulose {
            let missing = || contradiction("a sugar has no aldehyde that could become a ketone");
            let double = end_oxygen(shop, self.carbonyl, BondOrder::Double);
            let (bond, _) = double.ok_or_else(missing)?;
            shop.bond_mut(bond).order = BondOrder::Single;
            self.carbonyl = *atoms.first().ok_or_else(missing)?;
            self.family = Family::Ketose;
        }
        for (atom, locant) in atoms.into_iter().zip(&ketones) {
            budget.spend(1)?;
            let missing = || contradiction(format!("the sugar has no hydroxy group at {locant}"));
            let single = end_oxygen(shop, atom, BondOrder::Single);
            let (bond, _) = single.ok_or_else(missing)?;
            shop.bond_mut(bond).order = BondOrder::Double;
            shop.atom_mut(atom).configuration = None;
        }
        if name == SuffixName::Ulose {
            self.become_ketose(draft);
        }
        Ok(())
    }

    /// Later rules ask the group and its fragment for the kind of the chain.
    fn become_ketose(&self, draft: &mut Draft) {
        let Some(group) = draft.tree.node_mut(self.group).part.group_mut() else {
            return;
        };
        if group.subkind == GroupSubkind::SystematicAldose {
            group.subkind = GroupSubkind::SystematicKetose;
            let kind = FragmentKind::Group(group.kind, group.subkind);
            draft.workshop.fragment_mut(self.fragment).kind = kind;
        }
    }

    /// Makes the last carbon an aldehyde for a dialdose, and both ends acids or their salts for an
    /// aldaric acid. `ComponentProcessor.processAldoseDiSuffix`
    pub(super) fn change_both_ends(
        &self,
        draft: &mut Draft,
        name: SuffixName,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let shop = &mut draft.workshop;
        let end = Locant::from_normal(&shop.chain_length(self.fragment).to_string());
        let end = atom_at(shop, self.fragment, &end)?;
        if end == self.carbonyl {
            return Err(contradiction("the chain of the sugar has one end only"));
        }
        remove_hydroxy(shop, end)?;
        add_oxygen(shop, end, BondOrder::Double, budget)?;
        if name == SuffixName::Dialdose {
            return Ok(());
        }
        for carbon in [end, self.carbonyl] {
            let oxygen = add_oxygen(shop, carbon, BondOrder::Single, budget)?;
            if name == SuffixName::Arate {
                shop.atom_mut(oxygen).add_charge(-1, -1);
            }
            let fragment = shop.fragment_mut(self.fragment);
            fragment.acid_sites.push(oxygen);
        }
        Ok(())
    }
}

/// Reads the positions of the ketones, and takes them and their multiplier out of the tree.
///
/// They stand before the suffix, or before the group as in `3-hexulose`. Without a position the
/// ketone is at 2. OPSIN then puts two ketones at 2 and 3, for which there is no rule.
fn take_ketone_positions(
    tree: &mut Tree,
    group: NodeId,
    suffix: NodeId,
) -> Result<Vec<Locant>, Refusal> {
    let has_positions = |id: &NodeId| positions(tree, *id).is_some();
    let before = tree.previous_sibling(suffix);
    let multiplier = before.and_then(|id| {
        if let Part::Multiplier(multiplier) = tree.part(id) {
            Some((id, usize::from(multiplier.count)))
        } else {
            None
        }
    });
    let (node, count) = if let Some((id, count)) = multiplier {
        (tree.previous_sibling(id).filter(has_positions), count)
    } else {
        let near = before.filter(has_positions);
        let first = || tree.previous_sibling(group).filter(has_positions);
        (near.or_else(first), 1)
    };
    let at = match node.and_then(|id| positions(tree, id)) {
        Some(at) => at.to_vec(),
        None if count == 1 => vec![Locant::from_normal("2")],
        None => {
            let reason = "a sugar with several ketones and without their positions";
            return Err(not_covered(reason));
        }
    };
    if at.len() != count {
        let found = at.len();
        let reason = format!("there are {found} positions for {count} ketones of a sugar");
        return Err(contradiction(reason));
    }
    for id in [node, multiplier.map(|(id, _)| id)].into_iter().flatten() {
        tree.detach(id);
    }
    Ok(at)
}

/// Takes the hydroxy group of an atom away. `FragmentTools.removeTerminalOxygen`
fn remove_hydroxy(shop: &mut Workshop, atom: AtomId) -> Result<(), Refusal> {
    let missing = || contradiction("the chain of the sugar does not end with a hydroxy group");
    let (_, oxygen) = end_oxygen(shop, atom, BondOrder::Single).ok_or_else(missing)?;
    if let Some(configuration) = &mut shop.atom_mut(atom).configuration {
        let mut places = configuration.neighbours.iter_mut();
        if let Some(place) = places.find(|place| **place == Place::Atom(oxygen)) {
            *place = Place::DeoxyHydrogen;
        }
    }
    shop.remove_atom(oxygen);
    Ok(())
}

fn add_oxygen(
    shop: &mut Workshop,
    carbon: AtomId,
    order: BondOrder,
    budget: &mut Budget,
) -> Result<AtomId, Refusal> {
    if !shop.has_room_for(carbon, order) {
        return Err(contradiction(
            "the end of a sugar has no room for its oxygen",
        ));
    }
    let fragment = shop.atom(carbon).fragment();
    let oxygen = shop.add_atom(fragment, WorkAtom::new(Element::OXYGEN), budget)?;
    shop.add_bond(oxygen, carbon, order)?;
    Ok(oxygen)
}
