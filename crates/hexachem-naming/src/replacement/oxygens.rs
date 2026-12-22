//! The oxygens of an acid that can be replaced.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::suffixes::parts::{fragment_of, group_at, refused, suffix_at, suffixes_after};
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

/// The oxygens with one neighbour.
#[derive(Debug, Default)]
pub(super) struct Terminal {
    pub(super) single: Vec<AtomId>,
    pub(super) double: Vec<AtomId>,
}

impl Terminal {
    /// `populateTerminalSingleAndDoubleBondedOxygen`
    pub(super) fn among(shop: &Workshop, atoms: &[AtomId]) -> Result<Self, Refusal> {
        let mut found = Self::default();
        for atom in atoms {
            let data = shop.atom(*atom);
            if data.element != Element::OXYGEN || data.bonds().len() != 1 {
                continue;
            }
            match shop.bond_sum(*atom) {
                1 => found.single.push(*atom),
                2 => found.double.push(*atom),
                _ => return Err(refused("an oxygen has more than two bonds")),
            }
        }
        Ok(found)
    }

    pub(super) const fn count(&self) -> usize {
        self.single.len() + self.double.len()
    }
}

/// The acid oxygens of a group: those of its suffixes, else its own, else those of the groups that
/// stand in the place of a suffix.
pub(super) fn acid_oxygens(draft: &Draft, group: NodeId) -> Result<Vec<AtomId>, Refusal> {
    let mut found = acid_oxygens_of_suffixes(draft, group);
    if found.is_empty() {
        found = acid_oxygens_of(&draft.workshop, fragment_of(draft, group)?);
    }
    if found.is_empty() {
        for node in draft.tree.siblings_after(group) {
            if matches!(draft.tree.part(node), Part::ConjunctiveGroup(_)) {
                let fragment = fragment_of(draft, node)?;
                found.extend(acid_oxygens_of(&draft.workshop, fragment));
            }
        }
    }
    Ok(found)
}

/// `findFunctionalOxygenAtomsInApplicableSuffixes`
pub(super) fn acid_oxygens_of_suffixes(draft: &Draft, group: NodeId) -> Vec<AtomId> {
    let fragments = suffixes_after(draft, group).filter_map(|suffix| draft.suffix_fragment(suffix));
    fragments
        .flat_map(|fragment| acid_oxygens_of(&draft.workshop, fragment))
        .collect()
}

/// `findFunctionalOxygenAtomsInGroup`
pub(super) fn acid_oxygens_of(shop: &Workshop, fragment: FragmentId) -> Vec<AtomId> {
    only_oxygens(shop, &shop.fragment(fragment).acid_sites)
}

/// The oxygens of the suffixes that are acids or aldehydes, or else those of the group.
/// `findOxygenAtomsInApplicableSuffixes`, `findOxygenAtomsInGroup`
pub(super) fn oxygens(draft: &Draft, group: NodeId) -> Result<Vec<AtomId>, Refusal> {
    let shop = &draft.workshop;
    let is_acid = group_at(draft, group)?.kind == GroupKind::AcidStem;
    let mut found = Vec::new();
    for suffix in suffixes_after(draft, group) {
        let Some(fragment) = draft.suffix_fragment(suffix) else {
            continue;
        };
        let fragment = shop.fragment(fragment);
        let is_aldehyde = suffix_at(draft, suffix)?.name == SuffixName::Aldehyde;
        if is_acid || is_aldehyde || !fragment.acid_sites.is_empty() {
            found.extend(only_oxygens(shop, fragment.atoms()));
        }
    }
    if found.is_empty() {
        let fragment = shop.fragment(fragment_of(draft, group)?);
        found = only_oxygens(shop, fragment.atoms());
    }
    Ok(found)
}

/// The oxygens between two atoms. `findEthericOxygenAtomsInGroup`
pub(super) fn ether_oxygens(shop: &Workshop, fragment: FragmentId) -> Vec<AtomId> {
    let mut found = only_oxygens(shop, shop.fragment(fragment).atoms());
    found.retain(|atom| {
        let data = shop.atom(*atom);
        data.bonds().len() == 2 && data.charge == 0 && shop.bond_sum(*atom) == 2
    });
    found
}

/// The oxygens at the positions. An oxygen without a label of its own has the position of the
/// nearest numbered atom. `pickOxygensWithAppropriateLocants`
pub(super) fn at_positions(
    shop: &Workshop,
    positions: &[Locant],
    oxygens: &[AtomId],
    budget: &mut Budget,
) -> Result<Vec<AtomId>, Refusal> {
    let only_phosphorus =
        !positions.is_empty() && positions.iter().all(|position| position.as_str() == "P");
    let is_named = |atom| {
        let labels = shop.atom(atom).locants();
        labels.iter().any(|label| positions.contains(label))
    };
    let mut found = Vec::new();
    for oxygen in oxygens {
        budget.spend(1)?;
        let fits = if !shop.atom(*oxygen).locants().is_empty() {
            is_named(*oxygen)
        } else if only_phosphorus {
            let mut neighbours = shop.neighbours(*oxygen);
            neighbours.any(|other| shop.atom(other).element == Element::PHOSPHORUS)
        } else {
            shop.numbered_atom_near(*oxygen, budget)?
                .is_some_and(is_named)
        };
        if fits {
            found.push(*oxygen);
        }
    }
    Ok(found)
}

/// Takes the oxygen with a label out of the list, or else the one beside the atom with this label.
/// `removeOxygenWithAppropriateLocant`
pub(super) fn take_at(
    shop: &Workshop,
    oxygens: &mut Vec<AtomId>,
    locant: &Locant,
) -> Result<AtomId, Refusal> {
    let named = oxygens
        .iter()
        .position(|atom| shop.has_locant(*atom, locant));
    let beside = || oxygens.iter().position(|atom| shop.leads_to(*atom, locant));
    let index = named.or_else(beside);
    let index = index.ok_or_else(|| refused(format!("no acid group is at {locant}")))?;
    Ok(oxygens.remove(index))
}

fn only_oxygens(shop: &Workshop, atoms: &[AtomId]) -> Vec<AtomId> {
    let atoms = atoms.iter().copied();
    atoms
        .filter(|atom| shop.atom(*atom).element == Element::OXYGEN)
        .collect()
}
