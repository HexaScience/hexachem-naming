//! The fragments of the suffixes, and what a suffix does before it is joined to its group.

use super::parts::{fragment_of, refused, steps_of, suffix_at, suffix_mut, title};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::Labels;
use crate::vocabulary::lookup::Vocabulary;
use crate::vocabulary::suffix_rules::{AddedGroup, SuffixStep};

/// The label of the carbon of `carboxamide` and the like. No name has it, so the atom is never
/// taken for a numbered one.
pub(super) const NO_POSITION: &str = "X";

/// Gives each suffix that adds atoms its fragment, and changes the oxygens of an acid that is
/// itself the group. The fragments become the list of the group. `resolveGroupAddingSuffixes`
pub(crate) fn make_fragments(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &[NodeId],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut made = Vec::new();
    for suffix in suffixes {
        budget.spend(1)?;
        let atom = likely_atom(draft, group, *suffix)?;
        let mut fragment = None;
        for step in steps_of(draft, group, *suffix, vocabulary)? {
            let shop = &mut draft.workshop;
            match step {
                SuffixStep::AddGroup(added) => fragment = Some(draw_group(shop, added, budget)?),
                SuffixStep::PrefixOnRing(prefix) => {
                    if shop.atom(atom).in_ring {
                        let suffix = suffix_mut(draft, *suffix)?;
                        suffix.prefix.get_or_insert_with(|| prefix.clone());
                    }
                }
                SuffixStep::HydroxyToAcidSites
                | SuffixStep::HydroxyToAnions
                | SuffixStep::RemoveOxygen(_)
                    if fragment.is_some() =>
                {
                    let name = title(draft, *suffix);
                    return Err(refused(format!("-{name} would add and change oxygens")));
                }
                SuffixStep::HydroxyToAcidSites => mark_acid_sites(shop, atom),
                SuffixStep::HydroxyToAnions => charge_hydroxy(shop, atom),
                SuffixStep::RemoveOxygen(order) => shop.remove_oxygen(atom, *order)?,
                SuffixStep::OpenEnd { .. }
                | SuffixStep::Charge { .. }
                | SuffixStep::HydroxyToOpenEnds
                | SuffixStep::HydroxyToCations
                | SuffixStep::AcidicElement(_) => {}
            }
        }
        draft.set_suffix_fragment(*suffix, fragment);
        made.extend(fragment);
    }
    *draft.suffixes_mut(group)? = made;
    Ok(())
}

fn draw_group(
    shop: &mut Workshop,
    added: &AddedGroup,
    budget: &mut Budget,
) -> Result<FragmentId, Refusal> {
    let kind = FragmentKind::Suffix;
    let fragment = draw::fragment(shop, kind, &added.structure, &added.labels, budget)?;
    let atom = |rank| {
        let atom = shop.atom_of_rank(fragment, rank);
        atom.ok_or_else(|| refused("the rule of a suffix names an atom that it does not have"))
    };
    let sites: Vec<_> = added
        .acid_sites
        .iter()
        .map(|rank| atom(*rank))
        .collect::<Result<_, _>>()?;
    let ends: Vec<_> = added
        .open_ends
        .iter()
        .map(|rank| atom(*rank))
        .collect::<Result<_, _>>()?;
    let data = shop.fragment_mut(fragment);
    data.acid_sites.extend(sites);
    let ends = ends.into_iter();
    data.open_ends
        .extend(ends.map(|atom| OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named)));
    Ok(fragment)
}

/// The atom that will take the suffix, as far as it is known before the rings are numbered. The
/// atoms of a fused ring have no numbers yet, and any of them will do: all are in a ring.
fn likely_atom(draft: &Draft, group: NodeId, suffix: NodeId) -> Result<AtomId, Refusal> {
    let fragment = fragment_of(draft, group)?;
    let named = match draft.tree.node(suffix).locants.as_slice() {
        [locant] => draft.workshop.atom_at(fragment, locant),
        [] => match draft.sites(suffix) {
            Some(Sites::Fixed(atoms)) => match *atoms.as_slice() {
                [atom] => Some(atom),
                _ => None,
            },
            Some(Sites::Usual(_)) | None => None,
        },
        _ => None,
    };
    let atom = named.or_else(|| draft.workshop.fragment(fragment).first_atom());
    atom.ok_or_else(|| refused("a suffix has a group without atoms before it"))
}

/// Puts what stands between a group and its suffix there, as the sulfur of `-sulfonamide` and the
/// carbon of `-carboxamide`. `processSuffixPrefixes`
pub(crate) fn add_prefixes(
    draft: &mut Draft,
    suffixes: &[NodeId],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in suffixes {
        let Some(text) = suffix_at(draft, *node)?.prefix.clone() else {
            continue;
        };
        let missing = || refused(format!("-{} cannot follow a prefix", title(draft, *node)));
        let fragment = draft.suffix_fragment(*node).ok_or_else(missing)?;
        let written = &draft.tree.node(*node).text;
        let is_anion = written.ends_with("ate") || written.ends_with("at");
        let shop = &mut draft.workshop;
        let place = shop.fragment(fragment).first_atom();
        let kind = FragmentKind::Suffix;
        let prefix = draw::fragment(shop, kind, &text, &Labels::None, budget)?;
        let first = shop.fragment(prefix).first_atom();
        let (Some(place), Some(first)) = (place, first) else {
            return Err(refused("a suffix has no atoms"));
        };
        mark_acid_sites(shop, first);
        if is_anion {
            charge_hydroxy(shop, first);
        }
        shop.add_locant(first, Locant::from_normal(NO_POSITION));
        shop.absorb(prefix, fragment)?;
        // The place for the group moves from the suffix to the prefix.
        for bond in shop.atom(place).bonds().to_vec() {
            let old = *shop.bond(bond);
            shop.remove_bond(bond);
            shop.add_bond(old.other_end(place), first, old.order)?;
        }
        shop.add_bond(first, place, BondOrder::Single)?;
    }
    Ok(())
}

/// Takes the hydroxy groups of an acid away for `-oyl` and `-ylium`. This comes after the infixes,
/// which may have replaced one of them, as in `carbonochloridoyl`.
/// `processRemovalOfHydroxyGroupsRules`
pub(crate) fn take_hydroxy(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &[NodeId],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let fragment = fragment_of(draft, group)?;
    for suffix in suffixes {
        budget.spend(1)?;
        for step in steps_of(draft, group, *suffix, vocabulary)? {
            let makes_ends = match step {
                SuffixStep::HydroxyToOpenEnds => true,
                SuffixStep::HydroxyToCations => false,
                SuffixStep::AddGroup(_)
                | SuffixStep::PrefixOnRing(_)
                | SuffixStep::OpenEnd { .. }
                | SuffixStep::Charge { .. }
                | SuffixStep::HydroxyToAcidSites
                | SuffixStep::HydroxyToAnions
                | SuffixStep::RemoveOxygen(_)
                | SuffixStep::AcidicElement(_) => continue,
            };
            for atom in remove_hydroxy(&mut draft.workshop, fragment) {
                if makes_ends {
                    let end = OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named);
                    draft.workshop.fragment_mut(fragment).open_ends.push(end);
                } else {
                    draft.workshop.atom_mut(atom).add_charge(1, -1);
                }
            }
        }
    }
    Ok(())
}

/// Removes every hydroxy group and gives the atoms that had them, once for each group. The end of
/// a peroxy group stays, as in `carbonoperoxoyl`.
fn remove_hydroxy(shop: &mut Workshop, fragment: FragmentId) -> Vec<AtomId> {
    let mut bare = Vec::new();
    for atom in shop.fragment(fragment).atoms().to_vec() {
        let Some(holder) = shop.neighbours(atom).next() else {
            continue;
        };
        let is_free = shop.open_order(atom) == 0 && is_hydroxy(shop, holder, atom);
        if is_free && shop.atom(holder).element != Element::OXYGEN {
            shop.remove_atom(atom);
            bare.push(holder);
        }
    }
    bare
}

/// Makes an acid site of each hydroxy group at an atom. `addFunctionalAtomsToHydroxyGroups`
fn mark_acid_sites(shop: &mut Workshop, atom: AtomId) {
    for oxygen in hydroxy_at(shop, atom) {
        let fragment = shop.atom(oxygen).fragment();
        shop.fragment_mut(fragment).acid_sites.push(oxygen);
    }
}

/// Takes the hydrogen of each hydroxy group at an atom. `chargeHydroxyGroups`
fn charge_hydroxy(shop: &mut Workshop, atom: AtomId) {
    for oxygen in hydroxy_at(shop, atom) {
        shop.atom_mut(oxygen).add_charge(-1, -1);
    }
}

fn hydroxy_at(shop: &Workshop, atom: AtomId) -> Vec<AtomId> {
    let neighbours = shop.neighbours(atom);
    neighbours
        .filter(|other| is_hydroxy(shop, atom, *other))
        .collect()
}

fn is_hydroxy(shop: &Workshop, holder: AtomId, oxygen: AtomId) -> bool {
    let atom = shop.atom(oxygen);
    let bond = shop.bond_between(holder, oxygen);
    atom.element == Element::OXYGEN
        && atom.charge == 0
        && atom.bonds().len() == 1
        && bond.is_some_and(|bond| shop.bond(bond).order == BondOrder::Single)
}
