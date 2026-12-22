//! Alpha and beta: the configuration of the carbon that a ring has made of the carbonyl group.

use super::parts::{contradiction, not_covered, positions, sugar};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, AtomMark, Configuration, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::turns::{opposite, turn_in_order};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::terms::{Fischer, StereoTerm};

/// What a name says about the anomeric carbon.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Anomer {
    Alpha,
    Beta,
    /// `alpha,beta`: both, or it is not known which.
    Unspecified,
}

/// The term in front of a sugar. Only configurations may stand between the two.
pub(super) fn term(tree: &Tree, group: NodeId) -> Option<(NodeId, Anomer)> {
    let mut before = tree.siblings_before(group);
    let node = before.find(|id| !matches!(tree.part(*id), Part::Stereo(_)))?;
    let names = positions(tree, node)?.iter().map(Locant::as_str);
    let anomer = match names.collect::<Vec<_>>()[..] {
        ["alpha"] => Anomer::Alpha,
        ["beta"] => Anomer::Beta,
        ["alpha", "beta"] | ["beta", "alpha"] => Anomer::Unspecified,
        _ => return None,
    };
    Some((node, anomer))
}

/// Marks the anomeric carbon, and gives it the configuration of the term in front of the sugar.
///
/// The hydroxy group is alpha when it stands on the same side of the Fischer projection as the
/// oxygen of the reference atom, which is the centre with the highest number. The carbon belongs
/// to the same mirror group as that atom.
/// `ComponentProcessor.applyAlphaBetaStereoToCyclisedCarbohydrate`
pub(super) fn apply(
    draft: &mut Draft,
    group: NodeId,
    fragment: FragmentId,
    carbon: AtomId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    draft.workshop.find_ring_atoms(fragment, budget)?;
    if let Some((node, anomer)) = term(&draft.tree, group) {
        let shop = &draft.workshop;
        let configuration = match anomer {
            Anomer::Unspecified => None,
            Anomer::Alpha => Some(alpha(shop, fragment, carbon)?),
            Anomer::Beta => {
                let alpha = alpha(shop, fragment, carbon)?;
                let turn = opposite(alpha.turn);
                Some(Configuration { turn, ..alpha })
            }
        };
        if let Some(mut configuration) = configuration {
            if is_mirrored_later(&draft.tree, group, node)? {
                configuration.turn = opposite(configuration.turn);
            }
            draft.workshop.atom_mut(carbon).configuration = Some(configuration);
        }
        draft.tree.detach(node);
    }
    let carbon = draft.workshop.atom_mut(carbon);
    if !carbon.has(AtomMark::Anomeric) {
        carbon.marks.push(AtomMark::Anomeric);
    }
    Ok(())
}

/// Whether the reference atom still has to become the L form. A chain such as `hex` has the
/// configurations of its prefixes only at the end, when it is known which centres are left, and
/// until then it is written with every hydroxy group on the right.
///
/// The prefix with the reference atom is the one behind the term, as in
/// `L-glycero-alpha-D-manno-heptopyranose`. With several prefixes of both series behind the term it
/// is not clear which one is meant, so that is refused. OPSIN takes the first.
fn is_mirrored_later(tree: &Tree, group: NodeId, term: NodeId) -> Result<bool, Refusal> {
    let systematic = [
        GroupSubkind::SystematicAldose,
        GroupSubkind::SystematicKetose,
    ];
    if !sugar(tree, group).is_some_and(|sugar| systematic.contains(&sugar.subkind)) {
        return Ok(false);
    }
    let between = tree.siblings_after(term).take_while(|id| *id != group);
    let last_sides = between.filter_map(|id| {
        if let Part::Stereo(StereoTerm::SugarPrefix(sides)) = tree.part(id) {
            sides.last().copied()
        } else {
            None
        }
    });
    let mut last_sides: Vec<_> = last_sides.collect();
    last_sides.dedup();
    match last_sides[..] {
        [Fischer::Right] => Ok(false),
        [Fischer::Left] => Ok(true),
        _ => Err(not_covered(format!(
            "alpha or beta before {} needs one D or L sugar to be compared with",
            tree.node(group).text
        ))),
    }
}

/// The configuration of the alpha form.
/// `ComponentProcessor.applyAnomerStereochemistryIfPresent`
fn alpha(shop: &Workshop, fragment: FragmentId, carbon: AtomId) -> Result<Configuration, Refusal> {
    let unclear = || not_covered("alpha or beta of a sugar without a usual reference atom");
    let reference = reference_atom(shop, fragment).ok_or_else(unclear)?;
    let order = around_reference(shop, reference).ok_or_else(unclear)?;
    let known = shop.atom(reference).configuration;
    let known = known.ok_or_else(unclear)?;
    let turn = turn_in_order(&known, order).ok_or_else(unclear)?;
    let wrong = || contradiction("alpha or beta stands before a sugar without an anomeric carbon");
    Ok(Configuration {
        neighbours: around_anomer(shop, carbon).ok_or_else(wrong)?,
        turn,
        group: known.group,
    })
}

/// The centre with the highest number. `ComponentProcessor.getAnomericReferenceAtom`
fn reference_atom(shop: &Workshop, fragment: FragmentId) -> Option<AtomId> {
    let atoms = shop.fragment(fragment).atoms().iter().copied();
    let centres = atoms.filter(|atom| shop.atom(*atom).configuration.is_some());
    let numbered = centres.filter_map(|atom| Some((number(shop, atom)?, atom)));
    numbered
        .max_by_key(|(number, _)| *number)
        .map(|(_, atom)| atom)
}

/// The first label of an atom, when it is a plain number.
pub(super) fn number(shop: &Workshop, atom: AtomId) -> Option<u32> {
    shop.atom(atom).locants().first()?.as_str().parse().ok()
}

/// The oxygen, the carbon with the next lower number, the other carbon and the hydrogen.
/// `ComponentProcessor.getDeterministicAtomRefs4ForReferenceAtom`
fn around_reference(shop: &Workshop, atom: AtomId) -> Option<[Place; 4]> {
    let lower = number(shop, atom)?.checked_sub(1)?;
    let mut places = [None, None, None, Some(Place::Hydrogen)];
    for neighbour in shop.neighbours(atom) {
        let element = shop.atom(neighbour).element;
        let slot = if element == Element::OXYGEN {
            0
        } else if element != Element::CARBON {
            return None;
        } else if number(shop, neighbour) == Some(lower) {
            1
        } else {
            2
        };
        put(&mut places, slot, Place::Atom(neighbour))?;
    }
    all_places(places)
}

/// The next carbon of the ring, the hydroxy group, the oxygen of the ring, and the hydrogen or the
/// carbon outside of the ring.
///
/// In a glycosyl group the open end stands where the hydroxy group was. OPSIN knows this only for
/// a carbon with two neighbours, so it cannot read `alpha-neuraminyl`.
/// `ComponentProcessor.getDeterministicAtomRefs4ForAnomericAtom`
fn around_anomer(shop: &Workshop, atom: AtomId) -> Option<[Place; 4]> {
    let mut places = [None; 4];
    for neighbour in shop.neighbours(atom) {
        let data = shop.atom(neighbour);
        let slot = if data.element == Element::CARBON {
            if data.in_ring { 0 } else { 3 }
        } else if data.element == Element::OXYGEN {
            match shop.bond_sum(neighbour) {
                1 => 1,
                2 => 2,
                _ => return None,
            }
        } else {
            return None;
        };
        put(&mut places, slot, Place::Atom(neighbour))?;
    }
    if shop.open_order(atom) == 1 {
        put(&mut places, 1, Place::DeoxyHydrogen)?;
    }
    let [ring, hydroxy, oxygen, last] = places;
    all_places([ring, hydroxy, oxygen, last.or(Some(Place::Hydrogen))])
}

/// Fills a place. `None` when something stands there already.
fn put(places: &mut [Option<Place>; 4], slot: usize, new: Place) -> Option<()> {
    let place = places.get_mut(slot)?;
    place.replace(new).is_none().then_some(())
}

fn all_places([first, second, third, last]: [Option<Place>; 4]) -> Option<[Place; 4]> {
    Some([first?, second?, third?, last?])
}
