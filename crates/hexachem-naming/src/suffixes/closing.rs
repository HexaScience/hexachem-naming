//! Suffixes that close a ring, such as `-lactone` and `-dicarboximide`.

use super::parts::{refused, title};
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::{AtomId, WorkElement};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;

/// Joins both ends of a suffix to the group. The first place stays in the suffix, as for every
/// other suffix, and is removed with it. `SuffixApplier.processCycleFormingSuffix`
pub(super) fn close_ring(
    draft: &mut Draft,
    group: FragmentId,
    suffix: NodeId,
    added: FragmentId,
) -> Result<(), Refusal> {
    let shop = &draft.workshop;
    let atoms = shop.fragment(added).atoms().iter().copied();
    let places: Vec<_> = atoms
        .filter(|atom| shop.atom(*atom).element == WorkElement::Any)
        .collect();
    let [first_place, last_place] = *places.as_slice() else {
        return Err(refused("a suffix that closes a ring needs two ends"));
    };
    let [first, last] = ends(draft, group, suffix)?;
    if first == last {
        let name = title(draft, suffix);
        return Err(refused(format!("-{name} would bind twice to one atom")));
    }
    let shop = &mut draft.workshop;
    let is_sugar = matches!(
        shop.fragment(group).kind,
        FragmentKind::Group(GroupKind::Carbohydrate, _)
    );
    let last = if is_sugar {
        free_sugar(shop, first, last)?;
        last
    } else {
        without_own_oxygen(shop, last, last_place)
    };
    move_bonds(shop, first_place, first)?;
    move_bonds(shop, last_place, last)?;
    shop.remove_atom(last_place);
    Ok(())
}

/// The two atoms of the group that the ring goes through.
fn ends(draft: &Draft, group: FragmentId, suffix: NodeId) -> Result<[AtomId; 2], Refusal> {
    let shop = &draft.workshop;
    let at = |locant: &Locant| {
        let missing = || refused(format!("the group has no position {locant}"));
        shop.atom_at(group, locant).ok_or_else(missing)
    };
    let one = Locant::from_normal("1");
    match draft.tree.node(suffix).locants.as_slice() {
        [first, last] => return Ok([at(first)?, at(last)?]),
        [last] => return Ok([at(&one)?, at(last)?]),
        [] => {}
        more => {
            let count = more.len();
            let name = title(draft, suffix);
            return Err(refused(format!("-{name} has {count} positions, not two")));
        }
    }
    if let Some(Sites::Fixed(atoms)) = draft.sites(suffix) {
        return match *atoms.as_slice() {
            [first, last] => Ok([first, last]),
            _ => Err(refused("a suffix that closes a ring needs two atoms")),
        };
    }
    let length = shop.chain_length(group);
    if length > 1 && length == shop.fragment(group).atoms().len() {
        return Ok([at(&one)?, at(&Locant::from_normal(&length.to_string()))?]);
    }
    if let ([oxygen], Some(first)) = (
        shop.hydroxy_groups(group).as_slice(),
        shop.atom_at(group, &one),
    ) {
        return Ok([first, *oxygen]);
    }
    let name = title(draft, suffix);
    Err(refused(format!("-{name} needs two positions")))
}

/// Makes room on a sugar acid: the first atom loses its two oxygens, the last one its hydroxy
/// group. The configuration of the last one stays.
fn free_sugar(shop: &mut Workshop, first: AtomId, last: AtomId) -> Result<(), Refusal> {
    shop.remove_oxygen(first, BondOrder::Double)?;
    shop.remove_oxygen(first, BondOrder::Single)?;
    let hydroxy = shop.single_ends(&shop.neighbours(last).collect::<Vec<_>>(), Element::OXYGEN);
    let [oxygen] = *hydroxy.as_slice() else {
        return Err(refused(
            "the lactone of a sugar needs one hydroxy group at its second position",
        ));
    };
    shop.remove_end(oxygen);
    Ok(())
}

/// The atom that the end of the suffix binds to. When the suffix brings the oxygen of a hydroxy
/// group itself, that group goes, as the rule 472.1 of 1979 says.
fn without_own_oxygen(shop: &mut Workshop, last: AtomId, place: AtomId) -> AtomId {
    let single = |shop: &Workshop, atom| {
        let mut neighbours = shop.neighbours(atom);
        let first = neighbours.next();
        first.filter(|_| neighbours.next().is_none())
    };
    if shop.atom(last).element != Element::OXYGEN {
        return last;
    }
    let brings_oxygen =
        single(shop, place).is_some_and(|atom| shop.atom(atom).element == Element::OXYGEN);
    match single(shop, last) {
        Some(holder) if brings_oxygen => {
            shop.remove_atom(last);
            holder
        }
        Some(_) | None => last,
    }
}

/// Gives the bonds of a place to an atom of the group. `SuffixApplier.makeBondsToSuffix`
fn move_bonds(shop: &mut Workshop, place: AtomId, atom: AtomId) -> Result<(), Refusal> {
    let bonds = shop.atom(place).bonds().to_vec();
    if bonds.is_empty() {
        return Err(refused("a suffix has an end without a bond"));
    }
    for bond in bonds {
        let old = *shop.bond(bond);
        shop.add_bond(atom, old.other_end(place), old.order)?;
        shop.remove_bond(bond);
    }
    Ok(())
}
