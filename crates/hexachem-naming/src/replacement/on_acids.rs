//! What each kind of prefix does to the oxygens of the next group.

use super::exchange::{
    draw_replacement, make_triple, move_acid_site, move_open_ends, put_in_place,
};
use super::oxygens::{
    Terminal, acid_oxygens_of, acid_oxygens_of_suffixes, at_positions, ether_oxygens, oxygens,
};
use super::prefixes::{Request, without_bond};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentKind;
use crate::fragment::replace::{ElementLabel, Replacement};
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::suffixes::parts::{fragment_of, refused};
use crate::tree::arena::NodeId;
use crate::tree::groups::Notation;

/// Replaces oxygens by sulfur, selenium or tellurium, and gives how many. In `thioacetate` the
/// name does not say which one, and the choice is noted. `performChalcogenFunctionalReplacement`
pub(super) fn replace_by_chalcogen(
    draft: &mut Draft,
    target: NodeId,
    request: &Request,
    structure: &Notation,
    budget: &mut Budget,
) -> Result<usize, Refusal> {
    let found = oxygens(draft, target)?;
    let (found, count) = at_request(draft, found, request, |_, atoms| Ok(atoms), budget)?;
    let shop = &mut draft.workshop;
    let (bond, structure) = without_bond(structure);
    let with = |bonds: usize, sum: i32| {
        let fits =
            |atom: &AtomId| shop.atom(*atom).bonds().len() == bonds && shop.bond_sum(*atom) == sum;
        found.iter().copied().filter(fits).collect::<Vec<_>>()
    };
    let mut able = with(1, 2);
    if bond.is_none() {
        able.extend(with(1, 1));
        able.extend(with(2, 2));
    }
    let count = possible(count, able.len());
    if count == 0 {
        return Ok(0);
    }
    let (drawn, first) = draw_replacement(shop, FragmentKind::Other, &structure, budget)?;
    let new = Replacement::from(shop.atom(first));
    shop.remove_fragment(drawn);
    for atom in able.iter().take(count) {
        shop.change_element(*atom, new, ElementLabel::None)?;
    }
    if able.len() != count {
        shop.set_alike(&able);
    }
    Ok(count)
}

/// Puts a second oxygen beside an acid oxygen or in an ether, and gives how many.
/// `performPeroxyFunctionalReplacement`
pub(super) fn replace_by_peroxy(
    draft: &mut Draft,
    target: NodeId,
    request: &Request,
    budget: &mut Budget,
) -> Result<usize, Refusal> {
    let mut found = acid_oxygens_of_suffixes(draft, target);
    if found.is_empty() {
        let group = fragment_of(draft, target)?;
        found = ether_oxygens(&draft.workshop, group);
        found.extend(acid_oxygens_of(&draft.workshop, group));
    }
    let (found, count) = at_request(draft, found, request, |_, atoms| Ok(atoms), budget)?;
    let count = possible(count, found.len());
    let shop = &mut draft.workshop;
    for oxygen in found.into_iter().take(count) {
        if shop.atom(oxygen).bonds().len() == 2 {
            lengthen_ether(shop, oxygen, budget)?;
        } else {
            let text = Notation::new("OO");
            let added = draw_replacement(shop, FragmentKind::Suffix, &text, budget)?;
            move_acid_site(shop, oxygen, added.0);
            put_in_place(shop, oxygen, added)?;
        }
    }
    Ok(count)
}

/// Puts an oxygen between an ether oxygen and its first neighbour.
fn lengthen_ether(shop: &mut Workshop, oxygen: AtomId, budget: &mut Budget) -> Result<(), Refusal> {
    let text = Notation::new("O");
    let (added, new) = draw_replacement(shop, FragmentKind::Suffix, &text, budget)?;
    let neighbour = shop.neighbours(oxygen).next();
    let neighbour = neighbour.ok_or_else(|| refused("an ether oxygen has no bond"))?;
    if let Some(bond) = shop.bond_between(neighbour, oxygen) {
        shop.remove_bond(bond);
    }
    shop.add_bond(neighbour, new, BondOrder::Single)?;
    shop.add_bond(new, oxygen, BondOrder::Single)?;
    // OPSIN leaves the old oxygen in the configuration of the neighbour.
    shop.rename_beside(neighbour, oxygen, new);
    let group = shop.atom(oxygen).fragment();
    shop.absorb(added, group)
}

/// Replaces the hydroxy group for a structure that starts with `-`, the double bonded oxygen for
/// one with `=`, and both for one with `#`. Gives how many times.
/// `performFunctionalReplacementOnAcid`
pub(super) fn replace_on_acid(
    draft: &mut Draft,
    target: NodeId,
    request: &Request,
    structure: &Notation,
    budget: &mut Budget,
) -> Result<usize, Refusal> {
    let (bond, structure) = without_bond(structure);
    let bond = match bond {
        Some('-') => BondOrder::Single,
        Some('=') => BondOrder::Double,
        Some('#') => BondOrder::Triple,
        Some(_) | None => return Err(refused("a replacement of an oxygen has no bond")),
    };
    let found = oxygens(draft, target)?;
    let fitting = |shop: &Workshop, mut atoms: Vec<AtomId>| {
        let ends = Terminal::among(shop, &atoms)?;
        let unfit = match bond {
            BondOrder::Single => ends.double,
            BondOrder::Double => ends.single,
            BondOrder::Triple => Vec::new(),
        };
        atoms.retain(|atom| !unfit.contains(atom));
        Ok(atoms)
    };
    let (mut found, count) = at_request(draft, found, request, fitting, budget)?;
    let shop = &mut draft.workshop;
    let ends = Terminal::among(shop, &found)?;
    match bond {
        BondOrder::Single => found.retain(|atom| !ends.double.contains(atom)),
        BondOrder::Double => {
            found.retain(|atom| !ends.single.contains(atom) && !ends.double.contains(atom));
            // The oxygen in the middle goes first, as in imidodicarbonate.
            found.extend(&ends.double);
        }
        BondOrder::Triple => {
            if ends.single.is_empty() || ends.double.is_empty() {
                return Err(refused("nitrido needs a hydroxy group and a double bond"));
            }
            found.retain(|atom| !ends.single.contains(atom));
        }
    }
    let count = possible(count, found.len());
    let mut hydroxy = ends.single.into_iter();
    for oxygen in found.into_iter().take(count) {
        let kind = shop.fragment(shop.atom(oxygen).fragment()).kind;
        let added = draw_replacement(shop, kind, &structure, budget)?;
        if bond == BondOrder::Triple {
            let gone = hydroxy.next();
            let gone = gone.ok_or_else(|| refused("nitrido needs a hydroxy group"))?;
            make_triple(shop, oxygen, gone)?;
        }
        if bond == BondOrder::Single {
            move_acid_site(shop, oxygen, added.0);
        }
        move_open_ends(shop, oxygen, added.0);
        put_in_place(shop, oxygen, added)?;
    }
    Ok(count)
}

/// Takes only the oxygens at the positions of the prefix, and takes the positions out of the
/// tree. When there are too few, the positions belong to the next part, as in
/// `1-thioureidomethyl`, and one oxygen is replaced anywhere.
fn at_request(
    draft: &mut Draft,
    found: Vec<AtomId>,
    request: &Request,
    fitting: impl FnOnce(&Workshop, Vec<AtomId>) -> Result<Vec<AtomId>, Refusal>,
    budget: &mut Budget,
) -> Result<(Vec<AtomId>, usize), Refusal> {
    let Some((node, at)) = &request.positions else {
        return Ok((found, request.count));
    };
    let shop = &draft.workshop;
    let named = fitting(shop, at_positions(shop, at, &found, budget)?)?;
    if named.len() < request.count {
        return Ok((found, 1));
    }
    draft.tree.detach(*node);
    Ok((named, request.count))
}

/// How many can be replaced: the number of the name, or else one, or else none.
const fn possible(count: usize, able: usize) -> usize {
    if able >= count {
        count
    } else if able > 0 {
        1
    } else {
        0
    }
}
