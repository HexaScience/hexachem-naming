//! Turns the hydrogens that a text gives into the valence of the atom.

use super::symbols::{Problem, small};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Conjugation, Valence, WorkAtom};
use crate::fragment::valence_table::{ring_valence, stable_valences, usual_valence};
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};

/// Sets the valence of an atom from its bonds and its number of hydrogens, and finds out how many
/// of these came or went with the charge. The hydrogens of a metal become atoms.
/// `SMILESFragmentBuilder.setupAtomValency`
///
/// All bonds and open ends of the text have to be there.
pub(super) fn apply(
    shop: &mut Workshop,
    id: AtomId,
    count: u8,
    budget: &mut Budget,
) -> Result<(), Problem> {
    let atom = shop.atom(id);
    let charge = atom.charge;
    let element = atom.element.known();
    let Some((element, usual)) =
        element.and_then(|element| Some((element, usual_valence(element)?)))
    else {
        return add_hydrogen_atoms(shop, id, count, budget);
    };
    let mut valence = shop.bond_sum(id) + shop.open_order(id) + i32::from(count);
    if atom.conjugation == Conjugation::Pending
        && valence < i32::from(conjugated_valence(element, charge)?)
    {
        valence += 1;
    }
    let explained = |known: u8| {
        let difference = valence - i32::from(known);
        (difference.abs() == i32::from(charge).abs()).then_some(difference)
    };
    let atom = shop.atom_mut(id);
    if let Some(protons) = explained(usual) {
        atom.protons = small(protons)?;
        return Ok(());
    }
    let mut stable = stable_valences(element, 0).unwrap_or_default().iter();
    let other = stable.find_map(|known| Some((*known, explained(*known)?)));
    match other {
        // A charge fixes the valence. Without one the atom may still get more bonds.
        Some((known, protons)) if charge != 0 => {
            atom.protons = small(protons)?;
            atom.valence = Valence::Exactly(known);
        }
        // Without a stable valence, as `[Sn]`, more bonds have to come later.
        Some(_) | None => atom.valence = Valence::AtLeast(small(valence)?),
    }
    Ok(())
}

/// The valence of an atom with one bond of a conjugated system.
fn conjugated_valence(element: Element, charge: i8) -> Result<u8, Problem> {
    let valence = match charge {
        0 => ring_valence(element),
        -1 | 1 => stable_valences(element, charge).and_then(|stable| stable.first().copied()),
        _ => None,
    };
    valence.ok_or(Problem::Wrong("an atom cannot be conjugated"))
}

fn add_hydrogen_atoms(
    shop: &mut Workshop,
    atom: AtomId,
    count: u8,
    budget: &mut Budget,
) -> Result<(), Problem> {
    let fragment = shop.atom(atom).fragment();
    let role = shop.atom(atom).role;
    for _ in 0..count {
        let mut hydrogen = WorkAtom::new(Element::HYDROGEN);
        hydrogen.role = role;
        let hydrogen = shop.add_atom(fragment, hydrogen, budget)?;
        shop.add_bond(atom, hydrogen, BondOrder::Single)?;
    }
    Ok(())
}
