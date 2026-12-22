//! What follows an oxygen when another atom takes its place: the acid site, the charge and the
//! open ends.

use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::suffixes::parts::refused;
use crate::tree::groups::{Labels, Notation};

/// Draws what takes the place of an oxygen. The text may start with the bond to it, which is no
/// open end here.
pub(super) fn draw_replacement(
    shop: &mut Workshop,
    kind: FragmentKind,
    text: &Notation,
    budget: &mut Budget,
) -> Result<(FragmentId, AtomId), Refusal> {
    let fragment = draw::fragment(shop, kind, text, &Labels::None, budget)?;
    shop.fragment_mut(fragment).open_ends.clear();
    let first = shop.fragment(fragment).first_atom();
    let first = first.ok_or_else(|| refused("nothing would replace an oxygen"))?;
    Ok((fragment, first))
}

/// Puts the first atom of a fragment in the place of an oxygen, and all its atoms in the fragment
/// of the oxygen.
pub(super) fn put_in_place(
    shop: &mut Workshop,
    oxygen: AtomId,
    (added, first): (FragmentId, AtomId),
) -> Result<(), Refusal> {
    let target = shop.atom(oxygen).fragment();
    shop.absorb(added, target)?;
    shop.take_place_of(first, oxygen)
}

/// Takes the acid site from an oxygen that is replaced. The last atom of the replacement gets it
/// when it can have the hydrogen, as in a thio or a peroxy acid, and also gets the charge.
/// `removeOrMoveObsoleteFunctionalAtoms`
pub(super) fn move_acid_site(shop: &mut Workshop, oxygen: AtomId, added: FragmentId) {
    let atoms = shop.fragment(added).atoms();
    let Some(last) = atoms.last().copied() else {
        return;
    };
    let is_alone = atoms.len() == 1;
    let is_chalcogen = shop.atom(last).element.is_chalcogen();
    let is_end = shop.bond_sum(last) == 1;
    if drop_acid_site(shop, oxygen) {
        if is_chalcogen && (is_end || is_alone) {
            shop.fragment_mut(added).acid_sites.push(last);
            copy_charge(shop, oxygen, last);
        }
        shop.atom_mut(oxygen).neutralise();
    }
    if shop.atom(oxygen).charge < 0 && !is_alone && is_chalcogen && is_end {
        // The oxygen of `peroxolate` is no acid site.
        copy_charge(shop, oxygen, last);
        shop.atom_mut(oxygen).neutralise();
    }
}

pub(super) fn copy_charge(shop: &mut Workshop, from: AtomId, to: AtomId) {
    let from = shop.atom(from);
    let (charge, protons) = (from.charge, from.protons);
    let to = shop.atom_mut(to);
    to.charge = charge;
    to.protons = protons;
}

/// Moves the open ends of an oxygen to the last atom of its replacement. `moveObsoleteOutAtoms`
pub(super) fn move_open_ends(shop: &mut Workshop, oxygen: AtomId, added: FragmentId) {
    let Some(last) = shop.fragment(added).atoms().last().copied() else {
        return;
    };
    if shop.open_order(oxygen) == 0 {
        return;
    }
    let old = shop.atom(oxygen).fragment();
    let ends = &mut shop.fragment_mut(old).open_ends;
    let mut moved: Vec<_> = ends.extract_if(.., |end| end.atom == oxygen).collect();
    for end in &mut moved {
        end.atom = last;
    }
    // OPSIN takes them from the end of the list.
    moved.reverse();
    shop.fragment_mut(added).open_ends.extend(moved);
}

/// Makes a triple bond of the double bond of an oxygen, and removes a hydroxy group for it, as
/// `nitrido` asks.
pub(super) fn make_triple(
    shop: &mut Workshop,
    oxygen: AtomId,
    hydroxy: AtomId,
) -> Result<(), Refusal> {
    let bond = shop.atom(oxygen).bonds().first().copied();
    let bond = bond.ok_or_else(|| refused("an oxygen has no bond"))?;
    shop.bond_mut(bond).order = BondOrder::Triple;
    take_acid_site(shop, hydroxy)?;
    shop.remove_atom(hydroxy);
    Ok(())
}

/// `removeAssociatedFunctionalAtom`
pub(super) fn take_acid_site(shop: &mut Workshop, oxygen: AtomId) -> Result<(), Refusal> {
    if drop_acid_site(shop, oxygen) {
        Ok(())
    } else {
        Err(refused("only an acid oxygen can be replaced here"))
    }
}

/// Takes the last entry of an atom out of the acid sites, and says whether there was one.
fn drop_acid_site(shop: &mut Workshop, atom: AtomId) -> bool {
    let fragment = shop.atom(atom).fragment();
    let sites = &mut shop.fragment_mut(fragment).acid_sites;
    let index = sites.iter().rposition(|site| *site == atom);
    index.map(|index| sites.remove(index)).is_some()
}

/// Whether a fragment is one atom of the oxygen group.
pub(super) fn is_one_chalcogen(shop: &Workshop, fragment: FragmentId) -> bool {
    match shop.fragment(fragment).atoms() {
        [atom] => shop.atom(*atom).element.is_chalcogen(),
        _ => false,
    }
}
