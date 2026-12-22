//! Small questions about the parts and the atoms of a sugar.

use crate::fragment::atoms::{AtomId, BondId};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{Group, GroupKind};
use crate::tree::part::Part;

/// The group, when it is a sugar.
pub(super) fn sugar(tree: &Tree, node: NodeId) -> Option<&Group> {
    let Part::Group(group) = tree.part(node) else {
        return None;
    };
    (group.kind == GroupKind::Carbohydrate).then_some(group.as_ref())
}

/// The positions of a part that holds nothing but positions.
pub(super) fn positions(tree: &Tree, node: NodeId) -> Option<&[Locant]> {
    if let Part::Locants { at, .. } = tree.part(node) {
        Some(at)
    } else {
        None
    }
}

pub(super) fn atom_at(
    shop: &Workshop,
    fragment: FragmentId,
    locant: &Locant,
) -> Result<AtomId, Refusal> {
    let missing = || contradiction(format!("the sugar has no position {locant}"));
    shop.atom_at(fragment, locant).ok_or_else(missing)
}

/// The first neutral oxygen that binds to nothing but this atom, with a bond of this order.
pub(super) fn end_oxygen(
    shop: &Workshop,
    atom: AtomId,
    order: BondOrder,
) -> Option<(BondId, AtomId)> {
    let bonds = shop.atom(atom).bonds().iter();
    let ends = bonds.map(|bond| (*bond, shop.bond(*bond).other_end(atom)));
    let mut fitting = ends.filter(|(bond, other)| {
        let other = shop.atom(*other);
        shop.bond(*bond).order == order
            && other.element == Element::OXYGEN
            && other.charge == 0
            && other.bonds().len() == 1
    });
    fitting.next()
}

pub(super) fn contradiction(reason: impl Into<String>) -> Refusal {
    Refusal::Contradiction(reason.into())
}

pub(super) fn not_covered(reason: impl Into<String>) -> Refusal {
    Refusal::NotCovered(reason.into())
}
