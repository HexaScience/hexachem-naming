//! `alpha`, `beta` and `xi` at an atom of a natural product.

use super::survey::{Survey, describe, is_hydrogen, is_inside};
use crate::fragment::atoms::{AtomId, Configuration, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::turns::turn_in_order;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{Element, StereoGroup, Turn};
use crate::reading::Refusal;
use crate::tree::groups::FaceAtom;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::FaceSide;

/// A side of a ring system, and what is needed to know the sides.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Face<'a> {
    pub(crate) side: FaceSide,
    /// [`crate::tree::groups::Group::face_order`] of the group.
    pub(crate) order: &'a [FaceAtom],
    /// The fragment of the substituent that the term stands in, as in `3beta-hydroxy`.
    pub(crate) substituent: Option<FragmentId>,
}

/// A direction in the order of the ring atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Way {
    Back,
    On,
}

impl Face<'_> {
    /// The place in the order of the atom that stands there with its first label.
    fn place_of(&self, shop: &Workshop, atom: AtomId) -> Option<usize> {
        let first = shop.atom(atom).locants().first()?;
        let is_first =
            |other: &FaceAtom| matches!(other, FaceAtom::Locant(label) if label == first);
        self.order.iter().position(is_first)
    }

    /// The next place in the order, which is a circle.
    fn step(&self, from: usize, way: Way) -> usize {
        let last = self.order.len().saturating_sub(1);
        match way {
            Way::Back => from.checked_sub(1).unwrap_or(last),
            Way::On if from == last => 0,
            Way::On => from + 1,
        }
    }

    /// The atom that follows `atom` in the order. The atom stands at the place `here`.
    fn neighbour(&self, shop: &Workshop, atom: AtomId, here: usize, way: Way) -> Option<AtomId> {
        let fragment = shop.atom(atom).fragment();
        let labelled = |place: usize| match self.order.get(place)? {
            FaceAtom::Locant(label) => shop.atom_at(fragment, label),
            FaceAtom::UnlabelledOxygen => None,
        };
        let next = self.step(here, way);
        let found = match self.order.get(next)? {
            FaceAtom::Locant(_) => labelled(next)?,
            // It has no label, so it is known by the atom after it.
            FaceAtom::UnlabelledOxygen => {
                let beyond = labelled(self.step(next, way))?;
                let mut oxygens = shop.neighbours(atom);
                oxygens.find(|other| {
                    shop.atom(*other).element == Element::OXYGEN
                        && shop.bond_between(*other, beyond).is_some()
                })?
            }
        };
        shop.bond_between(atom, found).map(|_| found)
    }
}

impl Survey {
    /// Puts the substituent at a position on one side of its ring system. Says whether the
    /// fragment has a centre there.
    ///
    /// A centre can be named twice, once for each substituent. The two have to agree.
    /// `StereochemistryHandler.assignAlphaBetaXiStereochem`
    pub(crate) fn set_face(
        &mut self,
        shop: &mut Workshop,
        (fragment, position): (FragmentId, &Locant),
        face: Face<'_>,
    ) -> Result<bool, Refusal> {
        let atom = shop.atom_at(fragment, position);
        let Some(atom) = atom.filter(|atom| self.centres.contains(atom)) else {
            return Ok(false);
        };
        let turn = match face.side {
            FaceSide::Xi => {
                shop.atom_mut(atom).configuration = None;
                self.open_centres.remove(&atom);
                return Ok(true);
            }
            FaceSide::Alpha => Turn::Clockwise,
            FaceSide::Beta => Turn::Anticlockwise,
        };
        let Some(neighbours) = self.face_places(shop, atom, face) else {
            let (side, atom) = (face.side.as_table(), describe(shop, atom));
            return Err(Refusal::NotCovered(format!("{side} at {atom}")));
        };
        let old = shop.atom(atom).configuration;
        let is_open = self.open_centres.remove(&atom);
        if !is_open && old.and_then(|old| turn_in_order(&old, neighbours)) != Some(turn) {
            let atom = describe(shop, atom);
            return Err(Refusal::Contradiction(format!(
                "two configurations are given for {atom}"
            )));
        }
        shop.atom_mut(atom).configuration = Some(Configuration {
            neighbours,
            turn,
            group: StereoGroup::Absolute,
        });
        Ok(true)
    }

    /// The four neighbours in the order that makes `alpha` clockwise: the ring atom before, the
    /// one whose side is told, the other one, the ring atom after.
    /// `StereochemistryHandler.applyAlphaBetaStereochemistryToStereoCentre`
    fn face_places(&self, shop: &Workshop, atom: AtomId, face: Face<'_>) -> Option<[Place; 4]> {
        let fragment = shop.atom(atom).fragment();
        let here = face
            .place_of(shop, atom)
            .filter(|_| shop.atom(atom).in_ring)?;
        let before = Place::Atom(face.neighbour(shop, atom, here, Way::Back)?);
        let after = Place::Atom(face.neighbour(shop, atom, here, Way::On)?);
        let mut others = self.surroundings.picture().around(atom);
        others.retain(|place| *place != before && *place != after);
        let [one, two] = others[..] else {
            return None;
        };
        let in_order = |place: Place| match place {
            Place::Atom(other) => {
                is_inside(shop, fragment, other) && face.place_of(shop, other).is_some()
            }
            Place::Hydrogen | Place::DeoxyHydrogen | Place::LonePair => false,
        };
        let in_substituent = |place: Place| match (place, face.substituent) {
            (Place::Atom(other), Some(substituent)) => {
                substituent != fragment && is_inside(shop, substituent, other)
            }
            _ => false,
        };
        let told = if in_order(one) {
            one
        } else if in_order(two) {
            two
        } else if is_hydrogen(shop, one) != is_hydrogen(shop, two) {
            if is_hydrogen(shop, one) { two } else { one }
        } else if in_substituent(one) {
            one
        } else if in_substituent(two) {
            two
        } else {
            return None;
        };
        let other = if told == one { two } else { one };
        Some([before, told, other, after])
    }
}
