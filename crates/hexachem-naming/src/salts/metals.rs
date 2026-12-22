//! Metals between semicolons: the charge that a name leaves out, and the bonds that it hides.

use super::piece::{Ligand, Piece};
use super::salt::Component;
use crate::molecule::Element;

/// The charge of a metal whose name does not say one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum UsualCharge {
    /// `sodium` is always an ion in a salt.
    Always(i8),
    /// `zinc` is an ion when that cancels the charges of the others, and the metal otherwise.
    /// `PubChem` leaves the charge out for these, and writes `iron(2+)` for the rest.
    WhenItCancels(i8),
}

fn usual_charge(element: Element) -> Option<UsualCharge> {
    match element.symbol() {
        "Li" | "Na" | "K" | "Rb" | "Cs" | "Fr" => Some(UsualCharge::Always(1)),
        "Be" | "Mg" | "Ca" | "Sr" | "Ba" | "Ra" => Some(UsualCharge::Always(2)),
        "Ag" => Some(UsualCharge::WhenItCancels(1)),
        "Zn" | "Cd" | "Cu" => Some(UsualCharge::WhenItCancels(2)),
        "Al" | "Ga" | "In" | "Bi" => Some(UsualCharge::WhenItCancels(3)),
        _ => None,
    }
}

/// Alkali and alkaline earth metals, whose salts are the parts side by side.
fn is_simple(element: Element) -> bool {
    matches!(usual_charge(element), Some(UsualCharge::Always(_)))
}

impl Component {
    /// The usual charge of the metal when the part is nothing but free atoms of one that have none.
    fn free_metal(&self) -> Option<UsualCharge> {
        let atoms = self.meaning.molecule.atoms();
        let first = atoms.first()?;
        let is_free = self.meaning.molecule.bonds().is_empty()
            && self.meaning.molecule.free_valences().is_empty()
            && !self.is_neutral
            && atoms.iter().all(|atom| {
                atom.element == first.element && atom.charge == 0 && atom.hydrogens == 0
            });
        usual_charge(first.element).filter(|_| is_free)
    }

    fn set_charge(&mut self, charge: i8) {
        for atom in self.meaning.molecule.atoms_mut() {
            atom.charge = charge;
        }
    }
}

/// Gives the metals without a written charge the one that the salt needs.
pub(super) fn give_charges(components: &mut [Component]) {
    for component in &mut *components {
        if let Some(UsualCharge::Always(charge)) = component.free_metal() {
            component.set_charge(charge);
        }
    }
    let sum: i32 = components.iter().map(Component::charge).sum();
    let open = components.iter().filter_map(|component| {
        let UsualCharge::WhenItCancels(charge) = component.free_metal()? else {
            return None;
        };
        let count = i32::try_from(component.meaning.molecule.atoms().len()).ok()?;
        Some(count.saturating_mul(i32::from(charge)))
    });
    let missing: i32 = open.sum();
    if sum.saturating_add(missing) != 0 {
        return;
    }
    for component in components {
        if let Some(UsualCharge::WhenItCancels(charge)) = component.free_metal() {
            component.set_charge(charge);
        }
    }
}

/// The metals that another part could bind to, as in `azane;platinum(2+);dichloride`.
///
/// Sodium, calcium and the like are left out, except beside a carbanion, as in the parts of a
/// Grignard compound. A metal inside an anion, as in a chromate, has its bonds already.
pub(super) fn unbound(pieces: &[Vec<Piece>]) -> Option<String> {
    // Two are enough: one of them is not the part of the metal.
    let parts_with = |has: fn(&Piece) -> bool| {
        let parts = pieces.iter().enumerate();
        let parts = parts.filter(|(_, part)| part.iter().any(has));
        parts.map(|(at, _)| at).take(2).collect::<Vec<_>>()
    };
    let ligands = parts_with(|piece| piece.ligand != Ligand::No);
    let carbanions = parts_with(|piece| piece.ligand == Ligand::Carbanion);
    let mut metals = Vec::new();
    for (at, part) in pieces.iter().enumerate() {
        for metal in part
            .iter()
            .filter(|piece| piece.charge >= 0)
            .flat_map(|piece| &piece.metals)
        {
            let others = if is_simple(*metal) {
                &carbanions
            } else {
                &ligands
            };
            if others.iter().any(|other| *other != at) {
                metals.push(metal.symbol());
            }
        }
    }
    metals.sort_unstable();
    metals.dedup();
    (!metals.is_empty()).then(|| metals.join(", "))
}
