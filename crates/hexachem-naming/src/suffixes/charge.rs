//! The atom that takes the charge of `-ium`, `-ylium`, `-ide` and `-uide` when the name does not
//! say it.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Conjugation, Valence};
use crate::fragment::fragments::FragmentKind;
use crate::fragment::valence_table::{stable_valences, usual_valence};
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::groups::GroupKind;

/// A change of a charge, with the hydrogens that come or go with it.
#[derive(Debug, Clone, Copy)]
pub(super) struct ChargeChange {
    pub(super) charge: i8,
    pub(super) protons: i8,
}

/// Whether the name has one meaning.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Choice {
    Clear,
    Doubtful,
}

/// Gives the charge to the most likely atom: to nitrogen if there is one, then to another atom
/// that is not carbon, then to carbon, and to an atom with a charge only when nothing else is
/// left. `isoquinolinium` has its charge on nitrogen although that is not atom 1.
/// `SuffixApplier.applyUnlocantedChargeModification`
pub(super) fn charge_likely_atom(
    shop: &mut Workshop,
    atoms: &[AtomId],
    change: ChargeChange,
    budget: &mut Budget,
) -> Result<Choice, Refusal> {
    budget.spend(u64::try_from(atoms.len()).unwrap_or(u64::MAX))?;
    let able = atoms.iter().copied();
    let able: Vec<_> = able.filter(|atom| can_take(shop, *atom, change)).collect();
    let is_neutral = |atom: &AtomId| shop.atom(*atom).charge == 0;
    let is = |atom: &AtomId, element| shop.atom(*atom).element == element;
    let only = |wanted: &dyn Fn(&AtomId) -> bool| -> Vec<AtomId> {
        able.iter().copied().filter(|atom| wanted(atom)).collect()
    };
    let mut nitrogens = only(&|atom| is_neutral(atom) && is(atom, Element::NITROGEN));
    if let Some(first) = atoms.first()
        && nitrogens.contains(first)
        && is_amino_acid(shop, *first)
    {
        // `lysinium` means the nitrogen beside the acid.
        nitrogens = vec![*first];
    }
    let others = only(&|atom| {
        is_neutral(atom) && !is(atom, Element::NITROGEN) && !is(atom, Element::CARBON)
    });
    let carbons = only(&|atom| is_neutral(atom) && is(atom, Element::CARBON));
    let charged = only(&|atom| !is_neutral(atom));
    let mut classes = [nitrogens, others, carbons, charged, atoms.to_vec()].into_iter();
    let Some(class) = classes.find(|class| !class.is_empty()) else {
        return Ok(Choice::Clear);
    };
    let different: BTreeSet<_> = class.iter().copied().collect();
    let is_clear = different.len() == 1 || shop.are_equivalent(&different, budget)?;
    if let Some(atom) = class.first() {
        shop.atom_mut(*atom)
            .add_charge(change.charge, change.protons);
    }
    Ok(if is_clear {
        Choice::Clear
    } else {
        Choice::Doubtful
    })
}

/// Whether an atom has a usual valence with the new charge, and the hydrogen that it loses.
fn can_take(shop: &Workshop, id: AtomId, change: ChargeChange) -> bool {
    let atom = shop.atom(id);
    let Some(element) = atom.element.known() else {
        return false;
    };
    let new_charge = atom.charge.saturating_add(change.charge);
    let valence = match atom.valence {
        Valence::Exactly(valence) => Some(valence),
        Valence::Usual | Valence::AtLeast(_) => usual_valence(element),
    };
    let (Some(stable), Some(valence)) = (stable_valences(element, new_charge), valence) else {
        return false;
    };
    let valence = i32::from(valence) + i32::from(atom.protons) + i32::from(change.protons);
    if !stable.iter().any(|known| i32::from(*known) == valence) {
        return false;
    }
    let indicated = &shop.fragment(atom.fragment()).indicated_hydrogens;
    let due = atom.conjugation == Conjugation::Pending && !indicated.contains(&id);
    change.protons >= 0 || shop.substitutable_hydrogens(id) > u8::from(due)
}

fn is_amino_acid(shop: &Workshop, atom: AtomId) -> bool {
    let kind = shop.fragment(shop.atom(atom).fragment()).kind;
    matches!(kind, FragmentKind::Group(GroupKind::AminoAcid, _))
}
