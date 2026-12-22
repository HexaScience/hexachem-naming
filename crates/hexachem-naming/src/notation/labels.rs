//! The labels of the atoms of a table text.

use crate::fragment::atoms::AtomId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::groups::Labels;

/// Gives the atoms the labels of their table. `SMILESFragmentBuilder.processLabelling`
pub(super) fn apply(shop: &mut Workshop, atoms: &[AtomId], labels: &Labels) -> Result<(), Refusal> {
    match labels {
        Labels::None => {}
        Labels::Numeric => {
            for (atom, number) in atoms.iter().zip(1_usize..) {
                shop.add_locant(*atom, Locant::from_normal(&number.to_string()));
            }
        }
        Labels::FusedRing => label_as_fused_ring(shop, atoms)?,
        Labels::Listed(lists) => {
            if lists.len() != atoms.len() {
                return Err(Refusal::Contradiction(format!(
                    "{} atoms of a table have {} lists of labels",
                    atoms.len(),
                    lists.len()
                )));
            }
            for (atom, list) in atoms.iter().zip(lists) {
                for locant in list {
                    shop.add_locant(*atom, locant.clone());
                }
            }
        }
    }
    Ok(())
}

/// Labels atoms that are in the order around a fused ring system, and takes away their old labels.
///
/// A carbon with three bonds is between two rings and gets a letter behind the number before it:
/// 1, 2, 3, 4, 4a, 5. `FragmentTools.relabelLocantsAsFusedRingSystem`
pub(crate) fn label_as_fused_ring(shop: &mut Workshop, atoms: &[AtomId]) -> Result<(), Refusal> {
    for atom in atoms {
        shop.remove_locants(*atom, |_| true);
    }
    let mut number = 0_usize;
    let mut letters = 'a'..='z';
    for id in atoms {
        let atom = shop.atom(*id);
        let label = if atom.element == Element::CARBON && atom.bonds().len() >= 3 {
            let letter = letters.next().ok_or_else(|| {
                Refusal::Contradiction("too many ring atoms follow the same number".to_owned())
            })?;
            format!("{number}{letter}")
        } else {
            number += 1;
            letters = 'a'..='z';
            number.to_string()
        };
        shop.add_locant(*id, Locant::from_normal(&label));
    }
    Ok(())
}
