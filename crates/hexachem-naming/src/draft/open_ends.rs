//! The atoms and the orders of the open ends of a group.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::choose::Wanted;
use crate::draft::doubt::is_ambiguous;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use crate::fragment::valence::{OpenEnds, pairs};
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::groups::GroupSubkind;

impl Draft {
    /// The atom of an open end. A name such as `propyl` does not give it, and the best one is
    /// chosen. `StructureBuilder.getOutAtomTakingIntoAccountWhetherSetExplicitly`
    pub(crate) fn atom_of_end(
        &mut self,
        end: &OpenEnd,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        match end.origin {
            EndOrigin::Named => Ok(end.atom),
            EndOrigin::Assumed => self.choose_atom_of_end(end, OpenEnds::Counted, budget),
        }
    }

    /// `StructureBuildingMethods.findAtomForUnlocantedRadical`
    pub(crate) fn choose_atom_of_end(
        &mut self,
        end: &OpenEnd,
        open_ends: OpenEnds,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        let fragment = self.workshop.atom(end.atom).fragment();
        let mut wanted = Wanted::new(1, end.order).starting_at(Some(end.atom));
        wanted.open_ends = open_ends;
        let data = self.workshop.fragment(fragment);
        let first_atom = data.first_atom();
        let is_stem = is_chain_stem(data.kind);
        let places = self.places_for(data.atoms(), wanted, budget)?;
        let places = places.unwrap_or_default();
        let Some(place) = places.first().copied() else {
            let title = self.title_of(fragment);
            return Err(refused(format!("no atom of {title} can be the open end")));
        };
        let is_usual = is_stem && Some(place) == first_atom;
        if !is_usual && is_ambiguous(&self.workshop, &places, 1, budget)? {
            let title = self.title_of(fragment);
            self.doubt(format!("the atom of {title} with the open end"));
        }
        Ok(place)
    }

    /// Gives an atom to each open end that has none yet.
    pub(crate) fn settle_ends(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for index in 0..self.workshop.fragment(fragment).open_ends.len() {
            let end = self.workshop.fragment(fragment).open_ends.get(index);
            let Some(end) = end.filter(|end| end.origin == EndOrigin::Assumed).cloned() else {
                continue;
            };
            let atom = self.choose_atom_of_end(&end, OpenEnds::Counted, budget)?;
            let ends = &mut self.workshop.fragment_mut(fragment).open_ends;
            if let Some(end) = ends.get_mut(index) {
                end.atom = atom;
                end.origin = EndOrigin::Named;
            }
        }
        Ok(())
    }
}

impl Workshop {
    /// Makes single open ends of a double or triple one, as `ylidene` read as `diyl`. The new ones
    /// come last. `FragmentTools.splitOutAtomIntoValency1OutAtoms`
    pub(crate) fn split_end(&mut self, fragment: FragmentId, index: usize) {
        let ends = &mut self.fragment_mut(fragment).open_ends;
        let Some(end) = ends.get_mut(index) else {
            return;
        };
        let more = usize::try_from(pairs(end.order) - 1).unwrap_or(0);
        end.order = BondOrder::Single;
        let new = OpenEnd::new(end.atom, BondOrder::Single, end.origin);
        ends.extend(std::iter::repeat_n(new, more));
    }
}

/// The bond with this number of electron pairs.
pub(crate) fn order_of(pairs: i32) -> Result<BondOrder, Refusal> {
    match pairs {
        1 => Ok(BondOrder::Single),
        2 => Ok(BondOrder::Double),
        3 => Ok(BondOrder::Triple),
        _ => Err(refused(format!("no bond has the order {pairs}"))),
    }
}

/// Whether a group is a chain such as `hexan` or `disilan`, which is counted from its first atom.
pub(crate) const fn is_chain_stem(kind: FragmentKind) -> bool {
    matches!(
        kind,
        FragmentKind::Group(_, GroupSubkind::AlkaneStem | GroupSubkind::HeteroStem)
    )
}
