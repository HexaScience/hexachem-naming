//! A group that binds to two atoms of another one, such as `epoxy` or `methylenedioxy`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, OpenEnd};
use crate::fragment::substitution::Demand;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

impl Draft {
    /// Joins the first two open ends of a bridge to a group, and gives the two atoms of the group.
    /// An end without a position binds to `target`, and the second one beside the first.
    /// `StructureBuildingMethods.formEpoxide`
    pub(crate) fn bridge(
        &mut self,
        bridge: FragmentId,
        target: AtomId,
        budget: &mut Budget,
    ) -> Result<[AtomId; 2], Refusal> {
        let parent = self.workshop.atom(target).fragment();
        if self.workshop.fragment(parent).atoms().len() == 1 {
            return Err(self.no_bridge(bridge));
        }
        let first_end = self.take_first_end(bridge)?;
        let first = match &first_end.locant {
            Some(locant) => self.atom_at(parent, locant)?,
            None => target,
        };
        self.workshop
            .add_bond(first_end.atom, first, first_end.order)?;
        let second_end = self.take_first_end(bridge)?;
        let second = match &second_end.locant {
            Some(locant) => self.atom_at(parent, locant)?,
            None => self.place_beside(first, budget)?,
        };
        if first_end.atom == second_end.atom && first == second {
            return Err(self.no_bridge(bridge));
        }
        // A bridge such as `azeno` leaves open which of its bonds is the double one. On a
        // saturated group it is this one.
        let is_pending = |atom| self.workshop.is_pending(atom);
        let order = if is_pending(second_end.atom) && !is_pending(second) {
            BondOrder::Double
        } else {
            second_end.order
        };
        self.workshop.add_bond(second_end.atom, second, order)?;
        self.workshop.find_ring_atoms(bridge, budget)?;
        Ok([first, second])
    }

    fn take_first_end(&mut self, bridge: FragmentId) -> Result<OpenEnd, Refusal> {
        if self.workshop.fragment(bridge).open_ends.is_empty() {
            return Err(self.no_bridge(bridge));
        }
        Ok(self.workshop.fragment_mut(bridge).open_ends.remove(0))
    }

    /// The best atom beside the first end: the next one of the group, or the one before the last.
    pub(crate) fn place_beside(
        &mut self,
        first: AtomId,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        let parent = self.workshop.atom(first).fragment();
        let atoms = self.workshop.fragment(parent).atoms();
        let index = atoms.iter().position(|atom| *atom == first).unwrap_or(0);
        let before = index.checked_sub(1).and_then(|before| atoms.get(before));
        let next = atoms.get(index + 1).or(before).copied();
        let demand = Demand::usual(1, BondOrder::Single);
        let shop = &self.workshop;
        let places = shop.atoms_among(atoms, next, demand, budget)?;
        let mut places = places.unwrap_or_default();
        places.retain(|place| *place != first);
        let title = self.title_of(parent);
        let Some(place) = places.first().copied() else {
            return Err(refused(format!("{title} has no second atom for a bridge")));
        };
        if self.workshop.is_ambiguous(&places, 1, budget)? {
            self.doubt(format!("the second end of the bridge on {title}"));
        }
        Ok(place)
    }

    fn no_bridge(&self, bridge: FragmentId) -> Refusal {
        let title = self.title_of(bridge);
        refused(format!("{title} cannot bridge two atoms there"))
    }
}
