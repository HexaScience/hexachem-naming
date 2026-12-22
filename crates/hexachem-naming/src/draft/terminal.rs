//! Atoms at the end of a group, such as the oxygen of a hydroxy group.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, AtomMark, AtomRole, Place};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::groups::GroupSubkind;

impl Workshop {
    /// Whether the atom belongs to a characteristic group, which a substituent without a position
    /// leaves alone. `FragmentTools.isCharacteristicAtom`
    pub(crate) fn is_characteristic(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        let hetero_stem = matches!(
            self.fragment(atom.fragment()).kind,
            FragmentKind::Group(_, GroupSubkind::HeteroStem)
        );
        let is_terminal = atom.element.is_chalcogen() && !hetero_stem && self.ends_here(id);
        atom.role == AtomRole::Suffix || is_terminal || self.is_acid_or_aldehyde(id)
    }

    /// `FragmentTools.isFunctionalAtomOrAldehyde`
    pub(crate) fn is_acid_or_aldehyde(&self, atom: AtomId) -> bool {
        self.atom(atom).has(AtomMark::Aldehyde) || self.is_acid_site(atom)
    }

    /// `FragmentTools.isFunctionalAtom`
    pub(crate) fn is_acid_site(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        atom.element.is_chalcogen() && self.fragment(atom.fragment()).acid_sites.contains(&id)
    }

    /// Takes one entry of an atom from the acid sites of its fragment.
    pub(crate) fn drop_acid_site(&mut self, atom: AtomId) {
        let fragment = self.atom(atom).fragment();
        let sites = &mut self.fragment_mut(fragment).acid_sites;
        if let Some(index) = sites.iter().position(|site| *site == atom) {
            sites.remove(index);
        }
    }

    /// The atoms of this element that have one single bond and no charge.
    /// `FragmentTools.findHydroxyLikeTerminalAtoms`
    pub(crate) fn hydroxy_like(
        &self,
        atoms: impl IntoIterator<Item = AtomId>,
        element: Element,
    ) -> Vec<AtomId> {
        let atoms = atoms.into_iter();
        atoms
            .filter(|atom| self.atom(*atom).element == element && self.ends_here(*atom))
            .collect()
    }

    /// The oxygens of the hydroxy groups on carbon, without those of acids.
    /// `FragmentTools.findHydroxyGroups`
    pub(crate) fn hydroxy_groups(&self, fragment: FragmentId) -> Vec<AtomId> {
        let atoms = self.fragment(fragment).atoms().iter().copied();
        let mut found = self.hydroxy_like(atoms, Element::OXYGEN);
        found.retain(|oxygen| {
            self.neighbours(*oxygen).next().is_some_and(|carbon| {
                let others = self.neighbours(carbon).filter(|other| other != oxygen);
                self.atom(carbon).element == Element::CARBON
                    && !others.take(2).any(|other| self.is_oxo(carbon, other))
            })
        });
        found
    }

    /// Removes an atom at the end of a group. A stereocentre beside it remembers the place.
    /// `FragmentTools.removeTerminalAtom`
    pub(crate) fn remove_terminal(&mut self, atom: AtomId) {
        let neighbour = self.neighbours(atom).next();
        if let Some(neighbour) = neighbour
            && let Some(centre) = &mut self.atom_mut(neighbour).configuration
        {
            let place = centre.neighbours.iter_mut();
            if let Some(place) = place.into_iter().find(|place| **place == Place::Atom(atom)) {
                *place = Place::DeoxyHydrogen;
            }
        }
        self.remove_atom(atom);
    }

    fn is_oxo(&self, carbon: AtomId, other: AtomId) -> bool {
        let bond = self.bond_between(carbon, other);
        self.atom(other).element == Element::OXYGEN
            && bond.is_some_and(|bond| self.bond(bond).order == BondOrder::Double)
    }

    fn ends_here(&self, atom: AtomId) -> bool {
        self.bond_sum(atom) == 1 && self.open_order(atom) == 0 && self.atom(atom).charge == 0
    }
}

impl Workshop {
    /// The nearest atom with a number, for an atom beside the numbered chain.
    /// `OpsinTools.depthFirstSearchForAtomWithNumericLocant`
    pub(crate) fn numbered_atom(
        &self,
        start: AtomId,
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let mut seen = BTreeSet::from([start]);
        let mut waiting = vec![start];
        while let Some(atom) = waiting.pop() {
            budget.spend(1)?;
            for neighbour in self.neighbours(atom) {
                if !seen.insert(neighbour) {
                    continue;
                }
                if self
                    .atom(neighbour)
                    .locants()
                    .iter()
                    .any(Locant::is_numeric)
                {
                    return Ok(Some(neighbour));
                }
                waiting.push(neighbour);
            }
        }
        Ok(None)
    }
}
