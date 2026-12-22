//! Which atoms of a fragment can take a substituent when the name gives no position.

use super::atoms::AtomId;
use super::fragments::{FragmentId, FragmentKind};
use super::valence::{OpenEnds, pairs};
use super::workshop::Workshop;
use crate::budget::Budget;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::groups::GroupKind;

/// What is to be placed.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Demand {
    /// How many substituents.
    pub(crate) count: usize,
    /// The order of the bond of each.
    pub(crate) order: BondOrder,
    /// Whether an open end of an atom keeps its place.
    pub(crate) open_ends: OpenEnds,
    pub(crate) limit: ValenceLimit,
}

/// How many bonds an atom may get.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ValenceLimit {
    /// Those of its present valence.
    Present,
    /// When this is not enough, those of any valence that its element has.
    Any,
}

impl Demand {
    /// The usual question: open ends keep their places, and any valence is good.
    pub(crate) const fn usual(count: usize, order: BondOrder) -> Self {
        Self {
            count,
            order,
            open_ends: OpenEnds::Counted,
            limit: ValenceLimit::Any,
        }
    }
}

/// What one search accepts. Each one accepts more than the one before.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Search {
    /// Not the atoms of a function such as `-ol`.
    WithoutFunctions,
    /// Not the acid oxygens and the carbon of an aldehyde.
    WithoutAcids,
    /// Every atom, up to its highest valence.
    HighestValence,
    /// As before, and double bonds that are due are given up.
    WithoutConjugation,
}

impl Workshop {
    /// The atoms that can take the substituents, starting with [`super::fragments::Fragment::entry`]
    /// or the first one. An atom with room for several is there several times.
    ///
    /// `None` when there is not enough room. `FragmentTools.findnAtomsForSubstitution`
    pub(crate) fn atoms_for(
        &self,
        fragment: FragmentId,
        demand: Demand,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        let fragment = self.fragment(fragment);
        self.atoms_among(fragment.atoms(), fragment.entry, demand, budget)
    }

    /// The same for a choice of atoms. The search starts at `preferred`, which may also be an atom
    /// of a function when there is only one substituent.
    pub(crate) fn atoms_among(
        &self,
        atoms: &[AtomId],
        preferred: Option<AtomId>,
        demand: Demand,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        let start = preferred.and_then(|wanted| atoms.iter().position(|atom| *atom == wanted));
        let (before, from) = atoms.split_at(start.unwrap_or(0));
        let around: Vec<_> = from.iter().chain(before).copied().collect();
        let only = preferred.filter(|_| demand.count == 1);
        let searches = [
            Search::WithoutFunctions,
            Search::WithoutAcids,
            Search::HighestValence,
            Search::WithoutConjugation,
        ];
        let allowed = match demand.limit {
            ValenceLimit::Present => 2,
            ValenceLimit::Any => searches.len(),
        };
        for search in searches.into_iter().take(allowed) {
            let mut found = Vec::new();
            for atom in &around {
                let times = if search == Search::WithoutFunctions && self.is_lone_element(atoms) {
                    self.free_by_oxidation(*atom)
                } else if self.accepts(search, *atom) || only == Some(*atom) {
                    self.free_places(search, *atom, demand)
                } else {
                    0
                };
                budget.spend(1 + u64::try_from(times).unwrap_or(u64::MAX))?;
                found.extend(std::iter::repeat_n(*atom, times));
            }
            if found.len() >= demand.count {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }

    /// The best atoms for one substituent, or none. `findSubstituableAtoms`
    pub(crate) fn atoms_for_one(
        &self,
        fragment: FragmentId,
        order: BondOrder,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let found = self.atoms_for(fragment, Demand::usual(1, order), budget)?;
        Ok(found.unwrap_or_default())
    }

    fn accepts(&self, search: Search, atom: AtomId) -> bool {
        match search {
            Search::WithoutFunctions => !self.is_characteristic(atom),
            Search::WithoutAcids => !self.is_acid_or_aldehyde(atom),
            Search::HighestValence | Search::WithoutConjugation => true,
        }
    }

    fn free_places(&self, search: Search, atom: AtomId, demand: Demand) -> usize {
        let limit = match search {
            Search::WithoutFunctions | Search::WithoutAcids => {
                Some(self.full_valence(atom, demand.open_ends))
            }
            Search::HighestValence | Search::WithoutConjugation => self.valence_limit(atom),
        };
        // Nothing is known about the element, so it takes all.
        let Some(limit) = limit else {
            return demand.count;
        };
        let due = search != Search::WithoutConjugation && self.is_pending(atom);
        let open = match demand.open_ends {
            OpenEnds::Counted => self.open_order(atom),
            OpenEnds::Ignored => 0,
        };
        let used = self.bond_sum(atom) + i32::from(due) + open;
        usize::try_from((limit - used) / pairs(demand.order)).unwrap_or(0)
    }

    /// Whether these are the only atom of a group such as `iron`.
    fn is_lone_element(&self, atoms: &[AtomId]) -> bool {
        let [atom] = atoms else {
            return false;
        };
        let kind = self.fragment(self.atom(*atom).fragment()).kind;
        matches!(kind, FragmentKind::Group(GroupKind::ElementaryAtom, _))
    }

    /// The bonds that are left up to the oxidation state of the name, or else the highest common
    /// one. `getTimesElementaryAtomCanBeSubstituted`
    fn free_by_oxidation(&self, id: AtomId) -> usize {
        let atom = self.atom(id);
        let usual = self.fragment(atom.fragment()).usual_oxidation;
        let state = atom.oxidation.or(usual).map_or(0, i32::from);
        usize::try_from(state - self.bond_sum(id)).unwrap_or(0)
    }
}

#[cfg(test)]
mod tests {
    use super::super::symmetry::drawings::{budget, draw};
    use super::*;
    use crate::tree::groups::GroupSubkind;

    fn places(shop: &Workshop, atoms: &[AtomId], demand: Demand) -> Option<Vec<usize>> {
        let fragment = shop.atom(atoms[0]).fragment();
        let found = shop.atoms_for(fragment, demand, &mut budget()).unwrap()?;
        let place = |atom: AtomId| atoms.iter().position(|own| *own == atom).unwrap();
        Some(found.into_iter().map(place).collect())
    }

    fn single(count: usize) -> Demand {
        Demand::usual(count, BondOrder::Single)
    }

    #[test]
    fn an_atom_with_room_for_several_is_there_several_times() {
        let mut shop = Workshop::default();
        let ethanol = draw(&mut shop, "CCO");
        assert_eq!(
            places(&shop, &ethanol, single(1)),
            Some(vec![0, 0, 0, 1, 1])
        );
        let double = Demand::usual(1, BondOrder::Double);
        assert_eq!(places(&shop, &ethanol, double), Some(vec![0, 1]));
        // With one more than the carbons can take, the oxygen counts too.
        assert_eq!(places(&shop, &ethanol, single(6)).unwrap().last(), Some(&2));
    }

    #[test]
    fn the_search_starts_at_the_entry() {
        let mut shop = Workshop::default();
        let chain = draw(&mut shop, "CCCO");
        let fragment = shop.atom(chain[0]).fragment();
        shop.fragment_mut(fragment).entry = Some(chain[1]);
        assert_eq!(
            places(&shop, &chain, single(1)),
            Some(vec![1, 1, 2, 2, 0, 0, 0])
        );
        shop.fragment_mut(fragment).entry = Some(chain[3]);
        assert_eq!(places(&shop, &chain, single(1)).unwrap()[0], 3);
        assert_eq!(places(&shop, &chain, single(2)).unwrap()[0], 0);
    }

    #[test]
    fn a_higher_valence_comes_after_the_usual_one() {
        let mut shop = Workshop::default();
        let sulfide = draw(&mut shop, "FSF");
        let kept = Demand {
            limit: ValenceLimit::Present,
            ..single(1)
        };
        assert_eq!(places(&shop, &sulfide, kept), None);
        let found = places(&shop, &sulfide, single(1)).unwrap();
        assert_eq!(found.iter().filter(|place| **place == 1).count(), 4);
    }

    #[test]
    fn a_conjugated_ring_keeps_its_double_bonds_when_it_can() {
        let mut shop = Workshop::default();
        let ring = draw(&mut shop, "C1CCCCC1");
        shop.conjugate(&ring);
        assert_eq!(places(&shop, &ring, single(1)).unwrap().len(), 6);
        assert_eq!(places(&shop, &ring, single(7)).unwrap().len(), 12);
        assert_eq!(places(&shop, &ring, single(13)), None);
    }

    #[test]
    fn a_metal_takes_its_oxidation_state() {
        let mut shop = Workshop::default();
        let iron = draw(&mut shop, "[Fe]");
        let fragment = shop.atom(iron[0]).fragment();
        shop.fragment_mut(fragment).kind =
            FragmentKind::Group(GroupKind::ElementaryAtom, GroupSubkind::None);
        shop.fragment_mut(fragment).usual_oxidation = Some(3);
        assert_eq!(places(&shop, &iron, single(1)).unwrap().len(), 3);
        shop.atom_mut(iron[0]).oxidation = Some(2);
        assert_eq!(places(&shop, &iron, single(1)).unwrap().len(), 2);
    }
}
