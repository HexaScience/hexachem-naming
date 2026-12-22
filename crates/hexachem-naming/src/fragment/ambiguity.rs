//! Whether a name leaves open which of several atoms takes a substituent.

use std::collections::{BTreeMap, BTreeSet};

use super::atoms::{AtomId, BondId};
use super::symmetry::surroundings::Surroundings;
use super::valence::OpenEnds;
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::reading::Refusal;

/// What tells two atoms apart: their surroundings, and the open ends, because a bond that is still
/// to be made can make the difference. `AmbiguityChecker.getAtomEnviron`
type Environment = (Option<usize>, i32);

impl Workshop {
    /// Whether another choice of `count` of these atoms gives another structure. The first ones of
    /// the list would be taken, and an atom with room for several is there several times.
    /// `AmbiguityChecker.isSubstitutionAmbiguous`
    pub(crate) fn is_ambiguous(
        &self,
        atoms: &[AtomId],
        count: usize,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        check_choice(atoms, count)?;
        let different: BTreeSet<_> = atoms.iter().copied().collect();
        if atoms.len() == count || different.len() == 1 || self.all_at_entry(atoms, count) {
            return Ok(false);
        }
        let one_or_all_but_one = count == 1 || count + 1 == atoms.len();
        Ok(!(one_or_all_but_one && self.are_equivalent(&different, budget)?))
    }

    /// `AmbiguityChecker.allAtomsEquivalent`
    pub(crate) fn are_equivalent(
        &self,
        atoms: &BTreeSet<AtomId>,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let around = Surroundings::new(self, atoms.iter().copied(), budget)?;
        let environments = atoms.iter().map(|atom| self.environment(&around, *atom));
        Ok(environments.collect::<BTreeSet<_>>().len() == 1)
    }

    /// `AmbiguityChecker.allBondsEquivalent`
    pub(crate) fn are_bonds_equivalent(
        &self,
        bonds: &[BondId],
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let ends = bonds.iter().map(|bond| self.bond(*bond).ends());
        let around = Surroundings::new(self, ends.clone().flatten(), budget)?;
        let environments = ends.map(|ends| {
            let mut both = ends.map(|atom| self.environment(&around, atom));
            both.sort_unstable();
            both
        });
        Ok(environments.collect::<BTreeSet<_>>().len() == 1)
    }

    /// The atoms that a chemist would mean by `octaethylporphyrin` or `pentachlorotoluene`, when
    /// no better reason decides: those of the only kind that has as many atoms as substituents.
    /// `AmbiguityChecker.useAtomEnvironmentsToGivePlausibleSubstitution`
    pub(crate) fn plausible_atoms(
        &self,
        atoms: &[AtomId],
        count: usize,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        check_choice(atoms, count)?;
        if atoms.len() == count {
            return Ok(Some(atoms.to_vec()));
        }
        let around = Surroundings::new(self, atoms.iter().copied(), budget)?;
        let equivalent = sorted_by(atoms, |atom| self.environment(&around, atom));
        let mut fitting = equivalent.iter().filter(|kind| kind.len() == count);
        match (fitting.next(), fitting.next()) {
            (Some(only), None) => return Ok(Some(only.clone())),
            // Two kinds fit. A look at the neighbours only cannot be better.
            (Some(_), Some(_)) => return Ok(self.plausible_by_bonds(atoms, count)),
            (None, _) => {}
        }
        // Each atom has room for two, as in cyclohexane, and takes one.
        let mut fitting = equivalent.iter().filter_map(|kind| {
            let mut seen = BTreeSet::new();
            let mut different = kind.clone();
            different.retain(|atom| seen.insert(*atom));
            (kind.len() == 2 * count && different.len() == count).then_some(different)
        });
        match (fitting.next(), fitting.next()) {
            (Some(only), None) => Ok(Some(only)),
            _ => Ok(self.plausible_by_bonds(atoms, count)),
        }
    }

    /// `findPlausibleSubstitutionPatternUsingLocalEnvironment`
    fn plausible_by_bonds(&self, atoms: &[AtomId], count: usize) -> Option<Vec<AtomId>> {
        let kinds = sorted_by(atoms, |id| {
            let valence = self.full_valence(id, OpenEnds::Counted);
            let free = valence - self.bond_sum(id) - self.open_order(id);
            let bonds = i32::try_from(self.atom(id).bonds().len()).unwrap_or(i32::MAX);
            let neighbours = free.saturating_add(bonds);
            let element = self.atom(id).element.known();
            (element, valence, neighbours, self.is_pending(id))
        });
        let mut fitting = kinds.into_iter().filter(|kind| kind.len() == count);
        let first = fitting.next()?;
        fitting.next().is_none().then_some(first)
    }

    /// `AmbiguityChecker.allAtomsConnectToDefaultInAtom`
    fn all_at_entry(&self, atoms: &[AtomId], count: usize) -> bool {
        let Some(first) = atoms.first() else {
            return false;
        };
        let entry = self.fragment(self.atom(*first).fragment()).entry;
        entry.is_some_and(|entry| atoms.iter().take(count).all(|atom| *atom == entry))
    }

    fn environment(&self, around: &Surroundings, atom: AtomId) -> Environment {
        (around.environment(atom), self.open_order(atom))
    }
}

/// The atoms of each kind, in the order of the list.
fn sorted_by<K: Ord>(atoms: &[AtomId], kind: impl Fn(AtomId) -> K) -> Vec<Vec<AtomId>> {
    let mut kinds: BTreeMap<K, Vec<AtomId>> = BTreeMap::new();
    for atom in atoms {
        kinds.entry(kind(*atom)).or_default().push(*atom);
    }
    kinds.into_values().collect()
}

fn check_choice(atoms: &[AtomId], count: usize) -> Result<(), Refusal> {
    if atoms.is_empty() || atoms.len() < count {
        return Err(broken("there are fewer places than substituents"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::substitution::Demand;
    use super::super::symmetry::drawings::{budget, draw};
    use super::*;
    use crate::fragment::fragments::EndOrigin;
    use crate::molecule::BondOrder;

    /// The atoms of a drawing that can take one or more substituents.
    fn free(shop: &Workshop, atoms: &[AtomId]) -> Vec<AtomId> {
        let fragment = shop.atom(atoms[0]).fragment();
        let demand = Demand::usual(1, BondOrder::Single);
        let found = shop.atoms_for(fragment, demand, &mut budget()).unwrap();
        found.unwrap()
    }

    fn ambiguous(text: &str, count: usize) -> bool {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, text);
        let free = free(&shop, &atoms);
        shop.is_ambiguous(&free, count, &mut budget()).unwrap()
    }

    #[test]
    fn a_substituent_has_one_place_on_equivalent_atoms() {
        assert!(!ambiguous("C1=CC=CC=C1", 1), "chlorobenzene");
        assert!(ambiguous("C1=CC=CC=C1", 2), "dichlorobenzene");
        assert!(!ambiguous("C1=CC=CC=C1", 5), "pentachlorobenzene");
        assert!(!ambiguous("C1=CC=CC=C1", 6), "hexachlorobenzene");
        assert!(ambiguous("CCC", 1), "chloropropane");
        assert!(!ambiguous("C", 3), "trichloromethane");
    }

    #[test]
    fn an_open_end_makes_a_difference() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "PP");
        let both = atoms.iter().copied().collect();
        assert!(shop.are_equivalent(&both, &mut budget()).unwrap());
        // The sum of bonds and open ends stays at three in both, with a hydrogen less.
        shop.open(atoms[0], BondOrder::Single, EndOrigin::Named);
        assert!(!shop.are_equivalent(&both, &mut budget()).unwrap());
    }

    #[test]
    fn the_entry_is_never_ambiguous() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CCC");
        let fragment = shop.atom(atoms[0]).fragment();
        shop.fragment_mut(fragment).entry = Some(atoms[1]);
        let places = free(&shop, &atoms);
        assert!(!shop.is_ambiguous(&places, 2, &mut budget()).unwrap());
        assert!(shop.is_ambiguous(&places, 3, &mut budget()).unwrap());
        shop.is_ambiguous(&places, 99, &mut budget()).unwrap_err();
    }

    #[test]
    fn the_kind_with_the_right_number_of_atoms_is_plausible() {
        let mut shop = Workshop::default();
        // Toluene: five atoms of the ring, each with one place, and three places on the methyl.
        let toluene = draw(&mut shop, "CC1=CC=CC=C1");
        let places = free(&shop, &toluene);
        let found = shop.plausible_atoms(&places, 5, &mut budget()).unwrap();
        assert_eq!(found, Some(toluene[2..].to_vec()));
        // Cyclohexane: twelve places on six equal atoms.
        let ring = draw(&mut shop, "C1CCCCC1");
        let places = free(&shop, &ring);
        let found = shop.plausible_atoms(&places, 6, &mut budget()).unwrap();
        assert_eq!(found, Some(ring));
        let found = shop.plausible_atoms(&places, 4, &mut budget()).unwrap();
        assert_eq!(found, None);
    }

    #[test]
    fn bonds_are_compared_by_both_ends() {
        let mut shop = Workshop::default();
        let atoms = draw(&mut shop, "CCCC");
        let bond = |from: usize| shop.bond_between(atoms[from], atoms[from + 1]).unwrap();
        let equivalent = |bonds: &[BondId]| shop.are_bonds_equivalent(bonds, &mut budget());
        assert!(equivalent(&[bond(0), bond(2)]).unwrap());
        assert!(!equivalent(&[bond(0), bond(1)]).unwrap());
    }
}
