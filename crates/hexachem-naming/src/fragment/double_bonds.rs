//! Places the double bonds that the atoms of conjugated rings wait for.

use std::collections::BTreeSet;

use super::atoms::{AtomId, Conjugation};
use super::fragments::FragmentId;
use super::valence::BondsCounted;
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

const AZOLE_SIZE: usize = 5;
/// The neighbours of a carbon without hydrogen or double bonds.
const FULL_CARBON: usize = 4;
/// The neighbours of a nitrogen without hydrogen or double bonds.
const FULL_NITROGEN: usize = 3;
/// The least neighbours in rings of a carbon that belongs to two rings.
const SHARED_CARBON: usize = 3;

impl Workshop {
    pub(crate) fn is_pending(&self, atom: AtomId) -> bool {
        self.atom(atom).conjugation == Conjugation::Pending
    }

    /// Joins the atoms that wait for a double bond in pairs. The choice follows the order of the
    /// atoms, and is the one of OPSIN. `convertSpareValenciesToDoubleBonds`
    ///
    /// Gives the atoms that got a hydrogen that the name does not decide.
    ///
    /// Refused when an atom is left without a partner.
    pub(crate) fn place_double_bonds(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let atoms = self.fragment(fragment).atoms().to_vec();
        budget.spend(u64::try_from(atoms.len()).unwrap_or(u64::MAX))?;
        for atom in &atoms {
            self.settle_conjugation(*atom, BondsCounted::All)?;
        }
        let mut chosen = Vec::new();
        for atom in &atoms {
            if self.is_pending(*atom) && self.partners(*atom).is_empty() {
                self.atom_mut(*atom).conjugation = Conjugation::None;
                if self.is_left_alone(*atom) {
                    chosen.push(*atom);
                }
            }
        }
        for system in self.systems(fragment, atoms, budget)? {
            chosen.extend(self.place_in_system(fragment, &system, budget)?);
        }
        Ok(chosen)
    }

    /// Whether an atom lost its partner to a group, as C2 of `3-methylthiazole`. The hydrogen that
    /// it gets is in no part of the name, and thiazolium may be meant. Beside an oxo group, as in
    /// barbituric acid, or between two oxygens, as in 1,3-dioxole, there is nothing else to mean.
    fn is_left_alone(&self, atom: AtomId) -> bool {
        // The two hydrogens of C3 in `3,4-dihydrochromene` are no such group. The one of
        // `3H-1,3-oxazole` is, because the ring needs none.
        let is_filled = |other: AtomId| {
            let data = self.atom(other);
            let full = if data.element == Element::CARBON {
                FULL_CARBON
            } else {
                FULL_NITROGEN
            };
            let has_group = self.neighbours(other).count() >= full
                || self.has_double_bond_outwards(other)
                || self
                    .fragment(data.fragment())
                    .indicated_hydrogens
                    .contains(&other);
            data.in_ring && !data.element.is_chalcogen() && has_group
        };
        let mut around = self.neighbours_in_system(atom);
        around.any(is_filled)
            && !self
                .neighbours_in_system(atom)
                .any(|other| self.has_oxo(other))
    }

    /// The atoms of a fragment, or of each ring when it is a row of rings.
    fn systems(
        &self,
        fragment: FragmentId,
        atoms: Vec<AtomId>,
        budget: &mut Budget,
    ) -> Result<Vec<Vec<AtomId>>, Refusal> {
        let mut bonds = self.fragment(fragment).bonds().iter();
        if !bonds.any(|bond| self.bond(*bond).joins_rings) {
            return Ok(vec![atoms]);
        }
        let mut seen = BTreeSet::new();
        let mut systems = Vec::new();
        for start in &atoms {
            if !seen.insert(*start) {
                continue;
            }
            budget.spend(u64::try_from(atoms.len()).unwrap_or(u64::MAX))?;
            let mut system = BTreeSet::from([*start]);
            let mut waiting = vec![*start];
            while let Some(atom) = waiting.pop() {
                let next = self.neighbours_in_system(atom);
                waiting.extend(next.filter(|other| system.insert(*other)));
            }
            // The choices below follow the order of the atoms in the fragment.
            systems.push(
                atoms
                    .iter()
                    .copied()
                    .filter(|atom| system.contains(atom))
                    .collect(),
            );
            seen.extend(system);
        }
        Ok(systems)
    }

    /// The atoms that got a hydrogen that the name does not decide.
    fn place_in_system(
        &mut self,
        fragment: FragmentId,
        atoms: &[AtomId],
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let mut chosen = Vec::new();
        let pass = u64::try_from(atoms.len()).unwrap_or(u64::MAX);
        budget.spend(pass)?;
        let hydrogen = self.use_indicated_hydrogens(fragment, atoms);
        for part in self.pending_parts(atoms, budget)? {
            if part.len() % 2 == 0 {
                continue;
            }
            let mut odd = hydrogen.filter(|atom| part.contains(atom));
            if odd.is_none() {
                let nitrogens = self.nitrogens_without_double_bond(atoms, &part);
                odd = nitrogens.first().copied();
                if nitrogens.len() != 1 && (odd.is_none() || !self.is_azole(atoms)) {
                    if odd.is_none() {
                        odd = self.best_that_leaves_pairs(&part, budget)?;
                    }
                    chosen.extend(odd);
                }
            }
            let odd = odd.ok_or_else(|| broken("no atom of a ring can take a hydrogen"))?;
            self.atom_mut(odd).conjugation = Conjugation::None;
        }
        let mut joined = Vec::new();
        while atoms.iter().any(|atom| self.is_pending(*atom)) {
            budget.spend(pass)?;
            if !self.place_some(atoms, &mut joined)? {
                // The early choices left an atom alone, as in 22H,24H-porphyrin.
                self.undo(&joined);
                let pairs = self.find_pairs(atoms, budget)?;
                let pairs =
                    pairs.ok_or_else(|| broken("the double bonds of a ring find no place"))?;
                for [atom, partner] in pairs {
                    self.join_pair(atom, partner)?;
                }
            }
        }
        Ok(chosen)
    }

    /// The atoms that wait for a double bond, in the parts that saturated atoms leave of a ring
    /// system. Each part needs an even number. OPSIN counts them all together.
    fn pending_parts(
        &self,
        atoms: &[AtomId],
        budget: &mut Budget,
    ) -> Result<Vec<Vec<AtomId>>, Refusal> {
        let mut seen = BTreeSet::new();
        let mut parts = Vec::new();
        for start in atoms {
            if !self.is_pending(*start) || !seen.insert(*start) {
                continue;
            }
            let mut part = vec![*start];
            let mut at = 0;
            while let Some(atom) = part.get(at).copied() {
                budget.spend(1)?;
                at += 1;
                let next = self.partners(atom).into_iter();
                part.extend(next.filter(|other| seen.insert(*other)));
            }
            // The choices follow the order of the atoms in the fragment.
            let order: BTreeSet<_> = part.into_iter().collect();
            budget.spend(u64::try_from(atoms.len()).unwrap_or(u64::MAX))?;
            parts.push(
                atoms
                    .iter()
                    .copied()
                    .filter(|atom| order.contains(atom))
                    .collect(),
            );
        }
        Ok(parts)
    }

    /// The choice of OPSIN, or the first atom without which the others can pair: C4 in
    /// `benzothiophen-5-one`, which OPSIN refuses.
    fn best_that_leaves_pairs(
        &self,
        part: &[AtomId],
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let best = self.best_without_double_bond(part);
        for odd in best.into_iter().chain(part.iter().copied()) {
            let others: Vec<_> = part.iter().copied().filter(|atom| *atom != odd).collect();
            budget.spend(u64::try_from(others.len()).unwrap_or(u64::MAX))?;
            if self.can_pair(others.iter().copied()) || self.find_pairs(&others, budget)?.is_some()
            {
                return Ok(Some(odd));
            }
        }
        Ok(best)
    }

    fn undo(&mut self, joined: &[[AtomId; 2]]) {
        for [atom, partner] in joined {
            if let Some(bond) = self.bond_between(*atom, *partner) {
                self.bond_mut(bond).order = BondOrder::Single;
            }
            for atom in [atom, partner] {
                self.atom_mut(*atom).conjugation = Conjugation::Pending;
            }
        }
    }

    /// The neighbours in the fragment that wait for a double bond too.
    fn partners(&self, atom: AtomId) -> Vec<AtomId> {
        let inside = self.neighbours_in_system(atom);
        inside.filter(|other| self.is_pending(*other)).collect()
    }

    /// Several atoms with an indicated hydrogen lose their double bond. The only one is returned:
    /// it loses its double bond when the number of atoms is odd, as in pyrrole.
    fn use_indicated_hydrogens(
        &mut self,
        fragment: FragmentId,
        atoms: &[AtomId],
    ) -> Option<AtomId> {
        let mut all = self.fragment(fragment).indicated_hydrogens.clone();
        all.retain(|atom| atoms.contains(atom));
        let mut waiting = all.clone();
        waiting.retain(|atom| {
            self.holds(*atom) && self.is_pending(*atom) && self.atom(*atom).charge == 0
        });
        if let [only] = waiting[..] {
            return Some(only);
        }
        for atom in waiting {
            // A ring with N-C=N such as guanine keeps its double bond, unless a substituent has
            // fixed the place of the hydrogen, as in 8-oxoguanine.
            if !self.may_share_hydrogen(atom, &all) || self.other_nitrogen(atom).is_some() {
                self.atom_mut(atom).conjugation = Conjugation::None;
            }
        }
        None
    }

    /// Whether a ring nitrogen is one ring carbon away from another one that has no indicated
    /// hydrogen.
    fn may_share_hydrogen(&self, atom: AtomId, indicated: &[AtomId]) -> bool {
        let in_ring =
            |id: AtomId, element| self.atom(id).element == element && self.atom(id).in_ring;
        in_ring(atom, Element::NITROGEN)
            && self
                .neighbours(atom)
                .filter(|carbon| in_ring(*carbon, Element::CARBON))
                .flat_map(|carbon| self.neighbours(carbon))
                .any(|other| {
                    other != atom
                        && in_ring(other, Element::NITROGEN)
                        && !indicated.contains(&other)
                })
    }

    /// For the nitrogen of a ring with N-C=N, the other nitrogen, to which its hydrogen could
    /// move. `detectSimpleNitrogenTautomer`
    pub(crate) fn other_nitrogen(&self, nitrogen: AtomId) -> Option<AtomId> {
        let in_ring =
            |id: AtomId, element| self.atom(id).element == element && self.atom(id).in_ring;
        if !in_ring(nitrogen, Element::NITROGEN) {
            return None;
        }
        self.neighbours(nitrogen)
            .filter(|carbon| in_ring(*carbon, Element::CARBON) && self.is_pending(*carbon))
            .flat_map(|carbon| self.neighbours(carbon))
            .find(|other| {
                *other != nitrogen
                    && in_ring(*other, Element::NITROGEN)
                    && self.is_pending(*other)
                    && self.atom(*other).charge == 0
            })
    }

    /// `4-quinolone` is quinolin-4(1H)-one: the hydrogen that the name leaves out goes to a ring
    /// nitrogen when every other atom keeps its double bond. OPSIN takes the carbon at 3, because
    /// it has one partner only.
    ///
    /// This is about the oxygen of such a name, and about azoles. Another ring that is odd by
    /// itself, as phthaloperine, or by a group such as in 4a-chlorocinnoline has no usual place for
    /// the hydrogen.
    fn nitrogens_without_double_bond(&self, atoms: &[AtomId], part: &[AtomId]) -> Vec<AtomId> {
        let has_oxo = atoms.iter().any(|atom| self.has_oxo(*atom));
        let has_group = atoms.iter().any(|atom| self.is_full_shared_atom(*atom));
        if !self.is_azole(atoms) && (!has_oxo || has_group) {
            return Vec::new();
        }
        let waiting = part.iter().copied();
        let can_bind = |atom: AtomId| {
            let data = self.atom(atom);
            data.element == Element::NITROGEN && data.charge == 0 && data.in_ring
        };
        waiting
            .clone()
            .filter(|atom| can_bind(*atom) && self.neighbours_inside(*atom).count() == 2)
            .filter(|nitrogen| self.can_pair(waiting.clone().filter(|atom| atom != nitrogen)))
            .collect()
    }

    /// A single ring of five carbon and nitrogen atoms that is odd by itself. Its hydrogen is on
    /// nitrogen by custom: azole is 1H-azole, and in tetrazole it moves from one nitrogen to the
    /// next. In 2-chlorofurazan the chlorine makes the ring odd, and this custom does not help.
    fn is_azole(&self, atoms: &[AtomId]) -> bool {
        let ring = || atoms.iter().map(|atom| self.atom(*atom));
        let ring = || ring().filter(|atom| atom.in_ring);
        ring().count() == AZOLE_SIZE
            && ring().all(|atom| {
                let is_usual = atom.element == Element::CARBON || atom.element == Element::NITROGEN;
                is_usual && atom.conjugation == Conjugation::Pending
            })
    }

    /// Whether a carbon of two rings carries a group, as in 4a-aminocinnolin-6-one. The group makes
    /// the ring odd there, and not the oxygen.
    fn is_full_shared_atom(&self, atom: AtomId) -> bool {
        let in_rings = self
            .neighbours(atom)
            .filter(|other| self.atom(*other).in_ring);
        self.atom(atom).element == Element::CARBON
            && self.neighbours(atom).count() == FULL_CARBON
            && in_rings.count() >= SHARED_CARBON
    }

    /// Whether an atom of a ring has a double bond to an atom beside the ring.
    fn has_double_bond_outwards(&self, atom: AtomId) -> bool {
        let mut bonds = self.atom(atom).bonds().iter().map(|bond| self.bond(*bond));
        bonds
            .any(|bond| bond.order == BondOrder::Double && !self.atom(bond.other_end(atom)).in_ring)
    }

    /// Whether a carbon of a ring has an oxo group, or one of its kin with sulfur or nitrogen.
    fn has_oxo(&self, atom: AtomId) -> bool {
        let data = self.atom(atom);
        let mut bonds = data.bonds().iter().map(|bond| self.bond(*bond));
        data.in_ring
            && data.element == Element::CARBON
            && bonds.any(|bond| {
                let other = self.atom(bond.other_end(atom));
                let is_oxo = other.element.is_chalcogen() || other.element == Element::NITROGEN;
                bond.order == BondOrder::Double && is_oxo && !other.in_ring
            })
    }

    /// Whether these atoms can be joined in pairs. An atom with one partner goes first, so a false
    /// answer for a system of odd rings may be wrong, and a true one is not.
    fn can_pair(&self, atoms: impl Iterator<Item = AtomId>) -> bool {
        let mut left: BTreeSet<_> = atoms.collect();
        while !left.is_empty() {
            let partners = |atom: AtomId| {
                let inside = self.neighbours_in_system(atom);
                inside.filter(|other| left.contains(other))
            };
            let next = left.iter().min_by_key(|atom| partners(**atom).count());
            let pair = next.and_then(|atom| Some((*atom, partners(*atom).next()?)));
            let Some((atom, partner)) = pair else {
                return false;
            };
            left.remove(&atom);
            left.remove(&partner);
        }
        true
    }

    /// `findBestAtomToRemoveSpareValencyFrom`
    fn best_without_double_bond(&self, atoms: &[AtomId]) -> Option<AtomId> {
        let waiting = || atoms.iter().copied().filter(|atom| self.is_pending(*atom));
        let degree = |atom: AtomId| self.neighbours_in_system(atom).count();
        let at_an_end = waiting().find(|atom| self.partners(*atom).len() == 1);
        // As the atom 10 of phenoxazine.
        let between_fused_atoms = || {
            waiting().find(|atom| {
                degree(*atom) == 2
                    && self
                        .neighbours_in_system(*atom)
                        .all(|other| degree(other) >= 3)
            })
        };
        // NH-C=C rather than N=C-CH.
        let is_heteroatom = |atom: &AtomId| self.atom(*atom).element != Element::CARBON;
        let heteroatoms = || waiting().filter(is_heteroatom);
        at_an_end
            .or_else(between_fused_atoms)
            .or_else(|| heteroatoms().find(|atom| self.atom(*atom).charge == 0))
            .or_else(|| heteroatoms().next())
            .or_else(|| waiting().next())
    }

    /// Places the double bonds that have only one possible place. When there is none, places one
    /// at an atom that belongs to one ring only, or else the first one. False when no two atoms
    /// can be joined.
    fn place_some(
        &mut self,
        atoms: &[AtomId],
        joined: &mut Vec<[AtomId; 2]>,
    ) -> Result<bool, Refusal> {
        let mut found = false;
        for atom in atoms {
            if self.is_pending(*atom)
                && let [only] = self.partners(*atom)[..]
            {
                self.join_pair(*atom, only)?;
                joined.push([*atom, only]);
                found = true;
            }
        }
        if found {
            return Ok(true);
        }
        let first_pair = |wanted: &dyn Fn(AtomId) -> bool| {
            let mut waiting = atoms.iter().copied().filter(|atom| self.is_pending(*atom));
            waiting.find_map(|atom| {
                let partner = self.partners(atom).first().copied()?;
                wanted(atom).then_some((atom, partner))
            })
        };
        let pair = first_pair(&|atom| self.neighbours_inside(atom).count() < 3)
            .or_else(|| first_pair(&|_| true));
        let Some((atom, partner)) = pair else {
            return Ok(false);
        };
        self.join_pair(atom, partner)?;
        joined.push([atom, partner]);
        Ok(true)
    }

    fn join_pair(&mut self, atom: AtomId, partner: AtomId) -> Result<(), Refusal> {
        let bond = self.bond_between(atom, partner);
        let bond = bond.ok_or_else(|| broken("two atoms of a ring are not joined"))?;
        let order = match self.bond(bond).order {
            BondOrder::Single => BondOrder::Double,
            BondOrder::Double => BondOrder::Triple,
            BondOrder::Triple => return Err(broken("a ring asks for a fourfold bond")),
        };
        self.bond_mut(bond).order = order;
        for atom in [atom, partner] {
            self.atom_mut(atom).conjugation = Conjugation::None;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::symmetry::drawings::{budget, draw};
    use super::*;

    /// Draws a ring system and lets these atoms, counted from 1, wait for a double bond.
    fn conjugated(shop: &mut Workshop, text: &str, waiting: &[usize]) -> (FragmentId, Vec<AtomId>) {
        let atoms = draw(shop, text);
        let picked: Vec<_> = waiting.iter().map(|place| atoms[place - 1]).collect();
        shop.conjugate(&picked);
        let fragment = shop.atom(atoms[0]).fragment();
        shop.find_ring_atoms(fragment, &mut budget()).unwrap();
        (fragment, atoms)
    }

    /// The double bonds, as the places of their atoms from 1.
    fn doubled(shop: &Workshop, atoms: &[AtomId], fragment: FragmentId) -> Vec<[usize; 2]> {
        let place = |atom| atoms.iter().position(|own| *own == atom).unwrap() + 1;
        let bonds = shop.fragment(fragment).bonds().iter();
        let bonds = bonds.filter(|bond| shop.bond(**bond).order == BondOrder::Double);
        let mut found: Vec<_> = bonds
            .map(|bond| {
                let mut ends = shop.bond(*bond).ends().map(place);
                ends.sort_unstable();
                ends
            })
            .collect();
        found.sort_unstable();
        found
    }

    /// testConvertSpareValenciesToDoubleBonds of `FragmentTest`
    #[test]
    fn no_atom_waits_afterwards() {
        let all = |count: usize| (1..=count).collect::<Vec<_>>();
        let cases = [
            ("C1CCCCC1", vec![1, 2, 4, 5], 2),
            ("C1CCCC2CCCCC12", all(10), 5),
            ("C12C(CCC1)CCC2", all(8), 4),
        ];
        for (text, waiting, count) in cases {
            let mut shop = Workshop::default();
            let (fragment, atoms) = conjugated(&mut shop, text, &waiting);
            shop.place_double_bonds(fragment, &mut budget()).unwrap();
            assert!(!atoms.iter().any(|atom| shop.is_pending(*atom)), "{text}");
            assert_eq!(doubled(&shop, &atoms, fragment).len(), count, "{text}");
        }
    }

    #[test]
    fn an_odd_ring_uses_its_indicated_hydrogen() {
        let mut shop = Workshop::default();
        let (fragment, atoms) = conjugated(&mut shop, "N1CCCC1", &[1, 2, 3, 4, 5]);
        shop.fragment_mut(fragment).indicated_hydrogens = vec![atoms[1]];
        shop.place_double_bonds(fragment, &mut budget()).unwrap();
        assert_eq!(doubled(&shop, &atoms, fragment), [[1, 5], [3, 4]]);
    }

    #[test]
    fn an_odd_ring_prefers_the_hydrogen_on_nitrogen() {
        let mut shop = Workshop::default();
        let (fragment, atoms) = conjugated(&mut shop, "C1CNCC1", &[1, 2, 3, 4, 5]);
        shop.place_double_bonds(fragment, &mut budget()).unwrap();
        assert_eq!(doubled(&shop, &atoms, fragment), [[1, 2], [4, 5]]);
    }

    /// The rest of a pyridine with a carbonyl group at 4: N1, C2, C3, C5 and C6.
    #[test]
    fn a_left_out_hydrogen_goes_to_nitrogen_when_the_rest_stays_paired() {
        let mut shop = Workshop::default();
        let (fragment, atoms) = conjugated(&mut shop, "N1CCC(=O)CC1", &[1, 2, 3, 6, 7]);
        shop.place_double_bonds(fragment, &mut budget()).unwrap();
        assert_eq!(doubled(&shop, &atoms, fragment), [[2, 3], [4, 5], [6, 7]]);
        // With the carbonyl group at 3, carbon 2 would be left alone.
        let mut shop = Workshop::default();
        let (fragment, atoms) = conjugated(&mut shop, "N1CC(=O)CCC1", &[1, 2, 5, 6, 7]);
        shop.place_double_bonds(fragment, &mut budget()).unwrap();
        assert_eq!(doubled(&shop, &atoms, fragment), [[1, 7], [3, 4], [5, 6]]);
    }

    #[test]
    fn atoms_that_cannot_be_paired_are_refused() {
        // Three arms around one carbon: only one of them finds a partner.
        let mut shop = Workshop::default();
        let (fragment, _) = conjugated(&mut shop, "C(C)(C)C", &[1, 2, 3, 4]);
        shop.place_double_bonds(fragment, &mut budget())
            .unwrap_err();
    }
}
