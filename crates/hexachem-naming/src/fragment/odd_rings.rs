//! The atom without a double bond in a ring system with an odd number of atoms that wait for one.

use std::collections::BTreeSet;

use super::atoms::{AtomId, AtomMark, Conjugation};
use super::double_bonds::FULL_CARBON;
use super::workshop::Workshop;
use crate::budget::Budget;
use crate::molecule::Element;
use crate::reading::Refusal;

const AZOLE_SIZE: usize = 5;
/// The least neighbours in rings of a carbon that belongs to two rings.
const SHARED_CARBON: usize = 3;
const AROMATIC_SIZE: usize = 6;

impl Workshop {
    /// The atoms that wait for a double bond, in the parts that saturated atoms leave of a ring
    /// system. Each part needs an even number. OPSIN counts them all together.
    pub(super) fn pending_parts(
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
    pub(super) fn best_that_leaves_pairs(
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

    /// Whether the name writes an indicated hydrogen in this ring system.
    pub(super) fn has_written_hydrogen(&self, atoms: &[AtomId]) -> bool {
        let mut atoms = atoms.iter().map(|atom| self.atom(*atom));
        atoms.any(|atom| atom.has(AtomMark::IndicatedInName))
    }

    /// The atom without which the others can pair and that no aromatic ring needs, nitrogen
    /// first: C7 in `5-oxo-6H-pyrrolo[3,4-b]pyrazine`, where pyrazine stays whole.
    pub(super) fn best_beside_aromatic_rings(
        &self,
        part: &[AtomId],
        budget: &mut Budget,
    ) -> Result<Option<AtomId>, Refusal> {
        let mut carbon = None;
        for odd in part.iter().copied() {
            budget.spend(u64::try_from(part.len()).unwrap_or(u64::MAX))?;
            let others = part.iter().copied().filter(|atom| *atom != odd);
            if self.is_in_waiting_ring(odd, budget)? || !self.can_pair(others) {
                continue;
            }
            if self.atom(odd).element == Element::NITROGEN {
                return Ok(Some(odd));
            }
            carbon = carbon.or(Some(odd));
        }
        Ok(carbon)
    }

    /// Whether an atom belongs to a ring of six atoms that all wait for a double bond.
    fn is_in_waiting_ring(&self, atom: AtomId, budget: &mut Budget) -> Result<bool, Refusal> {
        let mut paths = vec![vec![atom]];
        while let Some(path) = paths.pop() {
            budget.spend(1)?;
            let Some(last) = path.last() else {
                continue;
            };
            let next = self.partners(*last);
            if path.len() == AROMATIC_SIZE {
                if next.contains(&atom) {
                    return Ok(true);
                }
                continue;
            }
            for other in next.into_iter().filter(|other| !path.contains(other)) {
                let mut longer = path.clone();
                longer.push(other);
                paths.push(longer);
            }
        }
        Ok(false)
    }

    /// The atoms that the double bonds left alone, when `hydro` in the name counts fewer hydrogens
    /// than they need: `3,3-dimethyldihydrofuran` has four.
    ///
    /// A `hydro` at an atom that two groups have filled is about one of them. When the atoms beside
    /// the oxo groups are odd in number, they need one hydrogen that many names leave out, as
    /// `3,4-dihydrochromene` and `tetrahydropyridin-2-one`.
    pub(super) fn more_than_written(&self, atoms: &[AtomId], alone: Vec<AtomId>) -> Vec<AtomId> {
        let has_hydro = |atom: &AtomId| {
            let atom = self.atom(*atom);
            atom.has(AtomMark::HydroAtPosition) || atom.has(AtomMark::HydroSomewhere)
        };
        if !atoms.iter().any(has_hydro) {
            return Vec::new();
        }
        let is_full = |atom: &&AtomId| {
            self.atom(**atom).element == Element::CARBON
                && self.neighbours(**atom).count() == FULL_CARBON
        };
        let unused = atoms.iter().filter(|atom| has_hydro(atom));
        let unused = unused.filter(is_full).count();
        let is_conjugated = |atom: &AtomId| {
            has_hydro(atom)
                || self.atom(*atom).has(AtomMark::IndicatedInName)
                || self.atom(*atom).has(AtomMark::Conjugated)
        };
        let waiting = atoms.iter().copied().filter(is_conjugated);
        let waiting = waiting.filter(|atom| {
            self.can_have_double_bond_in_ring(*atom) && !self.has_double_bond_outwards(*atom)
        });
        let is_odd = waiting.count() % 2 == 1;
        // `trihydrofuran-2-yl`: an odd number without positions does not count the hydrogen that
        // the free valence has taken.
        let spread = atoms
            .iter()
            .filter(|atom| self.atom(**atom).has(AtomMark::HydroSomewhere));
        let is_uneven = spread.count() % 2 == 1;
        let left_out = usize::from((is_odd || is_uneven) && !self.has_written_hydrogen(atoms));
        let mut extra = alone;
        extra.retain(|atom| {
            let mut around = self.neighbours_in_system(*atom);
            self.can_have_double_bond_in_ring(*atom)
                && !around.any(|other| self.has_double_bond_outwards(other))
        });
        if extra.len() > unused + left_out {
            extra
        } else {
            Vec::new()
        }
    }

    /// Whether an atom has a double bond in its ring when the ring has as many as it can. The
    /// carbon between the oxygens of 1,3-dioxole has none.
    fn can_have_double_bond_in_ring(&self, atom: AtomId) -> bool {
        let is_open = |id: AtomId| {
            let data = self.atom(id);
            let bonds = self.neighbours_inside(id).count();
            let is_kind = if data.element == Element::CARBON {
                true
            } else if data.element.is_chalcogen() {
                data.charge > 0 && self.neighbours(id).count() < SHARED_CARBON
            } else {
                bonds < SHARED_CARBON
            };
            data.in_ring && is_kind
        };
        is_open(atom) && self.neighbours_in_system(atom).any(is_open)
    }

    /// `4-quinolone` is quinolin-4(1H)-one: the hydrogen that the name leaves out goes to a ring
    /// nitrogen when every other atom keeps its double bond. OPSIN takes the carbon at 3, because
    /// it has one partner only.
    ///
    /// This is about the oxygen of such a name, and about azoles. Another ring that is odd by
    /// itself, as phthaloperine, or by a group such as in 4a-chlorocinnoline has no usual place for
    /// the hydrogen.
    pub(super) fn nitrogens_without_double_bond(
        &self,
        atoms: &[AtomId],
        part: &[AtomId],
    ) -> Vec<AtomId> {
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
    pub(super) fn is_azole(&self, atoms: &[AtomId]) -> bool {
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
    pub(super) fn is_full_shared_atom(&self, atom: AtomId) -> bool {
        let in_rings = self
            .neighbours(atom)
            .filter(|other| self.atom(*other).in_ring);
        self.atom(atom).element == Element::CARBON
            && self.neighbours(atom).count() == FULL_CARBON
            && in_rings.count() >= SHARED_CARBON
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
}
