//! Places the double bonds that the atoms of conjugated rings wait for.

use std::collections::BTreeSet;

use super::atoms::{AtomId, AtomMark, AtomRole, Conjugation, WorkAtom};
use super::fragments::FragmentId;
use super::valence::{BondsCounted, pairs};
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

/// The neighbours of a carbon without hydrogen or double bonds.
pub(super) const FULL_CARBON: usize = 4;
/// The neighbours of a nitrogen without hydrogen or double bonds.
const FULL_NITROGEN: usize = 3;

/// What the name leaves open when the double bonds of a ring are placed.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Choices {
    /// Atoms that got a hydrogen that the name does not decide.
    pub(crate) hydrogens: Vec<AtomId>,
    /// Nitrogens that got a hydrogen by custom, as in `pyridin-4-one`.
    pub(crate) by_custom: Vec<AtomId>,
    /// Atoms with a double bond in the table that lost it to a second group, as C6 of
    /// `isoguanosin-6-ol`.
    pub(crate) crowded: Vec<AtomId>,
}

impl Workshop {
    pub(crate) fn is_pending(&self, atom: AtomId) -> bool {
        self.atom(atom).conjugation == Conjugation::Pending
    }

    /// Joins the atoms that wait for a double bond in pairs. The choice follows the order of the
    /// atoms, and is the one of OPSIN. `convertSpareValenciesToDoubleBonds`
    ///
    /// Refused when an atom is left without a partner.
    pub(crate) fn place_double_bonds(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<Choices, Refusal> {
        let atoms = self.fragment(fragment).atoms().to_vec();
        budget.spend(u64::try_from(atoms.len()).unwrap_or(u64::MAX))?;
        let mut choices = Choices::default();
        for atom in &atoms {
            let was_pending = self.is_pending(*atom);
            if was_pending {
                self.atom_mut(*atom).marks.push(AtomMark::Conjugated);
            }
            self.settle_conjugation(*atom, BondsCounted::All)?;
            if was_pending && self.has_second_group(*atom) {
                choices.crowded.push(*atom);
            }
        }
        let mut alone = Vec::new();
        for atom in &atoms {
            if self.is_pending(*atom) && self.partners(*atom).is_empty() {
                self.atom_mut(*atom).conjugation = Conjugation::None;
                alone.push(*atom);
                if self.is_left_alone(*atom) {
                    choices.hydrogens.push(*atom);
                }
            }
        }
        if self.moved_hydrogens(&atoms) == choices.hydrogens.len()
            || choices.hydrogens.len() == 1 && self.is_spread_with_hydrogen(&atoms)
        {
            choices.hydrogens.clear();
        }
        if choices.hydrogens.is_empty() {
            choices.hydrogens = self.more_than_written(&atoms, alone);
        }
        for system in self.systems(fragment, atoms, budget)? {
            self.place_in_system(fragment, &system, &mut choices, budget)?;
        }
        Ok(choices)
    }

    /// Whether a carbon has a group from the table of its ring, and another one from the name.
    fn has_second_group(&self, atom: AtomId) -> bool {
        let data = self.atom(atom);
        let is_full = data.element == Element::CARBON
            && data.in_ring
            && self.neighbours(atom).count() == FULL_CARBON;
        let beside = || {
            let around = self.neighbours(atom).map(|other| self.atom(other));
            around.filter(|other| !other.in_ring || other.fragment() != data.fragment())
        };
        let is_own =
            |other: &&WorkAtom| other.fragment() == data.fragment() && other.role == AtomRole::Main;
        is_full && beside().count() == 2 && beside().filter(is_own).count() == 1
    }

    /// The hydrogens that a name gives to a carbon of two or three rings that a group has filled.
    /// Lexichem writes `6a,6b,12a-trimethyl-6,6a,7-trihydropicene`: 6a has no hydrogen, and 12b,
    /// which the double bonds leave alone, has one that the name does not list. The groups at 6b
    /// and 12a show that a filled carbon needs none in such a name.
    fn moved_hydrogens(&self, atoms: &[AtomId]) -> usize {
        let is_listed = |atom: &AtomId| self.atom(*atom).has(AtomMark::HydroAtPosition);
        let filled = atoms.iter().copied();
        let filled = filled.filter(|atom| self.is_full_shared_atom(*atom));
        let (listed, others): (Vec<_>, Vec<_>) = filled.partition(is_listed);
        if others.is_empty() { 0 } else { listed.len() }
    }

    /// Whether a prefix without positions gave hydrogens to these atoms. They went to the atoms in
    /// order, and the atom that is left at the end gets the one that the name need not count, as in
    /// `octahydro-1H-naphtho[1,8a-c:4,5-b'c']difuran-5(8H)-one`. Another choice among them has its
    /// doubt from there.
    fn is_spread_with_hydrogen(&self, atoms: &[AtomId]) -> bool {
        let mut atoms = atoms.iter().map(|atom| self.atom(*atom));
        atoms.any(|atom| atom.has(AtomMark::HydroSomewhere))
    }

    /// Whether an atom lost its partner to a group, as C2 of `3-methylthiazole`. The hydrogen that
    /// it gets is in no part of the name, and thiazolium may be meant. Beside an oxo group, as in
    /// barbituric acid, beside another double bond that leaves the ring, or between two oxygens, as
    /// in 1,3-dioxole, there is nothing else to mean.
    fn is_left_alone(&self, atom: AtomId) -> bool {
        // The two hydrogens of C3 in `3,4-dihydrochromene` are no such group, and a group at 3 has
        // the place of one of them. The one of `3H-1,3-oxazole` is, because the ring needs none.
        let is_filled = |other: AtomId| {
            let data = self.atom(other);
            let full = if data.element == Element::CARBON {
                FULL_CARBON
            } else {
                FULL_NITROGEN
            };
            // A free valence is a group too, as in `thiazol-3-yl` and `thiazol-4-ylidene`.
            let ends = usize::try_from(self.open_order(other)).unwrap_or(0);
            let has_group = self.neighbours(other).count() + ends >= full
                || self.has_double_bond_outwards(other)
                || self
                    .fragment(data.fragment())
                    .indicated_hydrogens
                    .contains(&other);
            let has_hydro =
                data.has(AtomMark::HydroAtPosition) || data.has(AtomMark::HydroSomewhere);
            data.in_ring && !data.element.is_chalcogen() && has_group && !has_hydro
        };
        let mut around = self.neighbours_in_system(atom);
        around.any(is_filled)
            && !self.neighbours_in_system(atom).any(|other| {
                self.atom(other).element == Element::CARBON && self.has_double_bond_outwards(other)
            })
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

    fn place_in_system(
        &mut self,
        fragment: FragmentId,
        atoms: &[AtomId],
        choices: &mut Choices,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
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
                    choices.hydrogens.extend(odd);
                } else if self.is_azole(atoms) {
                    // Its hydrogen can only be on nitrogen.
                } else if self.has_written_hydrogen(atoms) {
                    // `5-oxo-6H-pyrrolo[3,4-b]pyrazine`: a name that writes one hydrogen would
                    // write the other one too, so no custom decides.
                    odd = self.best_beside_aromatic_rings(&part, budget)?.or(odd);
                    choices.hydrogens.extend(odd);
                } else {
                    choices.by_custom.extend(odd);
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
        Ok(())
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
    pub(super) fn partners(&self, atom: AtomId) -> Vec<AtomId> {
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

    /// Whether an atom of a ring has a double bond to an atom beside the ring, or the free valence for
    /// one.
    pub(super) fn has_double_bond_outwards(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        let mut bonds = atom.bonds().iter().map(|bond| self.bond(*bond));
        let is_outside = |other: &WorkAtom| !other.in_ring || other.fragment() != atom.fragment();
        let has_free = self.open_order(id) == pairs(BondOrder::Double);
        has_free
            || bonds.any(|bond| {
                bond.order == BondOrder::Double && is_outside(self.atom(bond.other_end(id)))
            })
    }

    /// Whether a carbon of a ring has an oxo group, or one of its kin with sulfur or nitrogen.
    pub(super) fn has_oxo(&self, atom: AtomId) -> bool {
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
