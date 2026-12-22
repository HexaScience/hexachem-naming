//! Places the double bonds that the atoms of conjugated rings wait for.

use super::atoms::{AtomId, Conjugation};
use super::fragments::FragmentId;
use super::valence::BondsCounted;
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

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
    ) -> Result<(), Refusal> {
        let atoms = self.fragment(fragment).atoms().to_vec();
        let pass = u64::try_from(atoms.len()).unwrap_or(u64::MAX);
        budget.spend(pass)?;
        for atom in &atoms {
            self.settle_conjugation(*atom, BondsCounted::All)?;
        }
        for atom in &atoms {
            if self.is_pending(*atom) && self.partners(*atom).is_empty() {
                self.atom_mut(*atom).conjugation = Conjugation::None;
            }
        }
        let hydrogen = self.use_indicated_hydrogens(fragment);
        let count = atoms.iter().filter(|atom| self.is_pending(**atom)).count();
        if count % 2 == 1 {
            let odd = hydrogen.or_else(|| self.best_without_double_bond(&atoms));
            let odd = odd.ok_or_else(|| broken("no atom of a ring can take a hydrogen"))?;
            self.atom_mut(odd).conjugation = Conjugation::None;
        }
        while atoms.iter().any(|atom| self.is_pending(*atom)) {
            budget.spend(pass)?;
            self.place_some(&atoms)?;
        }
        Ok(())
    }

    /// The neighbours in the fragment that wait for a double bond too.
    fn partners(&self, atom: AtomId) -> Vec<AtomId> {
        let inside = self.neighbours_inside(atom);
        inside.filter(|other| self.is_pending(*other)).collect()
    }

    /// Several atoms with an indicated hydrogen lose their double bond. The only one is returned:
    /// it loses its double bond when the number of atoms is odd, as in pyrrole.
    fn use_indicated_hydrogens(&mut self, fragment: FragmentId) -> Option<AtomId> {
        let all = self.fragment(fragment).indicated_hydrogens.clone();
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

    /// `findBestAtomToRemoveSpareValencyFrom`
    fn best_without_double_bond(&self, atoms: &[AtomId]) -> Option<AtomId> {
        let waiting = || atoms.iter().copied().filter(|atom| self.is_pending(*atom));
        let degree = |atom: AtomId| self.neighbours_inside(atom).count();
        let at_an_end = waiting().find(|atom| self.partners(*atom).len() == 1);
        // As the atom 10 of phenoxazine.
        let between_fused_atoms = || {
            waiting().find(|atom| {
                degree(*atom) == 2
                    && self
                        .neighbours_inside(*atom)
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
    /// at an atom that belongs to one ring only, or else the first one.
    fn place_some(&mut self, atoms: &[AtomId]) -> Result<(), Refusal> {
        let mut found = false;
        for atom in atoms {
            if self.is_pending(*atom)
                && let [only] = self.partners(*atom)[..]
            {
                self.join_pair(*atom, only)?;
                found = true;
            }
        }
        if found {
            return Ok(());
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
        let (atom, partner) =
            pair.ok_or_else(|| broken("the double bonds of a ring find no place"))?;
        self.join_pair(atom, partner)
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

    #[test]
    fn atoms_that_cannot_be_paired_are_refused() {
        // Three arms around one carbon: only one of them finds a partner.
        let mut shop = Workshop::default();
        let (fragment, _) = conjugated(&mut shop, "C(C)(C)C", &[1, 2, 3, 4]);
        shop.place_double_bonds(fragment, &mut budget())
            .unwrap_err();
    }
}
