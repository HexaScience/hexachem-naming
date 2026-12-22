//! Copies of fragments, for multipliers.

use std::collections::BTreeMap;

use super::atoms::{AtomId, BondId, Configuration, DoubleBondSides, Place, WorkAtom};
use super::fragments::{Fragment, FragmentId, OpenEnd};
use super::workshop::{Workshop, broken};
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;

/// What was copied together, with the copy of each.
#[derive(Debug, Default)]
pub(crate) struct Copies {
    atoms: BTreeMap<AtomId, AtomId>,
    fragments: BTreeMap<FragmentId, FragmentId>,
}

impl Copies {
    /// The copy of an atom, or `None` when the atom was not copied.
    pub(crate) fn atom(&self, original: AtomId) -> Option<AtomId> {
        self.atoms.get(&original).copied()
    }

    /// The copy of a fragment, or `None` when the fragment was not copied.
    pub(crate) fn fragment(&self, original: FragmentId) -> Option<FragmentId> {
        self.fragments.get(&original).copied()
    }

    fn get(&self, atom: AtomId) -> Result<AtomId, Refusal> {
        let missing = || broken("a copied part is bound to a part that is not copied");
        self.atom(atom).ok_or_else(missing)
    }

    fn all(&self, atoms: &[AtomId]) -> Result<Vec<AtomId>, Refusal> {
        atoms.iter().map(|atom| self.get(*atom)).collect()
    }
}

impl Workshop {
    /// Copies one fragment, with `primes` more sets of primes on its labels.
    ///
    /// Refused when it is bound to another fragment: use [`Workshop::copy_together`] for both.
    /// `FragmentManager.copyAndRelabelFragment`
    pub(crate) fn copy_fragment(
        &mut self,
        fragment: FragmentId,
        primes: usize,
        budget: &mut Budget,
    ) -> Result<FragmentId, Refusal> {
        let copies = self.copy_together(&[(fragment, primes)], budget)?;
        let missing = || broken("a fragment was not copied");
        copies.fragment(fragment).ok_or_else(missing)
    }

    /// Copies fragments with the bonds between them, each one with its number of sets of primes.
    /// The copies are made in the same order, and each fragment has to be there once.
    ///
    /// One set of primes is as many as the label needs to be new: with `N` and `N'` in the
    /// fragment, the copies are `N''` and `N'''`. Refused when a bond leads to a fragment that is
    /// not in the list, because the copy would lose it.
    pub(crate) fn copy_together(
        &mut self,
        fragments: &[(FragmentId, usize)],
        budget: &mut Budget,
    ) -> Result<Copies, Refusal> {
        let mut copies = Copies::default();
        let mut made = Vec::new();
        for (fragment, primes) in fragments {
            let copy = self.add_fragment(self.fragment(*fragment).kind);
            made.push((*fragment, copy, *primes));
            copies.fragments.insert(*fragment, copy);
            for atom in self.fragment(*fragment).atoms.clone() {
                let (blank, locants) = self.atom_copy(atom, *primes);
                let id = self.add_atom(copy, blank, budget)?;
                for locant in locants {
                    self.add_locant(id, locant);
                }
                copies.atoms.insert(atom, id);
            }
        }
        for (original, copy, primes) in &made {
            self.copy_marks(self.fragment(*original).atoms.clone(), &copies)?;
            self.copy_sites(*original, *copy, *primes, &copies)?;
        }
        let parts = || made.iter().map(|(original, ..)| self.fragment(*original));
        let inner = parts().flat_map(Fragment::bonds).copied();
        let mut bonds: Vec<_> = inner.collect();
        for link in parts().flat_map(Fragment::links) {
            // Both ends of a link know it.
            if !bonds.contains(link) {
                bonds.push(*link);
            }
        }
        for bond in bonds {
            budget.spend(1)?;
            self.copy_bond(bond, &copies)?;
        }
        Ok(copies)
    }

    /// The copy of what an atom has on its own, and its labels with their primes.
    fn atom_copy(&self, id: AtomId, primes: usize) -> (WorkAtom, Vec<Locant>) {
        let atom = self.atom(id);
        let labels = atom.locants.iter();
        let locants = labels.map(|label| self.primed(atom.fragment, label, primes));
        let copy = WorkAtom {
            charge: atom.charge,
            protons: atom.protons,
            isotope: atom.isotope,
            oxidation: atom.oxidation,
            conjugation: atom.conjugation,
            valence: atom.valence,
            hydrogens: atom.hydrogens,
            role: atom.role,
            in_ring: atom.in_ring,
            marks: atom.marks.clone(),
            ..WorkAtom::new(atom.element)
        };
        (copy, locants.collect())
    }

    /// Adds sets of primes to a label of a fragment.
    fn primed(&self, fragment: FragmentId, label: &Locant, sets: usize) -> Locant {
        if sets == 0 {
            return label.clone();
        }
        let own = label.primes();
        let mut highest = own;
        while self
            .atom_at(fragment, &label.with_primes(highest + 1))
            .is_some()
        {
            highest += 1;
        }
        label.with_primes((highest + 1) * sets + own)
    }

    /// Copies what names several atoms: the configurations and the sets of exchangeable atoms.
    fn copy_marks(&mut self, atoms: Vec<AtomId>, copies: &Copies) -> Result<(), Refusal> {
        for atom in atoms {
            let copy = copies.get(atom)?;
            if let Some(old) = self.atom(atom).configuration {
                let mut neighbours = old.neighbours;
                for place in &mut neighbours {
                    if let Place::Atom(neighbour) = place {
                        *neighbour = copies.get(*neighbour)?;
                    }
                }
                self.atom_mut(copy).configuration = Some(Configuration { neighbours, ..old });
            }
            // Each set is copied once, with its first atom.
            if self.alike(atom).first() == Some(&atom) {
                let set = copies.all(self.alike(atom))?;
                self.set_alike(&set);
            }
        }
        Ok(())
    }

    fn copy_sites(
        &mut self,
        original: FragmentId,
        copy: FragmentId,
        primes: usize,
        copies: &Copies,
    ) -> Result<(), Refusal> {
        let old = self.fragment(original);
        let more_primes = |label: &Locant| label.with_primes(label.primes() + primes);
        let ends = old.open_ends.iter().map(|end| {
            Ok(OpenEnd {
                atom: copies.get(end.atom)?,
                locant: end.locant.as_ref().map(more_primes),
                ..*end
            })
        });
        let open_ends = ends.collect::<Result<Vec<_>, Refusal>>()?;
        let acid_sites = copies.all(&old.acid_sites)?;
        let indicated_hydrogens = copies.all(&old.indicated_hydrogens)?;
        let entry = old.entry.map(|atom| copies.get(atom)).transpose()?;
        let new = self.fragment_mut(copy);
        new.open_ends = open_ends;
        new.acid_sites = acid_sites;
        new.indicated_hydrogens = indicated_hydrogens;
        new.entry = entry;
        Ok(())
    }

    fn copy_bond(&mut self, bond: BondId, copies: &Copies) -> Result<(), Refusal> {
        let old = *self.bond(bond);
        let [from, to] = old.ends;
        let copy = self.add_bond(copies.get(from)?, copies.get(to)?, old.order)?;
        self.bond_mut(copy).joins_rings = old.joins_rings;
        if let Some(DoubleBondSides { path, side }) = old.configuration {
            let [first, start, end, last] = path;
            let path = [
                copies.get(first)?,
                copies.get(start)?,
                copies.get(end)?,
                copies.get(last)?,
            ];
            self.bond_mut(copy).configuration = Some(DoubleBondSides { path, side });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::fragments::EndOrigin;
    use super::super::samples::{budget, locant};
    use super::*;
    use crate::molecule::{BondOrder, Side, StereoGroup, Turn};
    use crate::options::Limits;
    use crate::reading::Limit;

    /// `FragmentManagerTest.testCloneFragment`
    #[test]
    fn a_copy_gets_labels_that_the_original_does_not_have() {
        let mut shop = Workshop::default();
        let urea = shop.draw("N C O N", &[(0, 1), (1, 2), (1, 3)]);
        shop.add_locant(urea.atoms[0], locant("N"));
        shop.add_locant(urea.atoms[3], locant("N'"));
        shop.add_locant(urea.atoms[1], locant("1"));
        let copy = shop.copy_fragment(urea.id, 1, &mut budget()).unwrap();
        assert_eq!(shop.fragment(copy).atoms().len(), 4);
        let has = |label| shop.atom_at(copy, &locant(label)).is_some();
        assert!(!has("N") && !has("N'"));
        assert!(has("N''") && has("N'''"));
        assert!(has("1'"));
        let next = shop.copy_fragment(urea.id, 2, &mut budget()).unwrap();
        assert!(shop.atom_at(next, &locant("N''''")).is_some());
        let same = shop.copy_fragment(urea.id, 0, &mut budget()).unwrap();
        assert!(shop.atom_at(same, &locant("N")).is_some());
    }

    #[test]
    fn a_copy_names_its_own_atoms() {
        let mut shop = Workshop::default();
        let old = shop.draw("F C C Cl", &[(0, 1), (1, 2), (2, 3)]);
        let [first, start, end, last] = old.atoms[..] else {
            panic!("four atoms");
        };
        let double = shop.bond_between(start, end).unwrap();
        shop.bond_mut(double).order = BondOrder::Double;
        shop.bond_mut(double).configuration = Some(DoubleBondSides {
            path: [first, start, end, last],
            side: Side::Opposite,
        });
        shop.atom_mut(start).configuration = Some(Configuration {
            neighbours: [
                Place::Atom(first),
                Place::Hydrogen,
                Place::Atom(end),
                Place::LonePair,
            ],
            turn: Turn::Clockwise,
            group: StereoGroup::Racemic(1),
        });
        shop.open(first, BondOrder::Single, EndOrigin::Assumed);
        shop.fragment_mut(old.id).entry = Some(last);
        shop.fragment_mut(old.id).acid_sites = vec![end];
        shop.set_alike(&[first, last]);
        let id = shop.copy_fragment(old.id, 1, &mut budget()).unwrap();
        let copy = shop.fragment(id);
        let [first, start, end, last] = copy.atoms()[..] else {
            panic!("four atoms");
        };
        assert_eq!(copy.entry, Some(last));
        assert_eq!(copy.acid_sites, [end]);
        assert_eq!(copy.open_ends[0].atom, first);
        assert_eq!(shop.alike(first), [first, last]);
        let double = *shop.bond(shop.bond_between(start, end).unwrap());
        let path = double.configuration.unwrap().path;
        assert_eq!(path, [first, start, end, last]);
        assert_eq!(double.order, BondOrder::Double);
        let centre = shop.atom(start).configuration.unwrap();
        assert_eq!(centre.neighbours[0], Place::Atom(first));
        assert_eq!(centre.neighbours[2], Place::Atom(end));
        assert_eq!(centre.group, StereoGroup::Racemic(1));
    }

    #[test]
    fn a_link_is_copied_with_both_fragments_or_not_at_all() {
        let mut shop = Workshop::default();
        let [first, second] = [0, 1].map(|_| shop.chain(1, &[]));
        shop.add_bond(first.atoms[0], second.atoms[0], BondOrder::Double)
            .unwrap();
        shop.copy_fragment(first.id, 0, &mut budget()).unwrap_err();
        let both = [(first.id, 0), (second.id, 0)];
        let copies = shop.copy_together(&both, &mut budget()).unwrap();
        let ends = [&first, &second].map(|part| copies.atom(part.atoms[0]).unwrap());
        let link = shop.bond_between(ends[0], ends[1]).unwrap();
        assert_eq!(shop.bond(link).order, BondOrder::Double);
        let copy = copies.fragment(second.id).unwrap();
        assert_eq!(shop.fragment(copy).links(), [link]);
    }

    #[test]
    fn the_atoms_of_a_copy_are_paid_for() {
        let mut shop = Workshop::default();
        let chain = shop.chain(3, &[]);
        let limits = Limits {
            max_atoms: 2,
            ..Limits::default()
        };
        let copy = shop.copy_fragment(chain.id, 0, &mut Budget::new(&limits));
        assert_eq!(copy, Err(Refusal::LimitReached(Limit::Atoms)));
    }
}
