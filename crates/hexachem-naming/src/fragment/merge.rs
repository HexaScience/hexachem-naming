//! Ways to put fragments together and to throw them away.

use std::mem;

use super::atoms::{AtomId, BondId};
use super::fragments::{Fragment, FragmentId, FragmentKind};
use super::workshop::{Workshop, broken};
use crate::molecule::BondOrder;
use crate::reading::Refusal;

impl Workshop {
    /// Moves all atoms of `child` to the end of `parent`, with their bonds, their labels, their
    /// open ends and their acid sites. When both have the same label, it now means the atom of the
    /// child. The entry, the indicated hydrogens and the kind of the child are lost.
    /// `FragmentManager.incorporateFragment`
    pub(crate) fn absorb(&mut self, child: FragmentId, parent: FragmentId) -> Result<(), Refusal> {
        if child == parent || self.fragment(child).removed || self.fragment(parent).removed {
            return Err(broken("two fragments are needed to merge them"));
        }
        let gone = self.take_fragment(child);
        for atom in &gone.atoms {
            self.atom_mut(*atom).fragment = parent;
        }
        let [inner, outer] = self.split_links(&gone.links);
        let target = self.fragment_mut(parent);
        for atom in &gone.atoms {
            target.atoms.push(*atom);
        }
        target.bonds.extend(gone.bonds);
        target.links.retain(|link| !inner.contains(link));
        target.bonds.extend(inner);
        target.links.extend(outer);
        target.open_ends.extend(gone.open_ends);
        target.acid_sites.extend(gone.acid_sites);
        self.index_locants(parent, &gone.atoms);
        Ok(())
    }

    /// Merges the fragment of `from` into the fragment of `to`, and joins the two atoms.
    pub(crate) fn absorb_with_bond(
        &mut self,
        from: AtomId,
        to: AtomId,
        order: BondOrder,
    ) -> Result<BondId, Refusal> {
        self.absorb(self.atom(from).fragment, self.atom(to).fragment)?;
        self.add_bond(from, to, order)
    }

    /// Merges every fragment into a new one, the oldest first. `FragmentManager.getUnifiedFragment`
    pub(crate) fn absorb_all(&mut self) -> FragmentId {
        let parts: Vec<_> = self.fragments().collect();
        let whole = self.add_fragment(FragmentKind::Other);
        let mut all = Fragment::new(FragmentKind::Other);
        for part in parts {
            let mut gone = self.take_fragment(part);
            all.atoms.append(&mut gone.atoms);
            all.bonds.append(&mut gone.bonds);
            // Both ends of a link know it. It comes in with the first one.
            gone.links.retain(|link| !all.links.contains(link));
            all.bonds.extend(&gone.links);
            all.links.append(&mut gone.links);
            all.open_ends.append(&mut gone.open_ends);
            all.acid_sites.append(&mut gone.acid_sites);
        }
        all.links.clear();
        for atom in &all.atoms {
            self.atom_mut(*atom).fragment = whole;
        }
        let atoms = all.atoms.clone();
        *self.fragment_mut(whole) = all;
        self.index_locants(whole, &atoms);
        whole
    }

    /// Throws a fragment away. The atoms of other fragments lose their bonds to it.
    ///
    /// The atoms are removed too. OPSIN leaves them their bonds, and an atom that stays behind can
    /// then count a bond to nothing.
    pub(crate) fn remove_fragment(&mut self, fragment: FragmentId) {
        for link in self.fragment(fragment).links.clone() {
            self.remove_bond(link);
        }
        self.fragment_mut(fragment).removed = true;
        for atom in self.fragment(fragment).atoms.clone() {
            self.leave_alike(atom);
            self.atom_mut(atom).removed = true;
        }
    }

    /// The sum of all charges. `FragmentManager.getOverallCharge`
    pub(crate) fn total_charge(&self) -> i32 {
        self.fragments().map(|part| self.charge_of(part)).sum()
    }

    /// The sum of the charges in a fragment.
    pub(crate) fn charge_of(&self, fragment: FragmentId) -> i32 {
        let atoms = self.fragment(fragment).atoms.iter();
        atoms.map(|atom| i32::from(self.atom(*atom).charge)).sum()
    }

    /// Empties a fragment and gives what it had.
    fn take_fragment(&mut self, fragment: FragmentId) -> Fragment {
        let mut empty = Fragment::new(self.fragment(fragment).kind);
        empty.removed = true;
        mem::replace(self.fragment_mut(fragment), empty)
    }

    /// The links that are now inside one fragment, then the others.
    fn split_links(&self, links: &[BondId]) -> [Vec<BondId>; 2] {
        let (inner, outer) = links.iter().partition(|link| {
            let [from, to] = self.bond(**link).ends;
            self.atom(from).fragment == self.atom(to).fragment
        });
        [inner, outer]
    }
}

#[cfg(test)]
mod tests {
    use super::super::atoms::WorkElement;
    use super::super::fragments::EndOrigin;
    use super::super::samples::locant;
    use super::*;

    fn counts(shop: &Workshop, fragment: FragmentId) -> [usize; 3] {
        let fragment = shop.fragment(fragment);
        [
            fragment.atoms().len(),
            fragment.bonds().len(),
            fragment.links().len(),
        ]
    }

    /// `FragmentTest.testImportFrag`
    #[test]
    fn a_child_adds_its_atoms_and_bonds() {
        let mut shop = Workshop::default();
        let [parent, child] = [0, 1].map(|_| shop.chain(2, &[]));
        shop.absorb(child.id, parent.id).unwrap();
        assert_eq!(counts(&shop, parent.id), [4, 2, 0]);
        let atoms = [parent.atoms, child.atoms].concat();
        assert_eq!(shop.fragment(parent.id).atoms(), atoms);
        assert_eq!(shop.atom(atoms[3]).fragment(), parent.id);
        assert!(shop.fragments().eq([parent.id]));
        shop.absorb(child.id, parent.id).unwrap_err();
        shop.absorb(parent.id, parent.id).unwrap_err();
    }

    /// `FragmentTest.testImportFragWithIntraFragBonds1`
    #[test]
    fn a_link_between_parent_and_child_becomes_a_bond() {
        let mut shop = Workshop::default();
        let [parent, child] = [0, 1].map(|_| shop.chain(1, &[]));
        shop.add_bond(parent.atoms[0], child.atoms[0], BondOrder::Single)
            .unwrap();
        assert_eq!(counts(&shop, parent.id), [1, 0, 1]);
        assert_eq!(counts(&shop, child.id), [1, 0, 1]);
        shop.absorb(child.id, parent.id).unwrap();
        assert_eq!(counts(&shop, parent.id), [2, 1, 0]);
        assert_eq!(counts(&shop, child.id), [0, 0, 0]);
    }

    /// `FragmentTest.testImportFragWithIntraFragBonds2`
    #[test]
    fn a_link_to_a_third_fragment_moves_to_the_parent() {
        let mut shop = Workshop::default();
        let [parent, child, third] = [0, 1, 2].map(|_| shop.chain(1, &[]));
        let link = shop
            .add_bond(child.atoms[0], third.atoms[0], BondOrder::Single)
            .unwrap();
        shop.absorb(child.id, parent.id).unwrap();
        assert_eq!(shop.fragment(parent.id).bonds(), []);
        assert_eq!(shop.fragment(parent.id).links(), [link]);
        assert_eq!(shop.fragment(third.id).links(), [link]);
    }

    #[test]
    fn a_child_brings_its_labels_and_ends_and_not_its_entry() {
        let mut shop = Workshop::default();
        let [parent, child] = [0, 1].map(|_| shop.chain(1, &[]));
        let [old, new] = [parent.atoms[0], child.atoms[0]];
        shop.add_locant(old, locant("N"));
        shop.add_locant(new, locant("N"));
        for atom in [old, new] {
            shop.open(atom, BondOrder::Single, EndOrigin::Named);
        }
        shop.fragment_mut(child.id).acid_sites = vec![new];
        shop.fragment_mut(child.id).entry = Some(new);
        let bond = shop.absorb_with_bond(new, old, BondOrder::Double).unwrap();
        assert_eq!(shop.bond(bond).ends(), [new, old]);
        assert_eq!(shop.atom_at(parent.id, &locant("N")), Some(new));
        let merged = shop.fragment(parent.id);
        assert!(merged.open_ends.iter().map(|end| end.atom).eq([old, new]));
        assert_eq!(merged.acid_sites, [new]);
        assert_eq!(merged.entry, None);
        assert_eq!(merged.bonds(), [bond]);
    }

    /// `FragmentManagerTest.testGetUnifiedFrags`
    #[test]
    fn all_fragments_become_one() {
        let mut shop = Workshop::default();
        let first = shop.chain(2, &[]);
        let second = shop.draw("C N C", &[(0, 1), (1, 2)]);
        shop.add_locant(second.atoms[1], locant("N"));
        shop.add_bond(first.atoms[0], second.atoms[0], BondOrder::Single)
            .unwrap();
        let whole = shop.absorb_all();
        assert_eq!(counts(&shop, whole), [5, 4, 0]);
        assert!(shop.fragments().eq([whole]));
        assert_eq!(shop.atom_at(whole, &locant("N")), Some(second.atoms[1]));
        assert_eq!(shop.neighbours_inside(first.atoms[0]).count(), 2);
    }

    #[test]
    fn a_fragment_that_is_thrown_away_frees_its_neighbours() {
        let mut shop = Workshop::default();
        let kept = shop.chain(1, &[]);
        let gone = shop.draw("O", &[]);
        shop.atom_mut(gone.atoms[0]).charge = -1;
        shop.atom_mut(kept.atoms[0]).charge = 2;
        shop.add_bond(kept.atoms[0], gone.atoms[0], BondOrder::Single)
            .unwrap();
        assert_eq!(shop.total_charge(), 1);
        shop.remove_fragment(gone.id);
        assert_eq!(shop.total_charge(), 2);
        assert_eq!(counts(&shop, kept.id), [1, 0, 0]);
        assert_eq!(shop.bond_sum(kept.atoms[0]), 0);
        assert!(!shop.holds(gone.atoms[0]));
        assert_ne!(shop.atom(gone.atoms[0]).element, WorkElement::Any);
        assert!(shop.fragments().eq([kept.id]));
    }
}
