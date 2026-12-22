//! The double and triple bonds of `en` and `yn`.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::doubt::are_bonds_alike;
use crate::draft::open_ends::is_chain_stem;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, AtomMark, AtomRole, BondId, Conjugation, Valence};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::valence::pairs;
use crate::fragment::valence_table::{highest_valence, ring_valence};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::groups::GroupSubkind;

/// Whether a new double bond may stand beside another one, as in `allene`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Neighbouring {
    Allowed,
    Avoided,
}

impl Draft {
    /// Raises the bond at a position: `2` for the bond from 2 to 3, `4(10)` for any other.
    pub(crate) fn unsaturate_at(
        &mut self,
        fragment: FragmentId,
        locant: &Locant,
        order: BondOrder,
    ) -> Result<(), Refusal> {
        let ends = if let Some([from, to]) = locant.bond_ends() {
            let from = self.atom_at(fragment, &from)?;
            Some((from, self.atom_at(fragment, &to)?))
        } else {
            let from = self.atom_at(fragment, locant)?;
            let next = self.workshop.next_atom(fragment, from);
            next.map(|to| (from, to))
        };
        let bond = ends.and_then(|(from, to)| self.workshop.bond_between(from, to));
        let title = || self.title_of(fragment);
        let Some(bond) = bond else {
            let reason = format!("{} has no bond at {locant} to raise", title());
            return Err(refused(reason));
        };
        if self.workshop.bond(bond).order != BondOrder::Single {
            let reason = format!("the bond at {locant} of {} is raised twice", title());
            return Err(refused(reason));
        }
        self.workshop.bond_mut(bond).order = order;
        Ok(())
    }

    /// Raises bonds for which the name gives no position, the triple ones first.
    /// `StructureBuildingMethods.unsaturateBonds`
    pub(crate) fn unsaturate(
        &mut self,
        fragment: FragmentId,
        orders: &[BondOrder],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for order in [BondOrder::Triple, BondOrder::Double] {
            let count = orders.iter().filter(|other| **other == order).count();
            if count > 0 {
                self.raise_bonds(fragment, order, count, budget)?;
            }
        }
        Ok(())
    }

    fn raise_bonds(
        &mut self,
        fragment: FragmentId,
        order: BondOrder,
        count: usize,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let shop = &self.workshop;
        budget.spend(
            shop.fragment(fragment)
                .atoms()
                .len()
                .try_into()
                .unwrap_or(0),
        )?;
        let none = BTreeSet::new();
        let mut bonds = shop.raisable_bonds(fragment, order, Neighbouring::Avoided, &none);
        let mut others = Vec::new();
        if bonds.len() < count {
            bonds = shop.raisable_bonds(fragment, order, Neighbouring::Allowed, &none);
        } else {
            let taken = bonds.iter().copied().collect();
            others = shop.raisable_bonds(fragment, order, Neighbouring::Avoided, &taken);
        }
        if bonds.len() < count {
            let title = self.title_of(fragment);
            return Err(refused(format!("{title} has too few bonds to raise")));
        }
        // `oxazoline` means the lowest position, and `cyclohexene` has one meaning.
        let kind = shop.fragment(fragment).kind;
        let is_hantzsch_widman =
            matches!(kind, FragmentKind::Group(_, GroupSubkind::HantzschWidman));
        let is_usual = is_hantzsch_widman
            || count == 1
                && bonds
                    .first()
                    .is_some_and(|bond| shop.starts_ring(fragment, *bond));
        if bonds.len() > count && !is_usual {
            let is_sure = if others.len() >= count {
                let all = [bonds.as_slice(), &others].concat();
                count == 1 && are_bonds_alike(shop, &all, budget)?
            } else {
                (count == 1 || count + 1 == bonds.len()) && are_bonds_alike(shop, &bonds, budget)?
            };
            if !is_sure {
                self.doubt(format!("the raised bonds of {}", self.title_of(fragment)));
            }
        }
        for bond in bonds.iter().take(count) {
            self.workshop.bond_mut(*bond).order = order;
        }
        Ok(())
    }
}

impl Workshop {
    /// The atom that a double bond at `from` goes to: the one with the next number, 1 after the
    /// last number of a ring, or the next atom of a group without numbers.
    /// `FragmentTools.unsaturate`
    fn next_atom(&self, fragment: FragmentId, from: AtomId) -> Option<AtomId> {
        let is_joined = |to: &AtomId| self.bond_between(from, *to).is_some();
        let first = self.atom(from).locants().first();
        let number = first.and_then(|locant| {
            let number = locant.base().parse::<u32>().ok()?;
            Some((number, locant.primes()))
        });
        let Some((number, primes)) = number else {
            let mut atoms = self.fragment(fragment).atoms().iter().copied();
            atoms.find(|atom| *atom == from)?;
            return atoms.next().filter(is_joined);
        };
        let at = |number: u32| {
            let locant = Locant::from_normal(&number.to_string()).with_primes(primes);
            self.atom_at(fragment, &locant)
        };
        match at(number.checked_add(1)?) {
            Some(next) => Some(next),
            // `cyclohexan-6-ene`
            None => at(1).filter(|_| self.atom(from).in_ring),
        }
        .filter(is_joined)
    }

    /// Whether a bond of a ring such as `cyclohexan` starts at its first atom.
    /// `StructureBuildingMethods.isCycloAlkaneSpecialCase`
    fn starts_ring(&self, fragment: FragmentId, bond: BondId) -> bool {
        let data = self.fragment(fragment);
        let ends = self.bond(bond).ends();
        is_chain_stem(data.kind)
            && ends.iter().all(|atom| self.atom(*atom).in_ring)
            && ends.iter().any(|atom| Some(*atom) == data.first_atom())
    }

    /// The bonds that can be raised together. `StructureBuildingMethods.findBondsToUnSaturate`
    pub(crate) fn raisable_bonds(
        &self,
        fragment: FragmentId,
        order: BondOrder,
        neighbouring: Neighbouring,
        left_out: &BTreeSet<BondId>,
    ) -> Vec<BondId> {
        let mut raised = Vec::new();
        for atom in self.fragment(fragment).atoms() {
            if !self.can_raise(*atom, order, neighbouring, &raised) {
                continue;
            }
            let bond = self.atom(*atom).bonds().iter().find(|bond| {
                let other = self.bond(**bond).other_end(*atom);
                self.bond(**bond).order == BondOrder::Single
                    && !raised.contains(*bond)
                    && !left_out.contains(*bond)
                    && self.atom(other).fragment() == fragment
                    && self.can_raise(other, order, neighbouring, &raised)
            });
            raised.extend(bond);
        }
        raised
    }

    /// Whether one bond of this atom can be raised beside those that are.
    fn can_raise(
        &self,
        id: AtomId,
        order: BondOrder,
        neighbouring: Neighbouring,
        raised: &[BondId],
    ) -> bool {
        let atom = self.atom(id);
        if atom.conjugation == Conjugation::Pending
            || atom.role == AtomRole::Suffix
            || atom.has(AtomMark::Aldehyde)
        {
            return false;
        }
        let mut sum = 0;
        for bond in atom.bonds() {
            let is_raised = raised.contains(bond);
            let current = self.bond(*bond).order;
            let is_multiple = is_raised || current != BondOrder::Single;
            if is_multiple && neighbouring == Neighbouring::Avoided {
                return false;
            }
            sum += pairs(if is_raised { order } else { current });
        }
        let limit = self.usual_limit(id);
        limit.is_none_or(|limit| sum + pairs(order) - 1 + self.open_order(id) <= limit)
    }

    /// `StructureBuildingMethods.getLambdaValencyOrHwValencyOrMaxValIfCharged`
    fn usual_limit(&self, id: AtomId) -> Option<i32> {
        let atom = self.atom(id);
        if let Valence::Exactly(valence) = atom.valence {
            return Some(i32::from(valence) + i32::from(atom.protons));
        }
        let element = atom.element.known()?;
        let limit = if atom.charge == 0 {
            ring_valence(element)
        } else {
            highest_valence(element, atom.charge)
        };
        limit.map(i32::from)
    }
}
