//! Turns a single bond of a chain or a ring into a double or a triple one.

use super::atoms::{AtomId, BondId};
use super::workshop::{Workshop, broken};
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

impl Workshop {
    /// Raises the bond from an atom to the next position: from 2 to 3, and from the last one of a
    /// ring back to 1. From an atom without a plain number, the bond to the next atom of the
    /// fragment. `FragmentTools.unsaturate`
    pub(crate) fn raise_next_bond(
        &mut self,
        from: AtomId,
        order: BondOrder,
    ) -> Result<BondId, Refusal> {
        let fragment = self.atom(from).fragment();
        let label = self.atom(from).locants().first().cloned();
        let number = label.as_ref().and_then(|label| {
            let number = label.base().parse::<usize>().ok()?;
            Some((number, label.primes()))
        });
        let to = if let Some((number, primes)) = number {
            let at = |number: usize| {
                let label = Locant::from_normal(&number.to_string()).with_primes(primes);
                self.atom_at(fragment, &label)
            };
            let next = at(number.saturating_add(1));
            // `cyclohexan-6-ene` is accepted, and `butan-4-ene` is not.
            next.or_else(|| self.atom(from).in_ring.then(|| at(1))?)
        } else {
            let atoms = self.fragment(fragment).atoms();
            let mut behind = atoms.iter().skip_while(|atom| **atom != from);
            behind.nth(1).copied()
        };
        let bond = to.and_then(|to| self.bond_between(from, to));
        let bond = bond.ok_or_else(|| {
            let place = label.map_or_else(String::new, |label| format!(" from position {label}"));
            broken(&format!("there is no bond to make double or triple{place}"))
        })?;
        self.raise_bond(bond, order)?;
        Ok(bond)
    }

    /// Raises the bond between two atoms, as in `bicyclo[4.4.0]dec-1(6)-ene`.
    pub(crate) fn raise_bond_between(
        &mut self,
        from: AtomId,
        to: AtomId,
        order: BondOrder,
    ) -> Result<BondId, Refusal> {
        let bond = self.bond_between(from, to);
        let bond = bond.ok_or_else(|| broken("a double bond is named between two loose atoms"))?;
        self.raise_bond(bond, order)?;
        Ok(bond)
    }

    fn raise_bond(&mut self, bond: BondId, order: BondOrder) -> Result<(), Refusal> {
        let bond = self.bond_mut(bond);
        if bond.order != BondOrder::Single {
            return Err(broken("a bond is made double or triple twice"));
        }
        bond.order = order;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::{budget, locant};
    use super::*;

    #[test]
    fn a_double_bond_goes_to_the_next_position() {
        let mut shop = Workshop::default();
        let chain = shop.chain(4, &[]);
        for (number, atom) in chain.atoms.iter().enumerate() {
            shop.add_locant(*atom, locant(&format!("{}'", number + 1)));
        }
        let bond = shop.raise_next_bond(chain.atoms[1], BondOrder::Double);
        let ends = shop.bond(bond.unwrap()).ends();
        assert_eq!(chain.numbers(&ends), [1, 2]);
        let again = shop.raise_next_bond(chain.atoms[1], BondOrder::Triple);
        again.unwrap_err();
        let after_the_end = shop.raise_next_bond(chain.atoms[3], BondOrder::Double);
        after_the_end.unwrap_err();
    }

    #[test]
    fn a_ring_goes_on_with_its_first_position() {
        let mut shop = Workshop::default();
        let ring = shop.chain(6, &[(5, 0)]);
        shop.find_ring_atoms(ring.id, &mut budget()).unwrap();
        for (number, atom) in ring.atoms.iter().enumerate() {
            shop.add_locant(*atom, locant(&(number + 1).to_string()));
        }
        let bond = shop.raise_next_bond(ring.atoms[5], BondOrder::Double);
        let ends = shop.bond(bond.unwrap()).ends();
        assert_eq!(ring.numbers(&ends), [5, 0]);
    }

    #[test]
    fn atoms_without_numbers_go_by_their_order() {
        let mut shop = Workshop::default();
        let chain = shop.chain(3, &[]);
        shop.add_locant(chain.atoms[1], locant("4a"));
        let bond = shop.raise_next_bond(chain.atoms[1], BondOrder::Double);
        let ends = shop.bond(bond.unwrap()).ends();
        assert_eq!(chain.numbers(&ends), [1, 2]);
        let [first, _, last] = chain.atoms[..] else {
            panic!("three atoms");
        };
        let apart = shop.raise_bond_between(first, last, BondOrder::Double);
        apart.unwrap_err();
    }
}
