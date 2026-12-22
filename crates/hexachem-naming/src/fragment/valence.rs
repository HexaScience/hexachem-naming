//! Questions about the bonds that an atom has and could have.

use super::atoms::{AtomId, AtomMark, AtomRole, Conjugation, Hydrogens, Valence};
use super::fragments::{EndOrigin, FragmentId};
use super::valence_table::{highest_valence, ring_valence, stable_valences, usual_valence};
use super::workshop::{Workshop, broken};
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

/// Whether an open end counts as a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum OpenEnds {
    Counted,
    Ignored,
}

/// The bonds that can keep an atom from taking a double bond of a conjugated system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BondsCounted {
    /// Those to atoms of the same fragment that are not in a suffix.
    InFragment,
    /// All of them, and the open ends.
    All,
}

/// The number of electron pairs of a bond.
pub(crate) const fn pairs(order: BondOrder) -> i32 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    }
}

impl Workshop {
    /// The sum of the orders of all bonds of an atom. `Atom.getIncomingValency`
    pub(crate) fn bond_sum(&self, atom: AtomId) -> i32 {
        let bonds = self.atom(atom).bonds.iter();
        bonds.map(|bond| pairs(self.bond(*bond).order)).sum()
    }

    /// The sum of the orders of the open ends whose place is known. `Atom.getOutValency`
    pub(crate) fn open_order(&self, atom: AtomId) -> i32 {
        let ends = &self.fragment(self.atom(atom).fragment).open_ends;
        let known = ends
            .iter()
            .filter(|end| end.atom == atom && end.origin == EndOrigin::Named);
        known.map(|end| pairs(end.order)).sum()
    }

    /// The valence that an atom has when hydrogens fill it up. `Atom.determineValency`
    pub(crate) fn full_valence(&self, id: AtomId, open_ends: OpenEnds) -> i32 {
        let atom = self.atom(id);
        let protons = i32::from(atom.protons);
        let least = match atom.valence {
            Valence::Exactly(valence) => return i32::from(valence) + protons,
            Valence::AtLeast(valence) => Some(i32::from(valence) + protons),
            Valence::Usual => None,
        };
        let current = self.bond_sum(id)
            + match open_ends {
                OpenEnds::Counted => self.open_order(id),
                OpenEnds::Ignored => 0,
            };
        let least_that_fits = least.filter(|least| *least >= current);
        let Some(element) = atom.element.known() else {
            return least_that_fits.unwrap_or(current);
        };
        if atom.charge == 0 || protons != 0 {
            let usual = usual_valence(element).map(|valence| i32::from(valence) + protons);
            let fits = |usual: &i32| *usual >= current && least.is_none_or(|least| *usual >= least);
            if let Some(usual) = usual.filter(fits) {
                return usual;
            }
        }
        let stable = stable_valences(element, atom.charge).unwrap_or_default();
        let mut stable = stable.iter().map(|valence| i32::from(*valence));
        least_that_fits
            .or_else(|| stable.find(|valence| *valence >= current))
            .unwrap_or(current)
    }

    /// The number of hydrogens that a substituent could replace.
    /// `StructureBuildingMethods.calculateSubstitutableHydrogenAtoms`
    pub(crate) fn substitutable_hydrogens(&self, atom: AtomId) -> u8 {
        match self.atom(atom).hydrogens {
            Hydrogens::AsWritten => 0,
            Hydrogens::Implied => {
                let used = self.bond_sum(atom) + self.open_order(atom);
                let free = self.full_valence(atom, OpenEnds::Counted) - used;
                u8::try_from(free).unwrap_or(0)
            }
        }
    }

    /// The element of an atom whose bonds give it more than its usual valence, and which hydrogens
    /// then fill up to the next one, when neither the name nor a table says that valence.
    pub(crate) fn raised_with_hydrogen(&self, id: AtomId) -> Option<Element> {
        let atom = self.atom(id);
        let element = atom.element.known()?;
        let usual = i32::from(usual_valence(element)?);
        let is_plain = atom.charge == 0 && atom.protons == 0 && atom.valence == Valence::Usual;
        let is_known = atom.has(AtomMark::HigherValence);
        let is_raised = is_plain && !is_known && self.bond_sum(id) + self.open_order(id) > usual;
        (is_raised && self.substitutable_hydrogens(id) > 0).then_some(element)
    }

    /// Whether an atom of a ring is an oxygen, sulfur, selenium or tellurium that both of its bonds
    /// fill, when the name gives it no other valence.
    pub(crate) fn has_no_hydrogen_place(&self, id: AtomId) -> bool {
        let atom = self.atom(id);
        atom.element.is_chalcogen()
            && atom.in_ring
            && atom.charge == 0
            && atom.valence == Valence::Usual
    }

    /// The highest valence of an atom, or `None` when nothing is known about its element with its
    /// charge. `ValencyChecker.getMaximumValency`
    pub(crate) fn valence_limit(&self, id: AtomId) -> Option<i32> {
        let atom = self.atom(id);
        if let Valence::Exactly(valence) = atom.valence {
            return Some(i32::from(valence) + i32::from(atom.protons));
        }
        highest_valence(atom.element.known()?, atom.charge).map(i32::from)
    }

    /// Whether an atom can take one more bond. An open end is not counted, because this bond may
    /// use it. `ValencyChecker.checkValencyAvailableForBond`
    pub(crate) fn has_room_for(&self, atom: AtomId, order: BondOrder) -> bool {
        let sum = self.bond_sum(atom) + pairs(order);
        self.valence_limit(atom).is_none_or(|limit| sum <= limit)
    }

    /// Whether the bonds of `atom` would fit on `heteroatom`, with the double bond that is still
    /// due. `ValencyChecker.checkValencyAvailableForReplacementByHeteroatom`
    pub(crate) fn can_become(&self, atom: AtomId, heteroatom: AtomId) -> bool {
        let due = i32::from(self.atom(atom).conjugation == Conjugation::Pending);
        let sum = self.bond_sum(atom) + self.open_order(atom) + due;
        let new = self.atom(heteroatom);
        let element = new.element.known();
        let limit = element.and_then(|element| highest_valence(element, new.charge));
        limit.is_none_or(|limit| sum <= i32::from(limit))
    }

    /// Refuses a fragment in which an atom has more bonds than it can have.
    /// `Fragment.checkValencies`
    pub(crate) fn check_valences(&self, fragment: FragmentId) -> Result<(), Refusal> {
        for id in &self.fragment(fragment).atoms {
            self.check_lambda(*id)?;
            let sum = self.bond_sum(*id) + self.open_order(*id);
            if self.valence_limit(*id).is_some_and(|limit| sum > limit) {
                let element = self.atom(*id).element.known();
                let symbol = element.map_or("an atom", |element| element.symbol());
                return Err(broken(format!("{symbol} cannot have {sum} bonds")));
            }
        }
        Ok(())
    }

    /// Refuses more bonds than carbon and nitrogen ever have, as in `2lambda6-propane`. Nitrogen with
    /// five bonds is a way to draw nitro groups and N-oxides. The other elements are left to the
    /// table of groups, which has oxygen and fluorine with more bonds too.
    fn check_lambda(&self, id: AtomId) -> Result<(), Refusal> {
        const LIMITS: [(Element, u8); 2] = [(Element::CARBON, 4), (Element::NITROGEN, 5)];
        let atom = self.atom(id);
        let limit = LIMITS.iter().find(|(element, _)| atom.element == *element);
        if let (Valence::Exactly(valence), Some((element, limit))) = (atom.valence, limit)
            && valence > *limit
        {
            let symbol = element.symbol();
            return Err(broken(format!(
                "{symbol} cannot have the valence {valence}"
            )));
        }
        Ok(())
    }

    /// Cancels the double bond that is due on an atom when it has no room for it.
    ///
    /// Refused for an element that no conjugated ring has. `Atom.ensureSvConsistentWithValency`
    pub(crate) fn settle_conjugation(
        &mut self,
        id: AtomId,
        counted: BondsCounted,
    ) -> Result<(), Refusal> {
        let atom = self.atom(id);
        if atom.conjugation == Conjugation::None {
            return Ok(());
        }
        let limit = if let Valence::Exactly(valence) = atom.valence {
            valence
        } else {
            let element = atom.element.known();
            let valence = element.and_then(ring_valence);
            valence
                .ok_or_else(|| broken("a conjugated ring has an element that cannot be in it"))?
        };
        let used = match counted {
            BondsCounted::All => self.bond_sum(id) + self.open_order(id),
            BondsCounted::InFragment => self.bond_sum_inside(id),
        };
        if i32::from(limit) + i32::from(atom.protons) - used < 1 {
            let atom = self.atom_mut(id);
            atom.conjugation = Conjugation::None;
            atom.marks.push(AtomMark::Conjugated);
        }
        Ok(())
    }

    /// The bonds to atoms of the same fragment that are not in a suffix.
    /// `Fragment.getIntraFragmentIncomingValency`
    pub(crate) fn bond_sum_inside(&self, id: AtomId) -> i32 {
        let fragment = self.atom(id).fragment;
        let bonds = self.atom(id).bonds.iter().map(|bond| self.bond(*bond));
        let inside = bonds.filter(|bond| {
            let other = self.atom(bond.other_end(id));
            other.fragment == fragment && other.role != AtomRole::Suffix
        });
        inside.map(|bond| pairs(bond.order)).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::super::atoms::{WorkAtom, WorkElement};
    use super::super::fragments::FragmentKind;
    use super::super::samples::budget;
    use super::*;

    fn lone(shop: &mut Workshop, symbol: &str, change: impl FnOnce(&mut WorkAtom)) -> AtomId {
        let atom = shop.draw(symbol, &[]).atoms[0];
        change(shop.atom_mut(atom));
        atom
    }

    /// `AtomTest.testGetIncomingValency`
    #[test]
    fn bond_orders_are_added_up() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("C C O N", &[(0, 1), (0, 2)]);
        let [centre, _, oxygen, alone] = drawing.atoms[..] else {
            panic!("four atoms");
        };
        assert_eq!(shop.bond_sum(alone), 0);
        assert_eq!(shop.bond_sum(oxygen), 1);
        assert_eq!(shop.bond_sum(centre), 2);
        shop.set_order(centre, oxygen, BondOrder::Triple);
        assert_eq!(shop.bond_sum(centre), 4);
    }

    #[test]
    fn hydrogens_fill_the_usual_valence() {
        let mut shop = Workshop::default();
        let mut hydrogens = |symbol, charge, protons| {
            let atom = lone(&mut shop, symbol, |atom| atom.add_charge(charge, protons));
            shop.substitutable_hydrogens(atom)
        };
        assert_eq!(hydrogens("C", 0, 0), 4);
        assert_eq!(hydrogens("N", 0, 0), 3);
        assert_eq!(hydrogens("N", 1, 1), 4);
        assert_eq!(hydrogens("N", -1, -1), 2);
        assert_eq!(hydrogens("O", -1, -1), 1);
        assert_eq!(hydrogens("C", 1, -1), 3);
        assert_eq!(hydrogens("Fe", 0, 0), 0);
        assert_eq!(hydrogens("Na", 1, 0), 0);
    }

    #[test]
    fn a_higher_valence_is_taken_when_the_bonds_need_it() {
        let mut shop = Workshop::default();
        let drawing = shop.draw("S O O C", &[(0, 1), (0, 2), (0, 3)]);
        let sulfur = drawing.atoms[0];
        shop.set_order(sulfur, drawing.atoms[1], BondOrder::Double);
        assert_eq!(shop.full_valence(sulfur, OpenEnds::Counted), 4);
        shop.set_order(sulfur, drawing.atoms[2], BondOrder::Double);
        assert_eq!(shop.full_valence(sulfur, OpenEnds::Counted), 6);
        assert_eq!(shop.substitutable_hydrogens(sulfur), 1);
    }

    #[test]
    fn a_name_can_set_the_valence() {
        let mut shop = Workshop::default();
        let mut hydrogens = |valence| {
            let atom = lone(&mut shop, "P", |atom| atom.valence = valence);
            shop.substitutable_hydrogens(atom)
        };
        assert_eq!(hydrogens(Valence::Usual), 3);
        assert_eq!(hydrogens(Valence::AtLeast(5)), 5);
        assert_eq!(hydrogens(Valence::Exactly(5)), 5);
        assert_eq!(hydrogens(Valence::Exactly(1)), 1);
        let bare = lone(&mut shop, "C", |atom| atom.hydrogens = Hydrogens::AsWritten);
        assert_eq!(shop.substitutable_hydrogens(bare), 0);
    }

    #[test]
    fn only_an_open_end_with_a_known_place_takes_a_hydrogen() {
        let mut shop = Workshop::default();
        let carbon = lone(&mut shop, "C", |_| {});
        shop.open(carbon, BondOrder::Double, EndOrigin::Assumed);
        assert_eq!(shop.substitutable_hydrogens(carbon), 4);
        shop.open(carbon, BondOrder::Double, EndOrigin::Named);
        assert_eq!(shop.open_order(carbon), 2);
        assert_eq!(shop.substitutable_hydrogens(carbon), 2);
        let phosphorus = lone(&mut shop, "P", |_| {});
        for _ in 0..2 {
            shop.open(phosphorus, BondOrder::Double, EndOrigin::Named);
        }
        assert_eq!(shop.full_valence(phosphorus, OpenEnds::Counted), 5);
        assert_eq!(shop.full_valence(phosphorus, OpenEnds::Ignored), 3);
    }

    #[test]
    fn a_fifth_bond_on_carbon_is_refused() {
        let mut shop = Workshop::default();
        let bonds = [(0, 1), (0, 2), (0, 3), (0, 4)];
        let drawing = shop.draw("C C C C C", &bonds);
        let centre = drawing.atoms[0];
        assert!(!shop.has_room_for(centre, BondOrder::Single));
        assert!(shop.has_room_for(drawing.atoms[1], BondOrder::Triple));
        assert_eq!(shop.check_valences(drawing.id), Ok(()));
        shop.open(centre, BondOrder::Single, EndOrigin::Named);
        shop.check_valences(drawing.id).unwrap_err();
        let iron = lone(&mut shop, "Fe", |_| {});
        assert!(shop.has_room_for(iron, BondOrder::Triple));
    }

    #[test]
    fn a_double_bond_that_is_due_counts_for_a_replacement() {
        let mut shop = Workshop::default();
        let ring = shop.chain(3, &[(0, 2)]);
        let [nitrogen, oxygen] = ["N", "O"].map(|symbol| lone(&mut shop, symbol, |_| {}));
        let carbon = ring.atoms[0];
        assert!(shop.can_become(carbon, oxygen));
        shop.conjugate(&[carbon]);
        assert!(!shop.can_become(carbon, oxygen));
        assert!(shop.can_become(carbon, nitrogen));
    }

    #[test]
    fn a_double_bond_is_cancelled_without_room_for_it() {
        let mut shop = Workshop::default();
        // A ring of N, C and C with a methyl group on nitrogen, which is another fragment.
        let ring = shop.draw("N C C", &[(0, 1), (1, 2), (2, 0)]);
        let methyl = shop.chain(1, &[]);
        let nitrogen = ring.atoms[0];
        shop.conjugate(&ring.atoms);
        shop.add_bond(nitrogen, methyl.atoms[0], BondOrder::Single)
            .unwrap();
        let state = |shop: &Workshop| shop.atom(nitrogen).conjugation;
        shop.settle_conjugation(nitrogen, BondsCounted::InFragment)
            .unwrap();
        assert_eq!(state(&shop), Conjugation::Pending);
        shop.settle_conjugation(nitrogen, BondsCounted::All)
            .unwrap();
        assert_eq!(state(&shop), Conjugation::None);
        let iron = lone(&mut shop, "Fe", |_| {});
        shop.conjugate(&[iron]);
        shop.settle_conjugation(iron, BondsCounted::All)
            .unwrap_err();
    }

    #[test]
    fn a_place_has_no_limit_and_no_hydrogen() {
        let mut shop = Workshop::default();
        let id = shop.add_fragment(FragmentKind::Other);
        let place = WorkAtom::new(WorkElement::Any);
        let place = shop.add_atom(id, place, &mut budget()).unwrap();
        assert_eq!(shop.substitutable_hydrogens(place), 0);
        assert_eq!(shop.valence_limit(place), None);
        assert_ne!(shop.atom(place).element, Element::CARBON);
    }
}
