//! `R` and `S` at an atom, `E` and `Z` at a double bond.

use super::survey::{Survey, describe};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId, Configuration, DoubleBondSides, Place, WorkAtom};
use crate::fragment::fragments::FragmentId;
use crate::fragment::turns::with_lone_pair;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element, Side, StereoGroup, Turn};
use crate::reading::Refusal;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{Axial, ChiralSymbol, CisTrans, DoubleBondSymbol};

/// `R` or `S`, and what it is worth.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Chirality {
    pub(crate) symbol: ChiralSymbol,
    pub(crate) group: StereoGroup,
}

/// How a name says where the neighbours of a double bond stand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Sides {
    /// By the CIP rules.
    Symbol(DoubleBondSymbol),
    /// By the hydrogens. It fits only a bond with one at each end.
    Word(CisTrans),
    /// The name says that both forms are possible. The bond is used up and has no configuration.
    Open,
}

impl Sides {
    const fn of_highest(self) -> Option<Side> {
        match self {
            Self::Symbol(DoubleBondSymbol::Z) | Self::Word(CisTrans::Cis) => Some(Side::Same),
            Self::Symbol(DoubleBondSymbol::E) | Self::Word(CisTrans::Trans) => Some(Side::Opposite),
            Self::Open => None,
        }
    }
}

/// The refusal for the configuration of an axis or a plane. `Molecule` has no place for it, and a
/// structure without it would be another compound.
pub(crate) fn axial(symbol: Axial) -> Refusal {
    let symbol = symbol.as_table();
    Refusal::NotCovered(format!(
        "the configuration ({symbol}) of an axis or a plane"
    ))
}

impl Survey {
    /// Gives a centre of a fragment its configuration: the one at a position, or the first one
    /// that no term was used for. Says whether there was one.
    /// `StereochemistryHandler.attemptAssignmentOfStereoCentreToFragment`
    pub(crate) fn set_chirality(
        &mut self,
        shop: &mut Workshop,
        (fragment, position): (FragmentId, Option<&Locant>),
        wanted: Chirality,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let is_open = |atom: &AtomId| self.open_centres.contains(atom);
        let atom = match position {
            Some(locant) => shop.atom_at(fragment, locant).filter(is_open),
            None => shop
                .fragment(fragment)
                .atoms()
                .iter()
                .copied()
                .find(is_open),
        };
        let Some(atom) = atom else {
            return Ok(false);
        };
        self.set_chirality_at(shop, atom, wanted, budget)?;
        Ok(true)
    }

    /// `StereochemistryHandler.applyStereoChemistryToStereoCentre`
    pub(super) fn set_chirality_at(
        &mut self,
        shop: &mut Workshop,
        atom: AtomId,
        wanted: Chirality,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let sorted = self.sorted(shop, atom, None, budget)?;
        // From the lowest one the others turn the other way than from the opposite side, from
        // which R and S are defined.
        let turn = match wanted.symbol {
            ChiralSymbol::R => Turn::Anticlockwise,
            ChiralSymbol::S => Turn::Clockwise,
        };
        let neighbours = match sorted[..] {
            [first, second, third, lowest] => Some([lowest, first, second, third]),
            _ => with_lone_pair(&sorted),
        };
        let neighbours = neighbours.ok_or_else(|| {
            let atom = describe(shop, atom);
            Refusal::NotCovered(format!("{atom} is a centre without four neighbours"))
        })?;
        shop.atom_mut(atom).configuration = Some(Configuration {
            neighbours,
            turn,
            group: wanted.group,
        });
        self.open_centres.remove(&atom);
        Ok(())
    }

    /// Gives a double bond of a fragment its configuration: the one at a position, or the first
    /// one that no term was used for, inside the fragment before those that leave it. Says
    /// whether there was one. `StereochemistryHandler.attemptAssignmentOfStereoBondToFragment`
    pub(crate) fn set_sides(
        &mut self,
        shop: &mut Workshop,
        (fragment, position): (FragmentId, Option<&Locant>),
        wanted: Sides,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let bonds = match position {
            Some(locant) => bonds_at(shop, fragment, locant),
            None => bonds_of(shop, fragment),
        };
        let fits = |bond: &BondId| {
            self.open_double_bonds.contains(bond)
                && match wanted {
                    Sides::Symbol(_) | Sides::Open => true,
                    Sides::Word(_) => self.has_hydrogens(shop, *bond),
                }
        };
        let Some(bond) = bonds.into_iter().find(fits) else {
            return Ok(false);
        };
        self.set_sides_at(shop, bond, wanted, budget)?;
        Ok(true)
    }

    /// Whether `cis` and `trans` have one meaning at a double bond.
    /// `StereochemistryHandler.cisTransUnambiguousOnBond`
    fn has_hydrogens(&self, shop: &Workshop, bond: BondId) -> bool {
        let picture = self.surroundings.picture();
        let ends = shop.bond(bond).ends();
        ends.into_iter().all(|end| picture.has_hydrogen(end))
    }

    /// `StereochemistryHandler.applyStereoChemistryToStereoBond`
    fn set_sides_at(
        &mut self,
        shop: &mut Workshop,
        bond: BondId,
        wanted: Sides,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let configuration = match wanted.of_highest() {
            Some(side) => {
                let [from, to] = shop.bond(bond).ends();
                let before = self.highest(shop, [from, to], budget)?;
                let after = self.highest(shop, [to, from], budget)?;
                let path = [before, from, to, after];
                Some(DoubleBondSides { path, side })
            }
            None => None,
        };
        shop.bond_mut(bond).configuration = configuration;
        self.open_double_bonds.remove(&bond);
        Ok(())
    }

    /// The highest neighbour of `end`, which has a double bond with `other`.
    ///
    /// The hydrogen of an imine can be the only one. A configuration names atoms, so this
    /// hydrogen becomes one.
    fn highest(
        &self,
        shop: &mut Workshop,
        [end, other]: [AtomId; 2],
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        let sorted = self.sorted(shop, end, Some(other), budget)?;
        if let Some(Place::Atom(atom)) = sorted.first() {
            return Ok(*atom);
        }
        let fragment = shop.atom(end).fragment();
        let hydrogen = shop.add_atom(fragment, WorkAtom::new(Element::HYDROGEN), budget)?;
        shop.add_bond(end, hydrogen, BondOrder::Single)?;
        Ok(hydrogen)
    }
}

/// The bonds of the atom at a position. `4(10)` names both ends.
fn bonds_at(shop: &Workshop, fragment: FragmentId, locant: &Locant) -> Vec<BondId> {
    let Some([from, to]) = locant.bond_ends() else {
        let atom = shop.atom_at(fragment, locant);
        return atom.map_or_else(Vec::new, |atom| shop.atom(atom).bonds().to_vec());
    };
    let ends = [from, to].map(|end| shop.atom_at(fragment, &end));
    let [Some(from), Some(to)] = ends else {
        return Vec::new();
    };
    shop.bond_between(from, to).into_iter().collect()
}

/// The bonds inside a fragment, then those that start in it, the last one first, then those that
/// end in it. `StereochemistryHandler.sortInterFragmentBonds`
fn bonds_of(shop: &Workshop, fragment: FragmentId) -> Vec<BondId> {
    let data = shop.fragment(fragment);
    let starts_here = |bond: &BondId| {
        let [from, _] = shop.bond(*bond).ends();
        shop.atom(from).fragment() == fragment
    };
    let links = data.links().iter().copied();
    let (starting, ending): (Vec<_>, Vec<_>) = links.partition(starts_here);
    let inside = data.bonds().iter().copied();
    let all = inside.chain(starting.into_iter().rev()).chain(ending);
    all.collect()
}
