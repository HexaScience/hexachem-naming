//! The answers about symmetry, centres and priorities, by the names of the workshop.

use super::centres::{CentreKind, could_be_centre, find_centres, has_sides};
use super::environments::Environments;
use super::picture::Picture;
use super::ranking::{Ranking, rank};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId, Place};
use crate::fragment::workshop::{Workshop, broken};
use crate::reading::Refusal;

/// What is known about some atoms and everything that is joined to them.
///
/// It describes the workshop at the moment when it was made.
#[derive(Debug)]
pub(crate) struct Surroundings {
    picture: Picture,
    environments: Environments,
}

/// An atom that can have a configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PossibleCentre {
    pub(crate) atom: AtomId,
    pub(crate) kind: CentreKind,
}

impl Surroundings {
    pub(crate) fn new(
        shop: &Workshop,
        atoms: impl IntoIterator<Item = AtomId>,
        budget: &mut Budget,
    ) -> Result<Self, Refusal> {
        let picture = Picture::new(shop, atoms, budget)?;
        let environments = Environments::new(&picture, budget)?;
        Ok(Self {
            picture,
            environments,
        })
    }

    pub(crate) const fn picture(&self) -> &Picture {
        &self.picture
    }

    /// A number that atoms with the same surroundings share. `None` for an atom that is not
    /// shown. `StereoAnalyser.getAtomEnvironmentNumber`
    pub(crate) fn environment(&self, atom: AtomId) -> Option<usize> {
        self.environments.class(self.picture.spot(atom)?)
    }

    /// The atoms that can have a configuration: first those with four different neighbours, then
    /// those that depend on them.
    pub(crate) fn centres(&self, budget: &mut Budget) -> Result<Vec<PossibleCentre>, Refusal> {
        let found = find_centres(&self.picture, &self.environments, budget)?;
        let atoms = found.into_iter().filter_map(|(spot, kind)| {
            let Place::Atom(atom) = self.picture.at(spot).place else {
                return None;
            };
            Some(PossibleCentre { atom, kind })
        });
        Ok(atoms.collect())
    }

    /// Whether an atom could be a centre if its neighbours were different.
    pub(crate) fn could_be_centre(&self, atom: AtomId) -> bool {
        let spot = self.picture.spot(atom);
        spot.is_some_and(|spot| could_be_centre(&self.picture, spot))
    }

    /// Whether both ends of a double bond have two different sides.
    pub(crate) fn has_sides(&self, shop: &Workshop, bond: BondId) -> bool {
        let bond = shop.bond(bond);
        let [from, to] = bond.ends().map(|end| self.picture.spot(end));
        let (Some(from), Some(to)) = (from, to) else {
            return false;
        };
        has_sides(&self.picture, &self.environments, bond.order, [from, to])
    }

    /// Sorts what stands around an atom by the CIP rules 1 and 2. `leave_out` is the other end of
    /// a double bond.
    ///
    /// Each question pays from the budget, because the ways through a cage of rings are many.
    /// `CipSequenceRules.getNeighbouringAtomsInCipOrder`
    pub(crate) fn rank(
        &self,
        centre: AtomId,
        leave_out: Option<AtomId>,
        budget: &mut Budget,
    ) -> Result<Ranking, Refusal> {
        let around = self.picture.around(centre).into_iter();
        let around =
            around.filter(|place| leave_out.is_none_or(|atom| *place != Place::Atom(atom)));
        self.rank_some(centre, &around.collect::<Vec<_>>(), budget)
    }

    /// Sorts only these neighbours of an atom.
    pub(crate) fn rank_some(
        &self,
        centre: AtomId,
        wanted: &[Place],
        budget: &mut Budget,
    ) -> Result<Ranking, Refusal> {
        let gone = || broken("the priorities at an atom were asked with other neighbours");
        let centre = self.picture.spot(centre).ok_or_else(gone)?;
        let around = self.picture.neighbours(centre);
        let spots: Vec<_> = around
            .filter(|spot| wanted.contains(&self.picture.at(*spot).place))
            .collect();
        if spots.len() != wanted.len() {
            return Err(gone());
        }
        rank(&self.picture, &self.environments, centre, &spots, budget)
    }
}
