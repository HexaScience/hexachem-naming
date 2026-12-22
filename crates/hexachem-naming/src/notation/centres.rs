//! The stereocentres of a text, while their neighbours are being read.

use std::collections::BTreeMap;

use super::symbols::Problem;
use crate::fragment::atoms::{AtomId, Configuration, Place, WorkElement};
use crate::fragment::workshop::Workshop;
use crate::molecule::{Element, StereoGroup, Turn};

/// The stereocentres of one text.
#[derive(Debug, Default)]
pub(super) struct Centres(BTreeMap<AtomId, Centre>);

/// A stereocentre. The order of its neighbours is the one of the text, and it is part of the
/// configuration.
#[derive(Debug)]
pub(super) struct Centre {
    turn: Turn,
    /// The neighbours. `None` stands for a ring bond whose other end comes later.
    places: Vec<Option<Place>>,
    /// Where a lone pair goes, when there is one: the place that a written hydrogen would have.
    lone_pair_at: usize,
    has_hydrogen: bool,
}

impl Centre {
    /// A centre with the neighbour in front of it, if there is one.
    pub(super) fn new(turn: Turn, before: Option<Place>) -> Self {
        let places: Vec<_> = before.map(Some).into_iter().collect();
        Self {
            turn,
            lone_pair_at: places.len(),
            places,
            has_hydrogen: false,
        }
    }

    /// Adds the hydrogen that is written in the brackets.
    pub(super) fn with_hydrogen(mut self) -> Self {
        self.places.push(Some(Place::Hydrogen));
        self.has_hydrogen = true;
        self
    }

    /// `SMILESFragmentBuilder.verifyAndTakeIntoAccountLonePairsInAtomParities`
    ///
    /// OPSIN puts the lone pair behind the first neighbour when that one stands anywhere before the
    /// centre, also when only a ring bond leads to it, as in `C1.[S@]1(N)=O`. It would then read the
    /// mirror image. No table has such a text.
    fn finish(mut self, element: WorkElement) -> Result<Configuration, Problem> {
        let with_lone_pair = [Element::NITROGEN, Element::SULFUR, Element::SELENIUM];
        if self.places.len() == 3
            && !self.has_hydrogen
            && with_lone_pair.iter().any(|known| element == *known)
        {
            self.places.insert(self.lone_pair_at, Some(Place::LonePair));
        }
        let places: Option<Vec<_>> = self.places.into_iter().collect();
        let neighbours = places
            .and_then(|places| places.try_into().ok())
            .ok_or(Problem::Wrong("a stereocentre needs four neighbours"))?;
        Ok(Configuration {
            neighbours,
            turn: self.turn,
            group: StereoGroup::Absolute,
        })
    }
}

impl Centres {
    pub(super) fn insert(&mut self, atom: AtomId, centre: Centre) {
        self.0.insert(atom, centre);
    }

    /// Adds the next neighbour, when the atom is a centre.
    pub(super) fn add(&mut self, atom: AtomId, neighbour: AtomId) {
        if let Some(centre) = self.0.get_mut(&atom) {
            centre.places.push(Some(Place::Atom(neighbour)));
        }
    }

    /// Keeps the next place for the other end of a ring bond. `None` when the atom is no centre.
    pub(super) fn reserve(&mut self, atom: AtomId) -> Option<usize> {
        let centre = self.0.get_mut(&atom)?;
        centre.places.push(None);
        Some(centre.places.len() - 1)
    }

    /// Fills a place that [`Self::reserve`] kept.
    pub(super) fn fill(&mut self, atom: AtomId, reserved: usize, neighbour: AtomId) {
        let centre = self.0.get_mut(&atom);
        if let Some(place) = centre.and_then(|centre| centre.places.get_mut(reserved)) {
            *place = Some(Place::Atom(neighbour));
        }
    }

    /// Writes the configurations on the atoms.
    pub(super) fn finish(self, shop: &mut Workshop) -> Result<(), Problem> {
        for (id, centre) in self.0 {
            let atom = shop.atom_mut(id);
            atom.configuration = Some(centre.finish(atom.element)?);
        }
        Ok(())
    }
}
