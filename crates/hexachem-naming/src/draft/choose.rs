//! The atoms that can take new bonds, the best ones first.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, AtomRole, Conjugation};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::valence::{OpenEnds, pairs};
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::groups::GroupKind;

/// The bonds that need a place.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Wanted {
    /// How many there are.
    pub(crate) count: usize,
    pub(crate) order: BondOrder,
    /// The atom that is asked first. The others follow in the order of the group.
    pub(crate) first: Option<AtomId>,
    pub(crate) open_ends: OpenEnds,
    pub(crate) valence: ValenceRule,
}

/// How far an atom may go to take a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ValenceRule {
    /// Each atom keeps the valence it has.
    Kept,
    /// When that finds no place, an atom may take its highest valence.
    MayRise,
}

/// The searches, one after the other, until one finds enough places.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Round {
    /// The usual valence, without the characteristic groups.
    Usual,
    /// The same, without acids and aldehydes only.
    WithCharacteristic,
    /// The highest valence, on every atom.
    Highest,
    /// The same, and a conjugated ring may lose a double bond.
    HighestWithoutRing,
}

impl Wanted {
    pub(crate) const fn new(count: usize, order: BondOrder) -> Self {
        Self {
            count,
            order,
            first: None,
            open_ends: OpenEnds::Counted,
            valence: ValenceRule::MayRise,
        }
    }

    /// The same, with an atom that is asked first.
    pub(crate) const fn starting_at(mut self, first: Option<AtomId>) -> Self {
        self.first = first;
        self
    }
}

impl Draft {
    /// The atoms that can take the wanted bonds. An atom that can take several is there several
    /// times. `None` when there are too few places.
    ///
    /// The order of the rounds and of the atoms is that of OPSIN: it decides which structure a
    /// name without positions gets. In OPSIN it is the method of
    /// `FragmentTools` that finds a number of atoms for substitution.
    pub(crate) fn places_for(
        &self,
        atoms: &[AtomId],
        wanted: Wanted,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        let start = match wanted.first {
            Some(first) => {
                let index = atoms.iter().position(|atom| *atom == first);
                index.ok_or_else(|| refused("the atom that binds first is in another group"))?
            }
            None => 0,
        };
        let (before, after) = atoms.split_at_checked(start).unwrap_or((&[], atoms));
        let rounds: &[Round] = match wanted.valence {
            ValenceRule::Kept => &[Round::Usual, Round::WithCharacteristic],
            ValenceRule::MayRise => &[
                Round::Usual,
                Round::WithCharacteristic,
                Round::Highest,
                Round::HighestWithoutRing,
            ],
        };
        for round in rounds {
            budget.spend(atoms.len().try_into().unwrap_or(u64::MAX))?;
            let mut found = Vec::new();
            for atom in after.iter().chain(before) {
                let times = match self.element_places(atoms) {
                    Some(times) if *round == Round::Usual => times,
                    Some(_) | None => self.times(*atom, wanted, *round),
                };
                budget.spend(times.try_into().unwrap_or(u64::MAX))?;
                found.extend(std::iter::repeat_n(*atom, times));
            }
            if found.len() >= wanted.count {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }

    /// The same for the atoms of one fragment, its usual atom first. Empty when there are too few.
    /// The other method of `FragmentTools` that looks for such atoms.
    pub(crate) fn places_on(
        &self,
        fragment: FragmentId,
        count: usize,
        order: BondOrder,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let data = self.workshop.fragment(fragment);
        let wanted = Wanted::new(count, order).starting_at(data.entry);
        let found = self.places_for(data.atoms(), wanted, budget)?;
        Ok(found.unwrap_or_default())
    }

    /// The last carbon with room for a bond that is in no suffix.
    /// `FragmentTools.lastNonSuffixCarbonWithSufficientValency`
    pub(crate) fn last_free_carbon(&self, fragment: FragmentId) -> Option<AtomId> {
        let shop = &self.workshop;
        let mut atoms = shop.fragment(fragment).atoms().iter().rev().copied();
        atoms.find(|atom| {
            let data = shop.atom(*atom);
            data.role != AtomRole::Suffix
                && data.element == Element::CARBON
                && shop.has_room_for(*atom, BondOrder::Single)
        })
    }

    /// How many more of these bonds an atom can take.
    fn times(&self, atom: AtomId, wanted: Wanted, round: Round) -> usize {
        let shop = &self.workshop;
        let is_asked = wanted.count == 1 && wanted.first == Some(atom);
        let open = match wanted.open_ends {
            OpenEnds::Counted => shop.open_order(atom),
            OpenEnds::Ignored => 0,
        };
        let due = i32::from(shop.atom(atom).conjugation == Conjugation::Pending);
        let used = shop.bond_sum(atom) + open;
        let free = match round {
            Round::Usual if shop.is_characteristic(atom) && !is_asked => 0,
            Round::WithCharacteristic if shop.is_acid_or_aldehyde(atom) && !is_asked => 0,
            Round::Usual | Round::WithCharacteristic => {
                shop.full_valence(atom, wanted.open_ends) - used - due
            }
            Round::Highest | Round::HighestWithoutRing => {
                let Some(limit) = shop.valence_limit(atom) else {
                    return wanted.count;
                };
                let due = if round == Round::Highest { due } else { 0 };
                limit - used - due
            }
        };
        usize::try_from(free / pairs(wanted.order)).unwrap_or(0)
    }

    /// How many bonds a lone atom such as `tin` can take. `None` for any other group.
    /// `FragmentTools.getTimesElementaryAtomCanBeSubstituted`
    fn element_places(&self, atoms: &[AtomId]) -> Option<usize> {
        let [atom] = *atoms else {
            return None;
        };
        let data = self.workshop.atom(atom);
        let fragment = data.fragment();
        let kind = self.workshop.fragment(fragment).kind;
        if !matches!(kind, FragmentKind::Group(GroupKind::ElementaryAtom, _)) {
            return None;
        }
        let usual = || {
            let group = self.tree.part(self.group_of(fragment)?).group()?;
            group.oxidation.as_ref()?.common.last().copied()
        };
        let state = data.oxidation.or_else(usual).unwrap_or(0);
        let free = i32::from(state) - self.workshop.bond_sum(atom);
        Some(usize::try_from(free).unwrap_or(0))
    }
}
