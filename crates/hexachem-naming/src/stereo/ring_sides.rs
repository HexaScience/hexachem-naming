//! `cis` and `trans` at two atoms of a ring.

use std::collections::BTreeMap;

use super::survey::{Survey, describe, is_hydrogen, is_inside, no_order};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId, Configuration, Place};
use crate::fragment::fragments::FragmentId;
use crate::fragment::rings::Ring;
use crate::fragment::symmetry::ranking::Ranking;
use crate::fragment::turns::{opposite, turn_in_order};
use crate::fragment::workshop::Workshop;
use crate::molecule::{StereoGroup, Turn};
use crate::reading::{Doubt, Refusal};
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::CisTrans;

/// What to do with two atoms that both have a configuration already.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum KnownPairs {
    /// Leave them to a double bond that the word may be about.
    Skip,
    /// Compare them with the word, as in `cis-(1R,2S)-cyclohexane-1,2-diol`.
    Check,
}

/// `cis` or `trans` for a ring.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RingWord {
    pub(crate) word: CisTrans,
    pub(crate) known: KnownPairs,
    /// What the configurations are worth when neither atom has one yet.
    ///
    /// The word tells the two atoms relative to each other only, so this should be a new
    /// [`StereoGroup::Relative`]. OPSIN writes one of the mirror images as if the name had said
    /// so.
    pub(crate) group: StereoGroup,
}

/// What a term did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Outcome {
    /// Nothing here fits the term.
    NotHere,
    Done,
    /// It was used, and another reading is possible.
    Unsure(Doubt),
}

/// How the atom beside the ring is chosen whose side the word tells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reference {
    /// The hydrogen, or the only neighbour outside of the ring.
    Outside,
    /// The lower one of two neighbours outside of the ring, by the CIP rules.
    Lower,
}

/// The two atoms that a word is about.
#[derive(Debug, Clone, Copy)]
struct Pair {
    atoms: [AtomId; 2],
    reference: Reference,
}

impl Survey {
    /// Places two atoms of a ring on one side or on opposite sides, when the fragment has exactly
    /// two that the word can be about.
    /// `StereochemistryHandler.attemptAssignmentOfCisTransRingStereoToFragment`
    pub(crate) fn set_ring_sides(
        &mut self,
        shop: &mut Workshop,
        fragment: FragmentId,
        wanted: RingWord,
        budget: &mut Budget,
    ) -> Result<Outcome, Refusal> {
        let Some(pair) = self.ring_pair(shop, fragment) else {
            return Ok(Outcome::NotHere);
        };
        let [first, second] = pair.atoms;
        let key = [first.min(second), first.max(second)];
        let old = pair.atoms.map(|atom| shop.atom(atom).configuration);
        let both_known = old.iter().all(Option::is_some);
        if self.related.contains(&key) || (both_known && wanted.known == KnownPairs::Skip) {
            return Ok(Outcome::NotHere);
        }
        let allowed = outer_ring_bonds(shop, fragment, budget)?;
        let ways = shop.ways_between(first, second, &allowed, budget)?;
        let [one, two] = &ways[..] else {
            return Ok(Outcome::NotHere);
        };
        let starts = [one.first(), two.first()].map(|atom| *atom.unwrap_or(&second));
        let ends = [one.last(), two.last()].map(|atom| *atom.unwrap_or(&first));
        let places = [
            self.ring_places(shop, first, starts, pair.reference, budget)?,
            self.ring_places(shop, second, ends, pair.reference, budget)?,
        ];
        let turns = [
            old_turn(shop, first, old[0], places[0])?,
            old_turn(shop, second, old[1], places[1])?,
        ];
        // The ways are named in the same order at both atoms, so equal turns are `trans`.
        let across = |turn| match wanted.word {
            CisTrans::Cis => opposite(turn),
            CisTrans::Trans => turn,
        };
        let [here, there] = [describe(shop, first), describe(shop, second)];
        let word = wanted.word.as_table();
        let first_turn = match turns {
            [Some(first), Some(second)] if across(first) != second => {
                return Err(Refusal::Contradiction(format!(
                    "{word} is not the configuration of {here} and {there}"
                )));
            }
            [Some(turn), _] => turn,
            [None, Some(turn)] => across(turn),
            [None, None] => Turn::Clockwise,
        };
        let known_group = old.iter().flatten().map(|known| known.group).next();
        let group = known_group.unwrap_or(wanted.group);
        let new_turns = [first_turn, across(first_turn)];
        for (slot, atom) in pair.atoms.into_iter().enumerate() {
            if let (None, Some(neighbours), Some(turn)) = (
                shop.atom(atom).configuration,
                places.get(slot),
                new_turns.get(slot),
            ) {
                shop.atom_mut(atom).configuration = Some(Configuration {
                    neighbours: *neighbours,
                    turn: *turn,
                    group,
                });
            }
            self.open_centres.remove(&atom);
        }
        self.related.insert(key);
        if pair.reference == Reference::Outside || both_known {
            return Ok(Outcome::Done);
        }
        Ok(Outcome::Unsure(Doubt::Ambiguous(format!(
            "{word} without a hydrogen at {here} and {there}, where the CIP rules chose the \
             neighbours"
        ))))
    }

    /// The only two atoms in the rings of a fragment that `cis` can compare.
    pub(super) fn ring_pair_atoms(
        &self,
        shop: &Workshop,
        fragment: FragmentId,
    ) -> Option<[AtomId; 2]> {
        self.ring_pair(shop, fragment).map(|pair| pair.atoms)
    }

    fn ring_pair(&self, shop: &Workshop, fragment: FragmentId) -> Option<Pair> {
        let mut plain = Vec::new();
        let mut crowded = Vec::new();
        for atom in shop.fragment(fragment).atoms().iter().copied() {
            let around = self.surroundings.picture().around(atom);
            if !shop.atom(atom).in_ring || around.len() != 4 {
                continue;
            }
            let hydrogens = around.iter().filter(|place| is_hydrogen(shop, **place));
            let outside = around
                .iter()
                .filter(|place| is_outside(shop, fragment, **place));
            match (hydrogens.count(), outside.count()) {
                (1, _) | (0, 1) => plain.push(atom),
                (0, 2) if self.open_centres.contains(&atom) => crowded.push(atom),
                _ => {}
            }
        }
        let reference = if plain.len() < 2 && !crowded.is_empty() {
            plain.extend(crowded);
            Reference::Lower
        } else {
            Reference::Outside
        };
        let [first, second] = plain[..] else {
            return None;
        };
        Some(Pair {
            atoms: [first, second],
            reference,
        })
    }

    /// The other neighbour outside of the ring, the reference, and the first atoms of both ways.
    /// `StereochemistryHandler.cisTransOnRingAtomRefs4`
    fn ring_places(
        &self,
        shop: &Workshop,
        atom: AtomId,
        ways: [AtomId; 2],
        reference: Reference,
        budget: &mut Budget,
    ) -> Result<[Place; 4], Refusal> {
        let [first, second] = ways.map(Place::Atom);
        let mut around = self.surroundings.picture().around(atom);
        around.retain(|place| *place != first && *place != second);
        let missing = || {
            let atom = describe(shop, atom);
            Refusal::NotCovered(format!("cis or trans at {atom}"))
        };
        let [one, two] = around[..] else {
            return Err(missing());
        };
        let chosen = match reference {
            // OPSIN asks for the order of all four neighbours and gives up when both ways around
            // the ring are alike. Only these two matter.
            Reference::Lower => match self.surroundings.rank_some(atom, &around, budget)? {
                Ranking::Sorted(sorted) => sorted.last().copied(),
                Ranking::Open(reason) => return Err(no_order(shop, atom, reason)),
            },
            Reference::Outside => {
                let fragment = shop.atom(atom).fragment();
                let hydrogen = around.iter().find(|place| is_hydrogen(shop, **place));
                let mut places = around.iter();
                let chosen =
                    hydrogen.or_else(|| places.find(|place| is_outside(shop, fragment, **place)));
                chosen.copied()
            }
        };
        let chosen = chosen.ok_or_else(missing)?;
        let other = if chosen == one { two } else { one };
        Ok([other, chosen, first, second])
    }
}

/// The turn of a configuration that is there already, with its neighbours in the order `places`.
fn old_turn(
    shop: &Workshop,
    atom: AtomId,
    old: Option<Configuration>,
    places: [Place; 4],
) -> Result<Option<Turn>, Refusal> {
    let Some(old) = old else {
        return Ok(None);
    };
    let turn = turn_in_order(&old, places).ok_or_else(|| {
        let atom = describe(shop, atom);
        Refusal::Contradiction(format!("the configuration of {atom} has other neighbours"))
    })?;
    Ok(Some(turn))
}

/// Whether a neighbour is in no ring, or in another fragment.
fn is_outside(shop: &Workshop, fragment: FragmentId, place: Place) -> bool {
    match place {
        Place::Atom(atom) => !shop.atom(atom).in_ring || !is_inside(shop, fragment, atom),
        Place::Hydrogen | Place::DeoxyHydrogen | Place::LonePair => true,
    }
}

/// The bonds of the rings that belong to one ring only.
/// `StereochemistryHandler.determinePeripheryBonds`
fn outer_ring_bonds(
    shop: &Workshop,
    fragment: FragmentId,
    budget: &mut Budget,
) -> Result<Vec<BondId>, Refusal> {
    let rings = shop.smallest_rings(fragment, budget)?;
    let mut uses: BTreeMap<BondId, usize> = BTreeMap::new();
    for bond in rings.iter().flat_map(Ring::bonds) {
        *uses.entry(*bond).or_default() += 1;
    }
    let single = uses.into_iter().filter(|(_, count)| *count == 1);
    Ok(single.map(|(bond, _)| bond).collect())
}
