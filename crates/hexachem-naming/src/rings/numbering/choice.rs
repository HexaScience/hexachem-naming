//! The numbering that the atoms prefer, FR-5.4, and the labels.

use std::collections::{BTreeMap, BTreeSet};

use super::directions::WideRings;
use super::drawing::best_orientations;
use super::periphery::walk_around;
use super::system::RingSystem;
use super::tables::{Walk, longest_rows};
use super::unsure::{Stop, Unsure};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Conjugation, Valence, WorkElement};
use crate::fragment::elements::ring_priority;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::notation::labels::label_as_fused_ring;
use crate::reading::Refusal;

/// Whether a ring system has its numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub(crate) enum Numbering {
    /// Every atom on the outside has its number, and an atom inside too when it is the only one.
    Given,
    /// No atom has a label. A name that needs a position of this system has to be refused.
    Unsure(Unsure),
}

/// One way to number the system.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Path {
    outside: Vec<AtomId>,
    inside: Vec<AtomId>,
}

/// What decides between two paths. The lower one wins, and the fields are in the order of the
/// rules. `SortAtomSequences`
#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Score {
    /// The numbers of the heteroatoms, FR-5.4a.
    heteroatoms: Vec<usize>,
    /// The elements in the order of the numbers, FR-5.4b.
    elements: Vec<usize>,
    /// `false` for a fused carbon atom, FR-5.4c.
    fused_carbons: Vec<bool>,
    /// `false` for a fused atom, FR-5.4d.
    fused_atoms: Vec<bool>,
}

/// Gives the atoms of a fused ring system their numbers, and puts them in this order: first the
/// atoms on the outside, then the ones inside.
///
/// The labels that the atoms had are gone in any case. More than one atom inside gets no label,
/// because no rule here says which one comes first; OPSIN numbers them in the order of the text.
/// `FusedRingNumberer.numberFusedRing`
pub(crate) fn number_fused_rings(
    shop: &mut Workshop,
    fragment: FragmentId,
    budget: &mut Budget,
) -> Result<Numbering, Refusal> {
    let atoms = shop.fragment(fragment).atoms().to_vec();
    for atom in &atoms {
        shop.remove_locants(*atom, |_| true);
    }
    let path = match best_path(shop, fragment, budget) {
        Ok(path) => path,
        Err(Stop::Unsure(reason)) => return Ok(Numbering::Unsure(reason)),
        Err(Stop::Refused(refusal)) => return Err(refusal),
    };
    let mut order = path.outside.clone();
    let mut labelled = order.clone();
    if let [atom] = *path.inside.as_slice() {
        labelled.push(atom);
    }
    order.extend(path.inside);
    label_as_fused_ring(shop, &labelled)?;
    shop.reorder(fragment, &order)?;
    Ok(Numbering::Given)
}

fn is_fused_carbon(shop: &Workshop, atom: AtomId) -> bool {
    shop.atom(atom).element == Element::CARBON && shop.atom(atom).bonds().len() > 2
}

fn best_path(shop: &Workshop, fragment: FragmentId, budget: &mut Budget) -> Result<Path, Stop> {
    let system = RingSystem::find(shop, fragment, budget)?;
    let first = system.terminal_rings();
    let walks = first
        .into_iter()
        .map(|ring| Walk::from(shop, &system, ring))
        .collect::<Result<Vec<_>, _>>()?;
    let mut paths: Vec<Path> = Vec::new();
    let mut ends = Vec::new();
    let both = [WideRings::AsOpsin, WideRings::OnTheirSide];
    // Without a wide ring the second way is the same as the first.
    let ways = if system.has_wide_ring() { 2 } else { 1 };
    for wide in both.into_iter().take(ways) {
        let rows = longest_rows(&system, &walks, wide, budget)?;
        let mut own = Vec::new();
        for (drawing, corner) in best_orientations(&system, &walks, &rows)? {
            budget
                .spend(u64::try_from(shop.fragment(fragment).atoms().len()).unwrap_or(u64::MAX))?;
            let outside = walk_around(shop, &system, &drawing, corner)?;
            let path = Path::new(shop, fragment, outside);
            if !own.contains(&path) {
                own.push(path);
            }
        }
        let best = own.iter().map(|path| path.score(shop)).min();
        own.retain(|path| Some(path.score(shop)) == best);
        ends.push(best);
        paths.append(&mut own);
    }
    let same_score = ends.first() == ends.last();
    let mut paths = paths.into_iter();
    let first = paths.next().ok_or(Unsure::Choice)?;
    let own = first.shape(shop);
    for path in paths {
        budget.spend(u64::try_from(own.outside.len()).unwrap_or(u64::MAX))?;
        if !same_score || path.shape(shop) != own {
            return Err(Unsure::Choice.into());
        }
    }
    Ok(first)
}

/// What an atom is, for the comparison of two numberings.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Kind {
    element: Option<Element>,
    charge: i8,
    valence: Option<(bool, u8)>,
    is_conjugated: bool,
}

/// What an atom inside sees: its own colour, its kind and the colours of its neighbours. The colour
/// of an atom on the outside is its number.
type View = (Option<usize>, Kind, Vec<usize>);

/// Two numberings with the same shape turn into each other by a symmetry of the system, so it does
/// not matter which one is taken.
#[derive(Debug, PartialEq, Eq)]
struct Shape {
    /// The bonds between numbered atoms.
    bonds: BTreeSet<[usize; 2]>,
    /// The atoms on the outside in the order of their numbers.
    outside: Vec<Kind>,
    /// What the atoms inside see, in every round of [`Path::views`].
    inside: Vec<View>,
}

impl Path {
    fn new(shop: &Workshop, fragment: FragmentId, outside: Vec<AtomId>) -> Self {
        let own: BTreeSet<_> = outside.iter().copied().collect();
        let atoms = shop.fragment(fragment).atoms().iter().copied();
        let inside = atoms.filter(|atom| !own.contains(atom)).collect();
        Self { outside, inside }
    }

    fn atoms(&self) -> impl Iterator<Item = AtomId> {
        self.outside.iter().chain(&self.inside).copied()
    }

    fn score(&self, shop: &Workshop) -> Score {
        let numbered = self.atoms().filter(|atom| !is_fused_carbon(shop, *atom));
        let elements: Vec<_> = numbered.map(|atom| shop.atom(atom).element).collect();
        let hetero = elements.iter().enumerate();
        let hetero = hetero.filter(|(_, element)| **element != Element::CARBON);
        let place = |element: &WorkElement| element.known().and_then(ring_priority);
        Score {
            heteroatoms: hetero.map(|(number, _)| number).collect(),
            elements: elements
                .iter()
                .map(|element| place(element).unwrap_or(usize::MAX))
                .collect(),
            fused_carbons: self
                .atoms()
                .map(|atom| !is_fused_carbon(shop, atom))
                .collect(),
            fused_atoms: self
                .atoms()
                .map(|atom| shop.atom(atom).bonds().len() < 3)
                .collect(),
        }
    }

    fn shape(&self, shop: &Workshop) -> Shape {
        let numbers: BTreeMap<_, _> = self
            .outside
            .iter()
            .enumerate()
            .map(|(number, atom)| (*atom, number))
            .collect();
        let mut bonds = BTreeSet::new();
        for (atom, number) in &numbers {
            for other in shop.neighbours_inside(*atom) {
                if let Some(other) = numbers.get(&other) {
                    bonds.insert([*number.min(other), *number.max(other)]);
                }
            }
        }
        let outside = self.outside.iter().map(|atom| Kind::of(shop, *atom));
        Shape {
            bonds,
            outside: outside.collect(),
            inside: self.views(shop, numbers),
        }
    }

    /// Tells the atoms inside apart by what is around them.
    ///
    /// Each round sorts what the atoms see, and the place in that list is the new colour. So the
    /// result does not depend on the order of the atoms.
    fn views(&self, shop: &Workshop, numbers: BTreeMap<AtomId, usize>) -> Vec<View> {
        let first_colour = numbers.len();
        let mut colours = numbers;
        colours.extend(self.inside.iter().map(|atom| (*atom, first_colour)));
        let mut rounds = Vec::new();
        for _ in &self.inside {
            let view = |atom: &AtomId| -> View {
                let around = shop.neighbours_inside(*atom);
                let mut seen: Vec<_> = around
                    .filter_map(|other| colours.get(&other).copied())
                    .collect();
                seen.sort_unstable();
                (colours.get(atom).copied(), Kind::of(shop, *atom), seen)
            };
            let views: Vec<_> = self.inside.iter().map(view).collect();
            let mut sorted = views.clone();
            sorted.sort_unstable();
            for (atom, view) in self.inside.iter().zip(&views) {
                let place = sorted.partition_point(|other| other < view);
                colours.insert(*atom, first_colour + place);
            }
            rounds.append(&mut sorted);
        }
        rounds
    }
}

impl Kind {
    fn of(shop: &Workshop, atom: AtomId) -> Self {
        let atom = shop.atom(atom);
        Self {
            element: atom.element.known(),
            charge: atom.charge,
            valence: match atom.valence {
                Valence::Usual => None,
                Valence::AtLeast(valence) => Some((false, valence)),
                Valence::Exactly(valence) => Some((true, valence)),
            },
            is_conjugated: atom.conjugation == Conjugation::Pending,
        }
    }
}
