//! The atoms and the double bonds that can have a configuration.

use std::collections::{BTreeMap, BTreeSet};

use super::environments::Environments;
use super::picture::{Picture, Spot};
use crate::budget::Budget;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

/// The elements that are a centre with four neighbours.
const WITH_FOUR: [Element; 10] = [
    Element::BORON,
    Element::CARBON,
    Element::SILICON,
    Element::GERMANIUM,
    Element::TIN,
    Element::NITROGEN,
    Element::PHOSPHORUS,
    Element::ARSENIC,
    Element::SULFUR,
    Element::SELENIUM,
];

/// The elements whose hydrogens and charges move from one neighbour to another.
const WITH_MOBILE_NEIGHBOURS: [Element; 5] = [
    Element::NITROGEN,
    Element::PHOSPHORUS,
    Element::ARSENIC,
    Element::SULFUR,
    Element::SELENIUM,
];

const CHALCOGENS: [Element; 4] = [
    Element::OXYGEN,
    Element::SULFUR,
    Element::SELENIUM,
    Element::TELLURIUM,
];

/// Why an atom is a centre.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CentreKind {
    /// Its neighbours are all different.
    Own,
    /// Two neighbours are alike, and only other centres behind them can tell them apart.
    Dependent,
}

/// Whether an atom has the shape and the neighbours of a centre. Whether the neighbours differ is
/// another question. `StereoAnalyser.isPossiblyStereogenic`
pub(super) fn could_be_centre(picture: &Picture, spot: Spot) -> bool {
    is_tetrahedral(picture, spot) && !has_mobile_neighbours(picture, spot)
}

/// About the atoms of table 8 of the InChI manual. `StereoAnalyser.isKnownPotentiallyStereogenic`
pub(super) fn is_tetrahedral(picture: &Picture, spot: Spot) -> bool {
    let atom = picture.at(spot);
    let Some(element) = atom.element else {
        return false;
    };
    let sum = picture.bond_sum(spot);
    match atom.bonds.len() {
        4 => WITH_FOUR.contains(&element),
        3 => match element {
            // Three neighbours and the lone pair.
            Element::SULFUR | Element::SELENIUM => sum == 4 || (atom.charge == 1 && sum == 3),
            Element::PHOSPHORUS | Element::ARSENIC => sum == 3,
            // In a ring of three atoms the lone pair cannot turn to the other side.
            Element::NITROGEN => {
                atom.charge == 0 && sum == 3 && neighbours_are_joined(picture, spot)
            }
            _ => false,
        },
        _ => false,
    }
}

fn neighbours_are_joined(picture: &Picture, spot: Spot) -> bool {
    let mut around = picture.neighbours(spot);
    let all = around.clone();
    around.any(|one| {
        let mut others = picture.neighbours(one);
        others.any(|other| all.clone().any(|neighbour| neighbour == other))
    })
}

/// Whether a hydrogen or a charge can move so that two neighbours become alike.
///
/// OPSIN compares the isotope of the atom itself and not those of the neighbours, so a phosphate
/// with three isotopes of oxygen is no centre. It stays so: the hydrogens decide which oxygen
/// comes first there, and they move. `StereoAnalyser.isAchiralDueToResonanceOrTautomerism`
pub(super) fn has_mobile_neighbours(picture: &Picture, spot: Spot) -> bool {
    let element = picture.at(spot).element;
    if !element.is_some_and(|element| WITH_MOBILE_NEIGHBOURS.contains(&element)) {
        return false;
    }
    let mut ends = Vec::new();
    for neighbour in picture.neighbours(spot) {
        let data = picture.at(neighbour);
        let Some(element) = data.element else {
            continue;
        };
        if element == Element::HYDROGEN && data.bonds.len() == 1 {
            return true;
        }
        let mut others = picture.neighbours(neighbour);
        if (CHALCOGENS.contains(&element) || element == Element::NITROGEN)
            && others.all(|other| other == spot || picture.is_hydrogen(other))
        {
            if ends.contains(&element) {
                return true;
            }
            ends.push(element);
        }
    }
    false
}

/// The centres: first those with four different neighbours, then those that depend on them.
/// `StereoAnalyser.findStereoCentres`
pub(super) fn find_centres(
    picture: &Picture,
    environments: &Environments,
    budget: &mut Budget,
) -> Result<Vec<(Spot, CentreKind)>, Refusal> {
    let possible = picture
        .spots()
        .filter(|spot| could_be_centre(picture, *spot));
    let (own, others): (Vec<_>, Vec<_>) = possible.partition(|spot| {
        let around: Vec<_> = picture.neighbours(*spot).collect();
        pairs_alike(&around, environments).is_empty()
    });
    let known: BTreeSet<_> = own.iter().copied().collect();
    let mut found: Vec<_> = own.iter().map(|spot| (*spot, CentreKind::Own)).collect();
    for spot in others {
        if is_dependent(picture, environments, spot, &known, budget)? {
            found.push((spot, CentreKind::Dependent));
        }
    }
    Ok(found)
}

/// For each neighbour the next one that is like it.
fn pairs_alike(around: &[Spot], environments: &Environments) -> Vec<[Spot; 2]> {
    let numbered = around.iter().enumerate();
    let pairs = numbered.filter_map(|(number, one)| {
        let mut later = around.iter().skip(number + 1);
        let twin = later.find(|other| environments.same(*one, **other))?;
        Some([*one, *twin])
    });
    pairs.collect()
}

/// A part of rule 2 of doi 10.1021/ci00016a003. `StereoAnalyser.findParaStereoCentres`
fn is_dependent(
    picture: &Picture,
    environments: &Environments,
    spot: Spot,
    known: &BTreeSet<Spot>,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let around: Vec<_> = picture.neighbours(spot).collect();
    let pairs = pairs_alike(&around, environments);
    if around.len() != 4 || pairs.len() > 2 {
        return Ok(false);
    }
    for pair in pairs {
        if !leads_to_centre(picture, pair, spot, known, budget)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether one of two branches holds a centre before the two meet.
/// `StereoAnalyser.branchesHaveTrueStereocentre`
fn leads_to_centre(
    picture: &Picture,
    branches: [Spot; 2],
    start: Spot,
    known: &BTreeSet<Spot>,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let mut seen = BTreeSet::from([start]);
    let mut layer = branches.to_vec();
    while !layer.is_empty() {
        let mut met: BTreeMap<Spot, usize> = BTreeMap::new();
        for spot in &layer {
            *met.entry(*spot).or_default() += 1;
        }
        let mut next = Vec::new();
        for spot in layer {
            budget.spend(1)?;
            if known.contains(&spot) {
                return Ok(true);
            }
            // The branches meet at an atom that is there twice, and end.
            if met.get(&spot) == Some(&1) {
                next.extend(
                    picture
                        .neighbours(spot)
                        .filter(|other| !seen.contains(other)),
                );
                seen.insert(spot);
            }
        }
        layer = next;
    }
    Ok(false)
}

/// Whether the two sides of a bond can be told apart at both ends. The size of a ring that holds
/// the bond is not looked at. `StereoAnalyser.findStereoBonds`
pub(super) fn has_sides(
    picture: &Picture,
    environments: &Environments,
    order: BondOrder,
    [from, to]: [Spot; 2],
) -> bool {
    order == BondOrder::Double
        && [(from, to), (to, from)].into_iter().all(|(end, other)| {
            let mut around = picture.neighbours(end).filter(|spot| *spot != other);
            match (around.next(), around.next(), around.next()) {
                (Some(one), Some(two), None) => !environments.same(one, two),
                // The lone pair of nitrogen stands at the second place.
                (Some(_), None, None) => {
                    let atom = picture.at(end);
                    let is_nitrogen = atom.element == Some(Element::NITROGEN);
                    is_nitrogen && atom.charge == 0 && picture.bond_sum(end) == 3
                }
                _ => false,
            }
        })
}
