//! Whether a choice between atoms changes the structure. `AmbiguityChecker`

use std::collections::{BTreeMap, BTreeSet};

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, BondId, Conjugation};
use crate::fragment::symmetry::surroundings::Surroundings;
use crate::fragment::valence::OpenEnds;
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::reading::Refusal;

/// What atoms that cannot be told apart share: their surroundings, and the bonds that are still to
/// come. `AmbiguityChecker.getAtomEnviron`
type Likeness = (Option<usize>, i32);

/// What atoms with the same number of neighbours share.
type Shape = (Option<u8>, i32, i32, bool);

/// Whether it matters which `count` of these atoms are taken.
/// `AmbiguityChecker.isSubstitutionAmbiguous`
pub(crate) fn is_ambiguous(
    shop: &Workshop,
    atoms: &[AtomId],
    count: usize,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let Some(first) = atoms.first().filter(|_| atoms.len() > count) else {
        return Ok(false);
    };
    let entry = shop.fragment(shop.atom(*first).fragment()).entry;
    if entry.is_some_and(|entry| atoms.iter().take(count).all(|atom| *atom == entry)) {
        return Ok(false);
    }
    let different: BTreeSet<_> = atoms.iter().copied().collect();
    if different.len() == 1 {
        return Ok(false);
    }
    let all_or_one = count == 1 || count + 1 == atoms.len();
    Ok(!(all_or_one && are_alike(shop, atoms, budget)?))
}

/// Whether nothing tells these atoms apart. `AmbiguityChecker.allAtomsEquivalent`
pub(crate) fn are_alike(
    shop: &Workshop,
    atoms: &[AtomId],
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let surroundings = Surroundings::new(shop, atoms.iter().copied(), budget)?;
    let kinds = atoms
        .iter()
        .map(|atom| likeness(shop, &surroundings, *atom));
    Ok(kinds.collect::<BTreeSet<_>>().len() == 1)
}

/// Whether nothing tells these bonds apart. `AmbiguityChecker.allBondsEquivalent`
pub(crate) fn are_bonds_alike(
    shop: &Workshop,
    bonds: &[BondId],
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let ends = bonds.iter().map(|bond| shop.bond(*bond).ends());
    let surroundings = Surroundings::new(shop, ends.clone().flatten(), budget)?;
    let kinds = ends.map(|ends| {
        let mut kinds = ends.map(|atom| likeness(shop, &surroundings, atom));
        kinds.sort_unstable();
        kinds
    });
    Ok(kinds.collect::<BTreeSet<_>>().len() == 1)
}

/// The atoms that a name such as `octaethylporphyrin` most likely means: those of the only kind
/// that is there exactly as often as needed. The doubt stays.
/// `AmbiguityChecker.useAtomEnvironmentsToGivePlausibleSubstitution`
pub(crate) fn likely_places(
    shop: &Workshop,
    atoms: &[AtomId],
    count: usize,
    budget: &mut Budget,
) -> Result<Option<Vec<AtomId>>, Refusal> {
    let surroundings = Surroundings::new(shop, atoms.iter().copied(), budget)?;
    let mut kinds: BTreeMap<Likeness, Vec<AtomId>> = BTreeMap::new();
    for atom in atoms {
        let kind = likeness(shop, &surroundings, *atom);
        kinds.entry(kind).or_default().push(*atom);
    }
    match only(kinds.values().filter(|atoms| atoms.len() == count)) {
        Found::One(atoms) => return Ok(Some(atoms.clone())),
        // OPSIN goes on to the shape of the atoms in both cases.
        Found::Several => {}
        Found::None => {
            // Each atom can be there twice, as in cyclohexane.
            let twice = kinds.values().filter(|atoms| atoms.len() == count * 2);
            let single = twice.map(|atoms| {
                let mut seen = BTreeSet::new();
                let mut atoms = atoms.clone();
                atoms.retain(|atom| seen.insert(*atom));
                atoms
            });
            if let Found::One(atoms) = only(single.filter(|atoms| atoms.len() == count)) {
                return Ok(Some(atoms));
            }
        }
    }
    let mut shapes: BTreeMap<Shape, Vec<AtomId>> = BTreeMap::new();
    for atom in atoms {
        shapes.entry(shape(shop, *atom)).or_default().push(*atom);
    }
    match only(shapes.into_values().filter(|atoms| atoms.len() == count)) {
        Found::One(atoms) => Ok(Some(atoms)),
        Found::Several | Found::None => Ok(None),
    }
}

/// How many results a search has.
enum Found<T> {
    None,
    One(T),
    Several,
}

fn only<T>(mut results: impl Iterator<Item = T>) -> Found<T> {
    match (results.next(), results.next()) {
        (None, _) => Found::None,
        (Some(result), None) => Found::One(result),
        (Some(_), Some(_)) => Found::Several,
    }
}

fn likeness(shop: &Workshop, surroundings: &Surroundings, atom: AtomId) -> Likeness {
    (surroundings.environment(atom), shop.open_order(atom))
}

/// Tells the carbons of toluene's ring from its methyl group.
fn shape(shop: &Workshop, id: AtomId) -> Shape {
    let atom = shop.atom(id);
    let valence = shop.full_valence(id, OpenEnds::Counted);
    let free = valence - shop.bond_sum(id) - shop.open_order(id);
    let bonds = i32::try_from(atom.bonds().len()).unwrap_or(i32::MAX);
    let is_conjugated = atom.conjugation == Conjugation::Pending;
    let element = atom.element.known().map(Element::number);
    (element, valence, free.saturating_add(bonds), is_conjugated)
}
