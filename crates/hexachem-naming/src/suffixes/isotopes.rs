//! Isotopes in the atoms of a suffix, as in `ethan(18O)ol`.

use super::parts::{doubt, refused, title};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, WorkAtom};
use crate::fragment::fragments::FragmentId;
use crate::fragment::substitution::Demand;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::isotopes::Isotopes;
use crate::tree::part::Part;
use crate::tree::terms::IsotopeSystem;

/// Whether an isotope term has to belong to the suffix beside it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fit {
    /// A term of the IUPAC in front of the suffix.
    Needed,
    /// A term of the Boughton system behind the suffix. It can also be meant for the group, and
    /// then it stays in the tree.
    Tried,
}

/// Applies the isotope terms beside a suffix to its atoms, which are not joined to the group yet.
pub(super) fn apply_isotopes(
    draft: &mut Draft,
    suffix: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(fragment) = draft.suffix_fragment(suffix) else {
        return Ok(());
    };
    let system_of = |draft: &Draft, node: Option<NodeId>| {
        let node = node?;
        if let Part::WrittenIsotopes(system) = draft.tree.part(node) {
            Some((node, *system))
        } else {
            None
        }
    };
    match system_of(draft, draft.tree.next_sibling(suffix)) {
        Some((term, IsotopeSystem::Boughton)) => {
            let isotopes = Isotopes::read(&draft.tree.node(term).text, IsotopeSystem::Boughton)?;
            // One with a position is most likely meant for the group.
            if isotopes.locants.is_empty()
                && place(draft, (suffix, fragment), &isotopes, Fit::Tried, budget)?
            {
                draft.tree.detach(term);
            }
        }
        Some((_, IsotopeSystem::Iupac)) => {
            let name = title(draft, suffix);
            return Err(refused(format!("an isotope behind -{name} fits nothing")));
        }
        None => {}
    }
    while let Some((term, IsotopeSystem::Iupac)) =
        system_of(draft, draft.tree.previous_sibling(suffix))
    {
        let isotopes = Isotopes::read(&draft.tree.node(term).text, IsotopeSystem::Iupac)?;
        place(draft, (suffix, fragment), &isotopes, Fit::Needed, budget)?;
        draft.tree.detach(term);
    }
    Ok(())
}

/// Gives the mass to the atoms, or `false` when the suffix does not have enough of them.
/// `SuffixApplier.applyIsotopeToSuffix`
fn place(
    draft: &mut Draft,
    (suffix, fragment): (NodeId, FragmentId),
    isotopes: &Isotopes,
    fit: Fit,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let is_hydrogen = isotopes.element == Element::HYDROGEN;
    let atoms = if isotopes.locants.is_empty() {
        let count = usize::from(isotopes.count);
        let found = unnumbered(draft, fragment, isotopes, budget)?;
        if found.len() < count {
            return match fit {
                Fit::Tried => Ok(false),
                Fit::Needed => {
                    let symbol = isotopes.element.symbol();
                    let name = title(draft, suffix);
                    Err(refused(format!("-{name} does not have {count} {symbol}")))
                }
            };
        }
        if draft.workshop.is_ambiguous(&found, count, budget)? {
            let name = title(draft, suffix);
            doubt(draft, format!("the place of an isotope in -{name}"));
        }
        found.into_iter().take(count).collect()
    } else {
        numbered(draft, fragment, isotopes)?
    };
    if !isotopes.is_usual() {
        let (mass, symbol) = (isotopes.mass, isotopes.element.symbol());
        doubt(draft, format!("{mass}{symbol} as the mass of an atom"));
    }
    for atom in atoms {
        let shop = &mut draft.workshop;
        if is_hydrogen {
            let mut hydrogen = WorkAtom::new(Element::HYDROGEN);
            hydrogen.role = shop.atom(atom).role;
            hydrogen.isotope = Some(isotopes.mass);
            let hydrogen = shop.add_atom(fragment, hydrogen, budget)?;
            shop.add_bond(atom, hydrogen, BondOrder::Single)?;
        } else {
            shop.atom_mut(atom).isotope = Some(isotopes.mass);
        }
    }
    Ok(true)
}

/// The atoms that can have the isotope, or none when there are too few. A hydrogen needs an atom
/// that has room for it.
fn unnumbered(
    draft: &Draft,
    fragment: FragmentId,
    isotopes: &Isotopes,
    budget: &mut Budget,
) -> Result<Vec<AtomId>, Refusal> {
    let shop = &draft.workshop;
    // The first atom is the place for the group.
    let atoms: Vec<_> = shop
        .fragment(fragment)
        .atoms()
        .iter()
        .skip(1)
        .copied()
        .collect();
    if isotopes.element == Element::HYDROGEN {
        let demand = Demand::usual(usize::from(isotopes.count), BondOrder::Single);
        let found = shop.atoms_among(&atoms, None, demand, budget)?;
        return Ok(found.unwrap_or_default());
    }
    let is_wanted = |atom: &AtomId| shop.atom(*atom).element == isotopes.element;
    Ok(atoms.into_iter().filter(is_wanted).collect())
}

fn numbered(
    draft: &Draft,
    fragment: FragmentId,
    isotopes: &Isotopes,
) -> Result<Vec<AtomId>, Refusal> {
    let shop = &draft.workshop;
    let symbol = isotopes.element.symbol();
    let atoms = isotopes.locants.iter().map(|locant| {
        let atom = shop.atom_at(fragment, locant);
        let fits = |atom: &AtomId| {
            isotopes.element == Element::HYDROGEN || shop.atom(*atom).element == isotopes.element
        };
        let missing = || refused(format!("the suffix has no {symbol} at {locant}"));
        atom.filter(fits).ok_or_else(missing)
    });
    atoms.collect()
}
