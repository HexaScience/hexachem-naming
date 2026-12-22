//! Isotope terms on the atoms of a group, such as `2-14C` or `-d3`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, WorkAtom};
use crate::fragment::fragments::FragmentId;
use crate::fragment::substitution::Demand;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::isotopes::Isotopes;
use crate::tree::terms::IsotopeSystem;

/// The terms that a step uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Placed {
    WithPosition,
    WithoutPosition,
}

impl Draft {
    /// Uses the isotope terms of a group from right to left.
    /// `StructureBuildingMethods.applyIsotopeSpecifications`
    pub(crate) fn label_isotopes(
        &mut self,
        fragment: FragmentId,
        terms: &[(NodeId, IsotopeSystem)],
        used: Placed,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for (node, system) in terms.iter().rev() {
            let term = Isotopes::read(self.title(*node), *system)?;
            if term.locants.is_empty() == (used == Placed::WithPosition) {
                continue;
            }
            if !term.is_usual() {
                let title = self.title(*node);
                self.doubt(format!("{title} as the mass of an atom"));
            }
            let atoms = if term.locants.is_empty() {
                self.isotope_places(fragment, &term, budget)?
            } else {
                let atoms = term.locants.iter();
                let atoms: Vec<_> = atoms
                    .map(|locant| self.atom_at(fragment, locant))
                    .collect::<Result<_, _>>()?;
                let is_wrong = |atom: &AtomId| self.workshop.atom(*atom).element != term.element;
                if term.element != Element::HYDROGEN && atoms.iter().any(is_wrong) {
                    let title = self.title(*node);
                    let reason = format!("\"{title}\" names an atom of another element");
                    return Err(refused(reason));
                }
                atoms
            };
            for atom in atoms {
                if term.element == Element::HYDROGEN {
                    let mut hydrogen = WorkAtom::new(Element::HYDROGEN);
                    hydrogen.isotope = Some(term.mass);
                    let hydrogen = self.workshop.add_atom(fragment, hydrogen, budget)?;
                    self.workshop.add_bond(atom, hydrogen, BondOrder::Single)?;
                } else {
                    self.workshop.atom_mut(atom).isotope = Some(term.mass);
                }
            }
            self.tree.detach(*node);
        }
        Ok(())
    }

    /// The atoms for a term without a position.
    fn isotope_places(
        &mut self,
        fragment: FragmentId,
        term: &Isotopes,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let count = usize::from(term.count);
        let is_hydrogen = term.element == Element::HYDROGEN;
        let mut atoms = if is_hydrogen {
            let demand = Demand::usual(count, BondOrder::Single);
            let found = self.workshop.atoms_for(fragment, demand, budget)?;
            found.unwrap_or_default()
        } else {
            let atoms = self.workshop.fragment(fragment).atoms().iter().copied();
            atoms
                .filter(|atom| self.workshop.atom(*atom).element == term.element)
                .collect()
        };
        if atoms.len() < count {
            let title = self.title_of(fragment);
            let element = term.element;
            let reason = format!("{title} has too few atoms of {element} for its isotopes");
            return Err(refused(reason));
        }
        let is_usual = is_hydrogen && count == 1 && self.has_one_kind(fragment, &atoms);
        if self.workshop.is_ambiguous(&atoms, count, budget)? && !is_usual {
            let title = self.title_of(fragment);
            self.doubt(format!("the positions of the isotopes on {title}"));
        }
        atoms.truncate(count);
        Ok(atoms)
    }

    /// Whether the first atom stands for all others, as in `ethane-d` or `benzene-d` even when
    /// they have substituents. `StructureBuildingMethods.casIsotopeAmbiguitySpecialCase`
    fn has_one_kind(&self, fragment: FragmentId, places: &[AtomId]) -> bool {
        let shop = &self.workshop;
        let atoms = shop.fragment(fragment).atoms();
        let Some((first, others)) = atoms.split_first() else {
            return false;
        };
        if places.first() != Some(first) {
            return false;
        }
        let start = shop.atom(*first);
        if let [other] = others {
            return start.element == shop.atom(*other).element;
        }
        start.in_ring
            && others.iter().all(|other| {
                let atom = shop.atom(*other);
                atom.element == start.element
                    && atom.conjugation == start.conjugation
                    && shop.bond_sum_inside(*other) == shop.bond_sum_inside(*first)
            })
    }
}
