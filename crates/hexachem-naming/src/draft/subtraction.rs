//! `deoxy`, `anhydro`, `dehydro` and the prefixes that turn a ring atom back into carbon.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::doubt::is_ambiguous;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::terms::Subtraction;

impl Draft {
    /// Uses every subtractive prefix of a group, from right to left. Those without a position come
    /// after the others, in that order too. OPSIN walks a hash map there, so its order is by
    /// chance. The first part of `StructureBuildingMethods.resolveLocantedFeatures`
    pub(crate) fn subtract(
        &mut self,
        fragment: FragmentId,
        prefixes: &[(NodeId, Subtraction)],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut dehydro = Vec::new();
        let mut unplaced: Vec<(Subtraction, usize)> = Vec::new();
        for (node, prefix) in prefixes.iter().rev() {
            let locants = self.tree.node(*node).locants.clone();
            match (*prefix, locants.as_slice()) {
                (Subtraction::Deoxy(element), [locant]) => {
                    self.take_away(fragment, element, locant)?;
                }
                (Subtraction::Heteroatom(element), [locant]) => {
                    let atom = self.atom_at(fragment, locant)?;
                    if self.workshop.atom(atom).element != element {
                        let title = self.title_of(fragment);
                        let reason = format!("{title} has no {element} at {locant} to replace");
                        return Err(refused(reason));
                    }
                    self.make_carbon(atom);
                }
                (Subtraction::Deoxy(_) | Subtraction::Heteroatom(_), []) => {
                    match unplaced.iter_mut().find(|(other, _)| other == prefix) {
                        Some((_, count)) => *count += 1,
                        None => unplaced.push((*prefix, 1)),
                    }
                }
                (Subtraction::Anhydro, [from, to]) => self.close_ring(fragment, from, to)?,
                (Subtraction::Dehydro, [locant]) => dehydro.push(self.atom_at(fragment, locant)?),
                _ => {
                    let title = self.title(*node);
                    return Err(refused(format!("\"{title}\" needs other positions")));
                }
            }
            self.tree.detach(*node);
        }
        // What is at the end of a group goes before the ring atoms change.
        unplaced.sort_by_key(|(prefix, _)| matches!(prefix, Subtraction::Heteroatom(_)));
        for (prefix, count) in unplaced {
            self.subtract_unplaced(fragment, prefix, count, budget)?;
        }
        if dehydro.is_empty() {
            return Ok(());
        }
        let kind = self.workshop.fragment(fragment).kind;
        let is_sugar = matches!(kind, FragmentKind::Group(GroupKind::Carbohydrate, _));
        // The same position twice asks for a triple bond.
        let has_repeats = dehydro.iter().collect::<BTreeSet<_>>().len() != dehydro.len();
        if is_sugar && !has_repeats {
            self.make_ketones(fragment, &dehydro)
        } else {
            self.dehydrogenate(fragment, &dehydro)
        }
    }

    /// Removes a hydroxy group or the like.
    /// `StructureBuildingMethods.applySubtractivePrefix`
    pub(crate) fn take_away(
        &mut self,
        fragment: FragmentId,
        element: Element,
        locant: &Locant,
    ) -> Result<(), Refusal> {
        let atom = self.atom_at(fragment, locant)?;
        let gone = self.end_beside(fragment, atom, element)?;
        self.remove_end(gone);
        Ok(())
    }

    /// `applyUnlocantedSubtractivePrefixes` and `applyUnlocantedHeteroatomRemovalPrefixes`
    fn subtract_unplaced(
        &mut self,
        fragment: FragmentId,
        prefix: Subtraction,
        count: usize,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let shop = &self.workshop;
        let atoms = shop.fragment(fragment).atoms().iter().copied();
        let found = match prefix {
            Subtraction::Deoxy(element) => shop.hydroxy_like(atoms, element),
            Subtraction::Heteroatom(element) => atoms
                .filter(|atom| shop.atom(*atom).element == element)
                .collect(),
            Subtraction::Anhydro | Subtraction::Dehydro => Vec::new(),
        };
        if found.len() < count {
            let title = self.title_of(fragment);
            return Err(refused(format!("{title} has too few atoms to take away")));
        }
        if is_ambiguous(shop, &found, count, budget)? {
            self.doubt(format!("what is taken from {}", self.title_of(fragment)));
        }
        for atom in found.into_iter().take(count) {
            if matches!(prefix, Subtraction::Deoxy(_)) {
                self.remove_end(atom);
            } else {
                self.make_carbon(atom);
            }
        }
        Ok(())
    }

    /// `StructureBuildingMethods.applyAnhydroPrefix`
    fn close_ring(
        &mut self,
        fragment: FragmentId,
        from: &Locant,
        to: &Locant,
    ) -> Result<(), Refusal> {
        let [from, to] = [self.atom_at(fragment, from)?, self.atom_at(fragment, to)?];
        let gone = self.end_beside(fragment, from, Element::OXYGEN)?;
        self.workshop.remove_terminal(gone);
        let bridge = self.end_beside(fragment, to, Element::OXYGEN)?;
        self.workshop.add_bond(from, bridge, BondOrder::Single)?;
        Ok(())
    }

    fn end_beside(
        &self,
        fragment: FragmentId,
        atom: AtomId,
        element: Element,
    ) -> Result<AtomId, Refusal> {
        let around = self.workshop.neighbours(atom);
        let found = self.workshop.hydroxy_like(around, element);
        found.first().copied().ok_or_else(|| {
            let title = self.title_of(fragment);
            refused(format!("{title} has no {element} there to take away"))
        })
    }

    /// Removes an atom at the end. When it was an acid site, the atom beside it becomes one, as
    /// the anomeric carbon of a sugar.
    fn remove_end(&mut self, atom: AtomId) {
        let shop = &mut self.workshop;
        let neighbour = shop.neighbours(atom).next();
        if let Some(neighbour) = neighbour.filter(|_| shop.is_acid_site(atom)) {
            shop.drop_acid_site(atom);
            let fragment = shop.atom(atom).fragment();
            shop.fragment_mut(fragment).acid_sites.push(neighbour);
        }
        shop.remove_terminal(atom);
    }

    fn make_carbon(&mut self, atom: AtomId) {
        self.workshop.atom_mut(atom).element = Element::CARBON.into();
        self.workshop.remove_locants(atom, Locant::is_element);
    }

    /// `dehydro` on the hydroxy group of a sugar gives a ketone.
    fn make_ketones(&mut self, fragment: FragmentId, atoms: &[AtomId]) -> Result<(), Refusal> {
        for atom in atoms {
            let oxygen = self.end_beside(fragment, *atom, Element::OXYGEN)?;
            if let Some(bond) = self.workshop.bond_between(*atom, oxygen) {
                self.workshop.bond_mut(bond).order = BondOrder::Double;
            }
        }
        Ok(())
    }

    /// Two hydrogens less give a double bond, and a triple one where a double bond is.
    fn dehydrogenate(&mut self, fragment: FragmentId, atoms: &[AtomId]) -> Result<(), Refusal> {
        let shop = &mut self.workshop;
        let mut raised = Vec::new();
        let mut raised_twice = Vec::new();
        for atom in atoms {
            if shop.atom(*atom).conjugation == Conjugation::None {
                shop.atom_mut(*atom).conjugation = Conjugation::Pending;
                raised.push(*atom);
            } else {
                raised_twice.push(*atom);
            }
        }
        let is_pending = |atom: AtomId| shop.atom(atom).conjugation == Conjugation::Pending;
        let is_alone = |atom: &AtomId| !shop.neighbours(*atom).any(is_pending);
        if raised.iter().any(is_alone) {
            return Err(self.no_dehydro(fragment));
        }
        self.make_triple_bonds(fragment, raised_twice)
    }

    /// `StructureBuildingMethods.addDehydroInducedTripleBonds`
    fn make_triple_bonds(
        &mut self,
        fragment: FragmentId,
        mut atoms: Vec<AtomId>,
    ) -> Result<(), Refusal> {
        if atoms.iter().collect::<BTreeSet<_>>().len() != atoms.len() {
            return Err(self.no_dehydro(fragment));
        }
        while let Some(atom) = atoms.pop() {
            let mut around = self.workshop.neighbours(atom);
            let other = around.find(|other| atoms.contains(other));
            let bond = other.and_then(|other| self.workshop.bond_between(atom, other));
            drop(around);
            let (Some(other), Some(bond)) = (other, bond) else {
                return Err(self.no_dehydro(fragment));
            };
            atoms.retain(|left| *left != other);
            self.workshop.bond_mut(bond).order = BondOrder::Triple;
            for end in [atom, other] {
                self.workshop.atom_mut(end).conjugation = Conjugation::None;
            }
        }
        Ok(())
    }

    fn no_dehydro(&self, fragment: FragmentId) -> Refusal {
        let title = self.title_of(fragment);
        refused(format!("the positions of dehydro on {title} make no bond"))
    }
}
