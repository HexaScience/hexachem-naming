//! What a substituent or a root changes on its own group, in the order of OPSIN.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::isotopes::Placed;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomMark;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;
use crate::tree::terms::{Heteroatom, IsotopeSystem, Subtraction};

/// The parts beside a group that change it, each kind in the order of the name.
#[derive(Debug, Default)]
struct Features {
    unsaturations: Vec<(NodeId, BondOrder)>,
    heteroatoms: Vec<(NodeId, Heteroatom)>,
    hydrogens: Vec<NodeId>,
    subtractions: Vec<(NodeId, Subtraction)>,
    isotopes: Vec<(NodeId, IsotopeSystem)>,
}

impl Draft {
    /// Uses the parts that have a position. They leave the tree.
    /// `StructureBuildingMethods.resolveLocantedFeatures`
    pub(crate) fn apply_placed_features(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let group = self.only_group(unit)?;
        let fragment = self.fragment_of(group)?;
        let features = self.features_of(unit, budget)?;
        self.subtract(fragment, &features.subtractions, budget)?;
        for node in features.hydrogens.iter().rev() {
            if let Some(locant) = self.only_locant(*node)? {
                self.hydrogenate_at(group, fragment, &locant)?;
                let atom = self.atom_at(fragment, &locant)?;
                if matches!(self.tree.part(*node), Part::Hydro(_)) {
                    let marks = &mut self.workshop.atom_mut(atom).marks;
                    marks.push(AtomMark::HydroAtPosition);
                }
                if *self.tree.part(*node) == Part::IndicatedHydrogen {
                    let known = &mut self.workshop.fragment_mut(fragment).indicated_hydrogens;
                    known.push(atom);
                }
                // Also the one of `quinolin-4(4H)-one`.
                if matches!(
                    self.tree.part(*node),
                    Part::IndicatedHydrogen | Part::AddedHydrogen
                ) {
                    let marks = &mut self.workshop.atom_mut(atom).marks;
                    marks.push(AtomMark::IndicatedInName);
                }
                self.tree.detach(*node);
            }
        }
        for (node, order) in features.unsaturations.iter().rev() {
            if *order != BondOrder::Single {
                let Some(locant) = self.only_locant(*node)? else {
                    continue;
                };
                self.unsaturate_at(fragment, &locant, *order)?;
            }
            self.tree.detach(*node);
        }
        for (node, heteroatom) in features.heteroatoms.iter().rev() {
            if let Some(locant) = self.only_locant(*node)? {
                self.replace_at(fragment, &locant, heteroatom, budget)?;
                self.tree.detach(*node);
            }
        }
        self.label_isotopes(fragment, &features.isotopes, Placed::WithPosition, budget)
    }

    /// Uses the parts without a position, and gives an atom to each open end. They leave the tree.
    /// `StructureBuildingMethods.resolveUnLocantedFeatures`
    pub(crate) fn apply_unplaced_features(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let group = self.only_group(unit)?;
        let fragment = self.fragment_of(group)?;
        let features = self.features_of(unit, budget)?;
        let unsaturations = features.unsaturations.iter().map(|(node, _)| *node);
        let heteroatoms = features.heteroatoms.iter().map(|(node, _)| *node);
        for node in unsaturations
            .chain(heteroatoms)
            .chain(features.hydrogens.iter().copied())
        {
            self.tree.detach(node);
        }
        if !features.hydrogens.is_empty() {
            self.hydrogenate(fragment, &features.hydrogens, budget)?;
        }
        let orders = features.unsaturations.iter().map(|(_, order)| *order);
        self.unsaturate(fragment, &orders.collect::<Vec<_>>(), budget)?;
        let heteroatoms = features.heteroatoms.into_iter().map(|(_, atom)| atom);
        self.replace_somewhere(fragment, &heteroatoms.collect::<Vec<_>>(), budget)?;
        let isotopes = &features.isotopes;
        self.label_isotopes(fragment, isotopes, Placed::WithoutPosition, budget)?;
        self.settle_ends(fragment, budget)
    }

    fn only_group(&self, unit: NodeId) -> Result<NodeId, Refusal> {
        let children = self.tree.children(unit).iter().copied();
        let mut groups = children.filter(|child| matches!(self.tree.part(*child), Part::Group(_)));
        match (groups.next(), groups.next()) {
            (Some(group), None) => Ok(group),
            _ => Err(refused(
                "a part of the name does not have exactly one group",
            )),
        }
    }

    /// The position of a part that can have only one.
    fn only_locant(&self, node: NodeId) -> Result<Option<Locant>, Refusal> {
        match self.tree.node(node).locants.as_slice() {
            [] => Ok(None),
            [locant] => Ok(Some(locant.clone())),
            _ => {
                let title = self.title(node);
                Err(refused(format!("\"{title}\" has too many positions")))
            }
        }
    }

    fn features_of(&self, unit: NodeId, budget: &mut Budget) -> Result<Features, Refusal> {
        let mut features = Features::default();
        for child in self.tree.children(unit) {
            budget.spend(1)?;
            let part = self.tree.part(*child);
            if let Part::Unsaturation(order) = part {
                features.unsaturations.push((*child, *order));
            } else if let Part::Heteroatom(heteroatom) = part {
                features.heteroatoms.push((*child, heteroatom.clone()));
            } else if let Part::Subtraction(subtraction) = part {
                features.subtractions.push((*child, *subtraction));
            } else if let Part::WrittenIsotopes(system) = part {
                features.isotopes.push((*child, *system));
            } else if matches!(
                part,
                Part::Hydro(_) | Part::IndicatedHydrogen | Part::AddedHydrogen
            ) {
                features.hydrogens.push(*child);
            }
        }
        Ok(features)
    }
}
