//! Names in which one group joins several equal ones, as in `4,4'-methylenedibenzoic acid`.

use super::parts::Pass;
use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::substitution::Demand;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::{InnerPositions, NodeId};
use crate::tree::groups::GroupTrait;
use crate::tree::part::Part;

/// Where the copies of a multiplied root bind.
#[derive(Debug)]
enum RootPlaces {
    /// The name does not say it.
    Usual,
    /// One for each copy that is still to come.
    Given(Vec<Locant>),
}

impl Draft {
    /// Joins the open ends of a group to the copies of the next part, and theirs to the copies of
    /// the part after it, until a root is reached.
    ///
    /// The recursion of OPSIN is a loop here. The copies of a part go into the tree at the end, so
    /// that they do not bind to each other.
    /// `StructureBuildingMethods.performMultiplicativeOperations`
    pub(super) fn join_multiplied(
        &mut self,
        group: NodeId,
        multiplied: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let unit = self.tree.parent(group).unwrap_or(group);
        let mut center = Results::new(self, unit);
        let mut multiplied = multiplied;
        let mut waiting = Vec::new();
        loop {
            let (outer, copies) = self.join_layer(&center, multiplied, budget)?;
            waiting.push((multiplied, copies));
            match outer.fragments().len() {
                0 => break,
                1 => {
                    let title = self.unit_title(multiplied);
                    return Err(refused(format!("only one \"{title}\" is multiplied")));
                }
                _ => {
                    multiplied = self.next_layer(multiplied)?;
                    center = outer;
                }
            }
        }
        for (original, copies) in waiting.into_iter().rev() {
            for copy in copies {
                self.tree.put_after(original, copy)?;
            }
        }
        Ok(())
    }

    /// Joins one part to every open end. Gives what can bind further, and the copies.
    fn join_layer(
        &mut self,
        center: &Results,
        multiplied: NodeId,
        budget: &mut Budget,
    ) -> Result<(Results, Vec<NodeId>), Refusal> {
        let count = self.tree.node_mut(multiplied).copies.take();
        let count = count.map_or(0, usize::from);
        let ends = center.ends(&self.workshop);
        if ends.len() != count {
            let title = self.unit_title(multiplied);
            let ends = ends.len();
            let reason = format!("\"{title}\" is there {count} times for {ends} open ends");
            return Err(refused(reason));
        }
        // The ends are used from the last to the first, so that the others keep their places.
        let mut places = match &self.tree.node(multiplied).inner {
            InnerPositions::None => None,
            InnerPositions::Usual => Some(RootPlaces::Usual),
            InnerPositions::Given(locants) if locants.len() == count => {
                Some(RootPlaces::Given(locants.clone()))
            }
            InnerPositions::Given(_) => {
                let title = self.unit_title(multiplied);
                let reason = format!("\"{title}\" does not have {count} positions");
                return Err(refused(reason));
            }
        };
        let mut outer = Results::default();
        let mut copies = Vec::new();
        for (primes, place) in ends.into_iter().enumerate().rev() {
            let current = if primes == 0 {
                multiplied
            } else {
                let copy = self.copy_with_primes(multiplied, primes, budget)?;
                copies.push(copy);
                copy
            };
            let target = self.inner_group(current, places.as_ref())?;
            let from = place.fragment;
            self.settle_center(from, budget)?;
            // Unsaturation can have moved the end to another atom, but not to another place.
            let end = self.workshop.end(place).cloned();
            let end = end.ok_or_else(|| refused("an open end was used twice"))?;
            let root = self.binding_group(current)?;
            if places.is_some() {
                // The root is not used again in this word, but can still bind to another one, as
                // in `methylenedisulfonyl dichloride`.
                self.set_joined(root);
            }
            match &mut places {
                Some(places) if !self.is_multiradical(target) => {
                    let to = self.root_atom(target, places, end.order, primes, budget)?;
                    let atom = self.atom_of_end(&end, budget)?;
                    self.workshop.close_end(place);
                    self.workshop.add_bond(atom, to, end.order)?;
                }
                Some(RootPlaces::Given(_)) => {
                    let title = self.title(target);
                    let reason = format!("\"{title}\" has open ends and needs no positions");
                    return Err(refused(reason));
                }
                Some(RootPlaces::Usual) | None => {
                    self.join_ends(from, self.fragment_of(target)?, budget)?;
                }
            }
            if self.tree.is_bracket(current) {
                // `bis((3-hydroxy-4-methoxyphenyl)methylene)`: the phenyl can bind now.
                self.join_inside(current, Pass::Unplaced, budget)?;
            }
            if places.is_none() {
                outer.merge(&Results::new(self, current));
            }
        }
        Ok((outer, copies))
    }

    /// Applies the parts without a position to the group in the middle, because unsaturation can
    /// change where its open ends are, as in `diazenyl`.
    fn settle_center(&mut self, center: FragmentId, budget: &mut Budget) -> Result<(), Refusal> {
        let Some(group) = self.group_of(center) else {
            return Ok(());
        };
        if !self.is_joined(group) {
            let unit = self.tree.parent(group);
            let unit = unit.ok_or_else(|| refused("a group is not in the name"))?;
            self.apply_unplaced_features(unit, budget)?;
            self.set_joined(group);
        }
        Ok(())
    }

    /// The part after a multiplied one. It has to have a multiplier too.
    fn next_layer(&self, multiplied: NodeId) -> Result<NodeId, Refusal> {
        let tree = &self.tree;
        let next = |node| {
            let mut after = tree.siblings_after(node);
            after.find(|other| tree.is_unit(*other))
        };
        let around = tree
            .parent(multiplied)
            .filter(|node| tree.is_bracket(*node));
        let found = next(multiplied).or_else(|| next(around?));
        let found = found.filter(|node| tree.node(*node).copies.is_some());
        found.ok_or_else(|| {
            let title = self.unit_title(multiplied);
            refused(format!("no multiplied part follows \"{title}\""))
        })
    }

    /// The group of a copy that binds to the middle.
    fn inner_group(&self, unit: NodeId, places: Option<&RootPlaces>) -> Result<NodeId, Refusal> {
        if !self.tree.is_bracket(unit) {
            return self.binding_group(unit);
        }
        if let Some(group) = self.first_multiradical(unit) {
            return Ok(group);
        }
        let groups: Vec<_> = self.tree.groups(unit).collect();
        let found = match places {
            Some(RootPlaces::Usual) => groups.last(),
            Some(RootPlaces::Given(locants)) => groups.iter().rev().find(|group| {
                let fragment = self.fragment(**group);
                let has = |locant| {
                    fragment.is_some_and(|part| self.workshop.atom_at(part, locant).is_some())
                };
                locants.iter().any(has)
            }),
            None => None,
        };
        found.copied().ok_or_else(|| {
            let title = self.unit_title(unit);
            refused(format!("\"{title}\" has no place for the group before it"))
        })
    }

    /// `StructureBuildingMethods.getFirstMultiValentGroup`
    fn first_multiradical(&self, bracket: NodeId) -> Option<NodeId> {
        let mut groups = self.tree.groups(bracket);
        groups.find(|group| {
            let fragment = self.fragment(*group);
            let count = fragment.map_or(0, |fragment| self.open_ends(fragment).len());
            self.is_multiradical(*group) && (count >= 2 || count >= 1 && self.is_joined(*group))
        })
    }

    /// The atom of a root that binds to the middle.
    fn root_atom(
        &mut self,
        root: NodeId,
        places: &mut RootPlaces,
        order: BondOrder,
        primes: usize,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        let fragment = self.fragment_of(root)?;
        if let RootPlaces::Given(locants) = places {
            for (index, locant) in locants.iter().enumerate().rev() {
                if let Some(atom) = self.workshop.atom_at(fragment, locant) {
                    locants.remove(index);
                    return Ok(atom);
                }
            }
            let title = self.title(root);
            return Err(refused(format!(
                "\"{title}\" does not have the given position"
            )));
        }
        let found = self.usual_root_atoms(root, order, primes, budget)?;
        let title = self.title(root);
        let Some(first) = found.first().copied() else {
            return Err(refused(format!("no atom of \"{title}\" can bind")));
        };
        if self.workshop.is_ambiguous(&found, 1, budget)? {
            let reason = format!("Connection to multiplied group: {title}");
            self.doubt(reason);
        }
        Ok(first)
    }

    /// The atoms of a root without a position. A chain that can join two groups, as in
    /// `oxydiethanol`, binds with its far end.
    /// `getPossibleAtomsForUnlocantedConnectionToMultipliedRoot`
    fn usual_root_atoms(
        &self,
        root: NodeId,
        order: BondOrder,
        primes: usize,
        budget: &mut Budget,
    ) -> Result<Vec<AtomId>, Refusal> {
        let fragment = self.fragment_of(root)?;
        let data = self.workshop.fragment(fragment);
        let before = self.tree.previous_leaf(root);
        let is_multiplied =
            before.is_some_and(|node| matches!(self.tree.part(node), Part::Multiplier(_)));
        if self.has_trait(fragment, GroupTrait::Joiner)
            && data.entry.is_none()
            && is_multiplied
            && let Some(end) = self.far_end(fragment, primes)
        {
            let demand = Demand::usual(1, order);
            let shop = &self.workshop;
            let found = shop.atoms_among(data.atoms(), Some(end), demand, budget)?;
            return Ok(found.unwrap_or_default());
        }
        self.workshop.atoms_for_one(fragment, order, budget)
    }

    /// The last atom of the chain that starts at `1`, when it has more than one.
    /// `getLocantOfEndOfChainIfGreaterThan1`
    fn far_end(&self, fragment: FragmentId, primes: usize) -> Option<AtomId> {
        let at = |number: usize| {
            let locant = Locant::from_normal(&number.to_string()).with_primes(primes);
            self.workshop.atom_at(fragment, &locant)
        };
        let mut last = at(1)?;
        let mut length = 1;
        while let Some(next) = at(length + 1) {
            if self.workshop.bond_between(last, next).is_none() {
                break;
            }
            length += 1;
            last = next;
        }
        (length > 1).then_some(last)
    }
}
