//! Joins that take the place of a hydrogen, as in `2-methylpropane`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::substitution::{Demand, ValenceLimit};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait};
use crate::tree::part::{BracketOrigin, Part};

impl Draft {
    /// Joins a part to the atom at its position.
    /// `StructureBuildingMethods.performLocantedSubstitutiveOperations`
    pub(super) fn substitute_at_position(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let group = self.binding_group(unit)?;
        let fragment = self.fragment_of(group)?;
        let has_position = !self.tree.node(unit).locants.is_empty();
        if self.is_joined(group) || self.open_ends(fragment).is_empty() || !has_position {
            return Ok(());
        }
        self.combine_ends(group)?;
        if self.tree.node(unit).copies.is_some() {
            return self.multiply_and_substitute(unit, budget);
        }
        let [locant] = self.tree.node(unit).locants.as_slice() else {
            let title = self.title(group);
            return Err(refused(format!("\"{title}\" has too many positions")));
        };
        let Some(target) = self.target(unit, locant, budget)? else {
            let title = self.title(group);
            return Err(refused(format!(
                "nothing has the position {locant} of \"{title}\""
            )));
        };
        let locant = locant.clone();
        self.set_joined(group);
        let parent = self.workshop.atom(target).fragment();
        self.doubt_bracketed_root(unit, &locant, parent);
        let order = self.open_ends(fragment).first().map(|end| end.order);
        let is_single = order == Some(BondOrder::Single);
        // `C-hydroxycarbonimidoyl`
        let is_additive = is_single
            && self.has_trait(parent, GroupTrait::AdditiveBonds)
            && self
                .group_of(parent)
                .is_some_and(|parent| self.is_multiradical(parent))
            && self.workshop.open_order(target) > 0
            && self.workshop.fragment(parent).first_atom() == Some(target);
        if is_additive {
            return self.join_ends(fragment, parent, budget);
        }
        let target = if is_single && self.is_phospho(group) {
            hydroxy_beside(&self.workshop, target)
        } else {
            target
        };
        self.join_to_atom(fragment, target, budget)
    }

    /// Joins a part without a position to the best atom.
    /// `StructureBuildingMethods.performUnLocantedSubstitutiveOperations`
    pub(super) fn substitute_somewhere(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let group = self.binding_group(unit)?;
        let fragment = self.fragment_of(group)?;
        if self.is_joined(group) || self.open_ends(fragment).is_empty() {
            return Ok(());
        }
        if !self.tree.node(unit).locants.is_empty() {
            let title = self.title(group);
            return Err(refused(format!("the position of \"{title}\" was not used")));
        }
        self.combine_ends(group)?;
        if self.tree.node(unit).copies.is_some() {
            return self.multiply_and_substitute(unit, budget);
        }
        if self.is_perhalogeno(group) {
            self.halogenate(unit, fragment, budget)?;
            self.set_joined(group);
            return Ok(());
        }
        self.join_somewhere(&[unit], budget)
    }

    /// Replaces every hydrogen that is not on a characteristic group.
    /// `StructureBuildingMethods.performPerHalogenoSubstitution`
    fn halogenate(
        &mut self,
        unit: NodeId,
        halogen: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut places = Vec::new();
        for fragment in self.fragments_in_reach(unit) {
            self.place_with_doubts(fragment, budget)?;
            for atom in self.workshop.fragment(fragment).atoms() {
                let hydrogens = self.workshop.substitutable_hydrogens(*atom);
                if hydrogens > 0 && !self.workshop.is_characteristic(*atom) {
                    places.extend(std::iter::repeat_n(*atom, usize::from(hydrogens)));
                }
            }
        }
        let Some((first, others)) = places.split_first() else {
            let title = self.title_of(halogen);
            return Err(refused(format!("\"{title}\" finds no hydrogen to replace")));
        };
        let mut copies = Vec::new();
        for place in others {
            copies.push((self.workshop.copy_fragment(halogen, 0, budget)?, *place));
        }
        let all = std::iter::once((halogen, *first)).chain(copies.iter().copied());
        for (halogen, place) in all {
            let ends = &mut self.workshop.fragment_mut(halogen).open_ends;
            let end = ends.drain(..).next();
            let end = end.ok_or_else(|| refused("a halogen has no open end"))?;
            self.workshop.add_bond(end.atom, place, BondOrder::Single)?;
        }
        for (copy, _) in copies {
            self.workshop.absorb(copy, halogen)?;
        }
        Ok(())
    }

    /// Makes the copies of a part and joins each of them. All of them end up side by side in the
    /// tree. `StructureBuildingMethods.multiplyOutAndSubstitute`
    fn multiply_and_substitute(
        &mut self,
        unit: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        // While a copy is joined it is alone in its place, so that no copy binds to another one.
        let next = self.tree.next_sibling(unit);
        let next = next.ok_or_else(|| refused("nothing follows a multiplied part"))?;
        let locants = self.tree.node(unit).locants.clone();
        let (count, before) = self.take_multiplier(unit)?;
        if !locants.is_empty() && locants.len() != count {
            let title = self.unit_title(unit);
            let positions = locants.len();
            let reason =
                format!("\"{title}\" is there {count} times but has {positions} positions");
            return Err(refused(reason));
        }
        self.tree.detach(unit);
        // The last copy comes first.
        let mut units = Vec::new();
        for primes in (0..count).rev() {
            let current = if primes == 0 {
                unit
            } else {
                self.copy_with_primes(unit, primes, budget)?
            };
            units.push(current);
            if let Some(locant) = locants.get(primes) {
                self.tree.node_mut(current).locants = vec![locant.clone()];
                self.tree.put_before(next, current)?;
                self.substitute_at_position(current, budget)?;
                self.tree.detach(current);
            }
        }
        if let (true, Some(first)) = (locants.is_empty(), units.first()) {
            self.tree.put_before(next, *first)?;
            self.join_somewhere(&units, budget)?;
            self.tree.detach(*first);
        }
        for unit in units.iter().rev() {
            self.tree.put_before(next, *unit)?;
        }
        self.put_back(unit, &before)
    }

    /// Joins equal parts to the best atoms. The first of them is in the tree.
    /// `StructureBuildingMethods.performUnlocantedSubstitutiveOperations`
    fn join_somewhere(&mut self, units: &[NodeId], budget: &mut Budget) -> Result<(), Refusal> {
        let Some(first) = units.first().copied() else {
            return Ok(());
        };
        let group = self.binding_group(first)?;
        if self.is_perhalogeno(group) {
            let title = self.title(group);
            return Err(refused(format!("\"{title}\" cannot have a multiplier")));
        }
        self.combine_ends(group)?;
        let fragment = self.fragment_of(group)?;
        let Some(order) = self.open_ends(fragment).first().map(|end| end.order) else {
            return Ok(());
        };
        let count = units.len();
        let mut places = if order == BondOrder::Single && self.is_phospho(group) {
            let parent = self.fragments_in_reach(first).first().copied();
            parent.map_or_else(Vec::new, |parent| self.workshop.hydroxy_groups(parent))
        } else {
            Vec::new()
        };
        if places.len() < count {
            let found = self.places_in_reach(first, Demand::usual(count, order), budget)?;
            places = found.unwrap_or_default();
        }
        let Some(place) = places.first().copied() else {
            let title = self.title(group);
            return Err(refused(format!("no atom can take \"{title}\"")));
        };
        if self.workshop.is_ambiguous(&places, count, budget)? {
            let parent = self.title_of(self.workshop.atom(place).fragment());
            let reason = format!("Connection of {} to {parent}", self.title(group));
            self.doubt(reason);
            if count > 1
                && let Some(likely) = self.workshop.plausible_atoms(&places, count, budget)?
            {
                places = likely;
            }
        }
        if count == 1 && self.is_bare_amine_of_amino_acid(place, fragment) {
            let parent = self.title_of(self.workshop.atom(place).fragment());
            let reason = format!("Connection of {} to {parent}", self.title(group));
            self.doubt_structure(reason);
        }
        for (unit, place) in units.iter().zip(places) {
            let group = self.binding_group(*unit)?;
            self.combine_ends(group)?;
            let parent = self.workshop.atom(place).fragment();
            self.loosely_joined.insert(parent);
            self.join_to_atom(self.fragment_of(group)?, place, budget)?;
            self.set_joined(group);
        }
        Ok(())
    }

    /// Whether a group without a position goes to the nitrogen of an amino acid by the rule for acyl
    /// groups, though it is none. `nitrophenylalanine` is rather one with a nitro group on its ring.
    /// OPSIN says nothing.
    fn is_bare_amine_of_amino_acid(&self, place: AtomId, group: FragmentId) -> bool {
        let shop = &self.workshop;
        let parent = shop.atom(place).fragment();
        let is_entry = shop.fragment(parent).entry == Some(place);
        let amino_acid = self.group_of(parent).and_then(|parent| {
            let parent = self.tree.part(parent).group()?;
            (parent.kind == GroupKind::AminoAcid).then_some(())
        });
        let end = shop.fragment(group).open_ends.first().map(|end| end.atom);
        let is_acyl = end.is_some_and(|end| {
            let mut bonds = shop.atom(end).bonds().iter().map(|bond| shop.bond(*bond));
            bonds.any(|bond| {
                let other = shop.atom(bond.other_end(end)).element;
                bond.order == BondOrder::Double
                    && other.is_chalcogen()
                    && shop.atom(end).element != Element::NITROGEN
            })
        });
        is_entry && amino_acid.is_some() && !is_acyl
    }

    /// Notes that `4-oxo-4-phenyl-(butanamide)` rather means butanamide with both groups at 4. The
    /// rules take the next part for a position.
    fn doubt_bracketed_root(&mut self, unit: NodeId, locant: &Locant, parent: FragmentId) {
        let tree = &self.tree;
        let last = tree.siblings_after(unit).last();
        let is_written = |node: &NodeId| *tree.part(*node) == Part::Bracket(BracketOrigin::Written);
        let root = last
            .filter(is_written)
            .and_then(|last| tree.last_group(last));
        let root = root.filter(|root| {
            let above = tree.parent(*root).map(|above| tree.part(above));
            above == Some(&Part::Root)
        });
        let Some(root) = root.and_then(|root| self.fragment(root)) else {
            return;
        };
        if root != parent && self.workshop.atom_at(root, locant).is_some() {
            self.doubt(format!("the group with the position {locant}"));
        }
    }

    /// The atoms after a part that can take it. The groups in brackets come after the others, and
    /// an atom takes a higher valence only when no group has another place.
    /// `StructureBuildingMethods.findAtomsForSubstitution`
    fn places_in_reach(
        &self,
        unit: NodeId,
        demand: Demand,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        let reach = self.tree.groups_in_reach(unit);
        for groups in [&reach.likely, &reach.unlikely] {
            for limit in [ValenceLimit::Present, ValenceLimit::Any] {
                let demand = Demand { limit, ..demand };
                let found = self.places_in(groups, demand, budget)?;
                if found.is_some() {
                    return Ok(found);
                }
            }
        }
        Ok(None)
    }

    fn places_in(
        &self,
        groups: &[NodeId],
        demand: Demand,
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
        let is_root = |group: &NodeId| {
            let parent = self.tree.parent(*group);
            parent.is_some_and(|parent| *self.tree.part(parent) == Part::Root)
        };
        let mut had_root = false;
        for group in groups {
            let fragment = self.fragment_of(*group)?;
            let data = self.workshop.fragment(fragment);
            let mut atoms = data.atoms().to_vec();
            if is_root(group) {
                // All roots count as one group.
                if had_root {
                    continue;
                }
                had_root = true;
                for other in groups.iter().filter(|other| *other != group) {
                    if is_root(other) {
                        let other = self.fragment_of(*other)?;
                        atoms.extend(self.workshop.fragment(other).atoms());
                    }
                }
            }
            let shop = &self.workshop;
            let found = shop.atoms_among(&atoms, data.entry, demand, budget)?;
            if found.is_some() {
                return Ok(found);
            }
        }
        Ok(None)
    }

    fn is_phospho(&self, group: NodeId) -> bool {
        self.is_subkind(group, GroupSubkind::Phospho)
    }

    fn is_perhalogeno(&self, group: NodeId) -> bool {
        self.is_subkind(group, GroupSubkind::Perhalogeno)
    }

    fn is_subkind(&self, group: NodeId, subkind: GroupSubkind) -> bool {
        let group = self.tree.part(group).group();
        group.is_some_and(|group| group.subkind == subkind)
    }
}

/// The oxygen of the hydroxy group on an atom, which `phospho` binds to. The atom itself when it is
/// an oxygen or has no such group.
fn hydroxy_beside(shop: &Workshop, target: AtomId) -> AtomId {
    if shop.atom(target).element == Element::OXYGEN {
        return target;
    }
    let around: Vec<_> = shop.neighbours(target).collect();
    let found = shop.single_ends(&around, Element::OXYGEN);
    found.first().copied().unwrap_or(target)
}
