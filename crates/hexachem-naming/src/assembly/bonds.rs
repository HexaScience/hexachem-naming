//! One bond between two fragments.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::open_ends::order_of;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{EndOrigin, FragmentId, OpenEnd};
use crate::fragment::valence::{OpenEnds, pairs};
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupSubkind, GroupTrait};

impl Draft {
    /// Joins the last open end of a group to one of its parent, and uses up both.
    /// `StructureBuildingMethods.joinFragmentsAdditively`
    pub(super) fn join_ends(
        &mut self,
        child: FragmentId,
        parent: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let child_ends = self.open_ends(child);
        let has_place = child_ends.iter().any(|end| end.locant.is_some());
        if has_place && self.has_subkind(child, GroupSubkind::EpoxyLike) {
            return Err(self.wrong_ends(child));
        }
        if child_ends.is_empty() || self.open_ends(parent).is_empty() {
            return Err(self.wrong_ends(child));
        }
        let index = self.parent_end(child, parent);
        let end = self.open_ends(parent).get(index).cloned();
        let end = end.ok_or_else(|| self.wrong_ends(parent))?;
        let to = self.atom_of_end(&end, budget)?;
        self.workshop.fragment_mut(parent).open_ends.remove(index);
        let index = self.child_end(child, end.order)?;
        let end = self.open_ends(child).get(index).cloned();
        let end = end.ok_or_else(|| self.wrong_ends(child))?;
        let from = self.atom_of_end(&end, budget)?;
        self.workshop.fragment_mut(child).open_ends.remove(index);
        self.workshop.add_bond(from, to, end.order)?;
        Ok(())
    }

    /// Joins the only open end of a group to an atom, where it takes the place of hydrogen.
    /// `StructureBuildingMethods.joinFragmentsSubstitutively`
    pub(super) fn join_to_atom(
        &mut self,
        child: FragmentId,
        target: AtomId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if self.has_subkind(child, GroupSubkind::EpoxyLike) {
            self.bridge(child, target, budget)?;
            return Ok(());
        }
        let [end] = self.open_ends(child) else {
            return Err(self.wrong_ends(child));
        };
        let mut end = end.clone();
        if end.order == BondOrder::Single && self.has_trait(child, GroupTrait::IminoLike) {
            end.order = BondOrder::Double;
        }
        let from = match end.origin {
            EndOrigin::Named => end.atom,
            EndOrigin::Assumed => self.choose_atom_of_end(&end, OpenEnds::Ignored, budget)?,
        };
        self.workshop.fragment_mut(child).open_ends.clear();
        if self.workshop.atom(target).element.is_chalcogen() {
            self.workshop.drop_acid_site(target);
        }
        self.workshop.add_bond(from, target, end.order)?;
        Ok(())
    }

    /// Makes one open end of several at the same atom, as in `methylenecyclohexane`. Refused when
    /// they are at different atoms.
    /// `checkAndApplySpecialCaseWhereOutAtomsCanBeCombinedOrThrow`
    pub(super) fn combine_ends(&mut self, group: NodeId) -> Result<(), Refusal> {
        let fragment = self.fragment_of(group)?;
        let is_bridge = self.has_subkind(fragment, GroupSubkind::EpoxyLike)
            || ["oxy", "thio", "seleno", "telluro"].contains(&self.title(group));
        let ends = self.open_ends(fragment);
        let [first, others @ ..] = ends else {
            return Ok(());
        };
        if others.is_empty() || is_bridge {
            return Ok(());
        }
        let atom = first.atom;
        if others.iter().any(|end| end.atom != atom) {
            return Err(self.wrong_ends(fragment));
        }
        let order = order_of(ends.iter().map(|end| pairs(end.order)).sum())?;
        self.workshop.fragment_mut(fragment).open_ends =
            vec![OpenEnd::new(atom, order, EndOrigin::Named)];
        Ok(())
    }

    pub(super) fn open_ends(&self, fragment: FragmentId) -> &[OpenEnd] {
        &self.workshop.fragment(fragment).open_ends
    }

    pub(super) fn has_trait(&self, fragment: FragmentId, asked: GroupTrait) -> bool {
        let group = self.group_of(fragment).map(|group| self.tree.part(group));
        let group = group.and_then(|part| part.group());
        group.is_some_and(|group| group.has(asked))
    }

    /// Whether a group joins several others, as `ethylene` does.
    pub(super) fn is_multiradical(&self, group: NodeId) -> bool {
        let group = self.tree.part(group).group();
        group.is_some_and(|group| group.joined_ends.is_some())
    }

    fn has_subkind(&self, fragment: FragmentId, subkind: GroupSubkind) -> bool {
        let group = self.group_of(fragment).map(|group| self.tree.part(group));
        let group = group.and_then(|part| part.group());
        group.is_some_and(|group| group.subkind == subkind)
    }

    /// The end of the parent that takes the child: the first one, unless the orders of the ends
    /// say more.
    fn parent_end(&self, child: FragmentId, parent: FragmentId) -> usize {
        let ends = self.open_ends(parent);
        if same_order(ends).is_some() {
            return 0;
        }
        let child_ends = self.open_ends(child);
        if let Some(order) = same_order(child_ends) {
            return ends.iter().position(|end| end.order == order).unwrap_or(0);
        }
        let first = child_ends.first().map(|end| end.order);
        if child_ends.len() != 2 {
            return ends
                .iter()
                .position(|end| Some(end.order) == first)
                .unwrap_or(0);
        }
        // Tells `ethane-1,2-diylbis(azanylylidenemethanylylidene)` from
        // `ethane-1,2-diylidenebis(azanylylidenemethanylylidene)`. As in OPSIN, only the group
        // before the child is asked.
        let before = self
            .group_of(child)
            .and_then(|group| self.tree.previous_group(group));
        let before = before.and_then(|group| self.fragment(group));
        let before = before.map(|fragment| self.open_ends(fragment));
        let order = before.filter(|ends| ends.len() > 1).and_then(same_order);
        match (order, ends.first()) {
            (Some(order), Some(first)) if first.order == order => {
                let other = ends.iter().position(|end| end.order != order);
                other.unwrap_or(0)
            }
            _ => 0,
        }
    }

    /// The last end of the child with this order. Several single ends at one atom become a double
    /// or triple one, as in `nitrilo`.
    fn child_end(&mut self, child: FragmentId, order: BondOrder) -> Result<usize, Refusal> {
        let ends = self.open_ends(child);
        if let Some(index) = ends.iter().rposition(|end| end.order == order) {
            return Ok(index);
        }
        let atom = ends.last().map(|end| end.atom);
        let mut sum = 0;
        for (index, end) in ends.iter().enumerate().rev() {
            sum += pairs(end.order);
            if Some(end.atom) != atom || sum > pairs(order) {
                break;
            }
            if sum == pairs(order) {
                let ends = &mut self.workshop.fragment_mut(child).open_ends;
                ends.truncate(index + 1);
                if let Some(end) = ends.last_mut() {
                    end.order = order;
                }
                return Ok(index);
            }
        }
        Err(self.wrong_ends(child))
    }

    fn wrong_ends(&self, fragment: FragmentId) -> Refusal {
        let title = self.title_of(fragment);
        let count = self.open_ends(fragment).len();
        refused(format!(
            "{title} cannot bind there with its {count} open ends"
        ))
    }
}

/// The order that all ends have. `None` when they differ, or when there are none.
fn same_order(ends: &[OpenEnd]) -> Option<BondOrder> {
    let first = ends.first()?.order;
    ends.iter().all(|end| end.order == first).then_some(first)
}
