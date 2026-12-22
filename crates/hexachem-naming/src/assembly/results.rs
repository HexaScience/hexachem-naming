//! What a joined word can still bind with: its open ends and its acid sites.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, OpenEnd};
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;

/// The fragments of some parts of the name, in the order of the tree. `BuildResults`
///
/// OPSIN copies the open ends and the acid sites. Here they are looked up in the fragments each
/// time, so they are never out of date.
#[derive(Debug, Clone, Default)]
pub(super) struct Results {
    fragments: Vec<FragmentId>,
    /// The fragments whose acid sites count: those of a root, and that of the last group.
    acids: Vec<FragmentId>,
}

/// Where an open end is kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct EndPlace {
    pub(super) fragment: FragmentId,
    pub(super) index: usize,
}

impl Results {
    pub(super) fn new(draft: &Draft, node: NodeId) -> Self {
        let tree = &draft.tree;
        let mut results = Self::default();
        let is_group = matches!(tree.part(node), Part::Group(_));
        for group in is_group
            .then_some(node)
            .into_iter()
            .chain(tree.groups(node))
        {
            let Some(fragment) = draft.fragment(group) else {
                continue;
            };
            if results.fragments.contains(&fragment) {
                continue;
            }
            results.fragments.push(fragment);
            let parent = tree.parent(group).map(|parent| tree.part(parent));
            let has_sites = !draft.workshop.fragment(fragment).acid_sites.is_empty();
            if has_sites && (parent == Some(&Part::Root) || tree.next_group(group).is_none()) {
                results.acids.push(fragment);
            }
        }
        results
    }

    /// Adds the fragments of another word. `BuildResults.mergeBuildResults`
    pub(super) fn merge(&mut self, other: &Self) {
        for (all, new) in [
            (&mut self.fragments, &other.fragments),
            (&mut self.acids, &other.acids),
        ] {
            for fragment in new {
                if !all.contains(fragment) {
                    all.push(*fragment);
                }
            }
        }
    }

    pub(super) fn fragments(&self) -> &[FragmentId] {
        &self.fragments
    }

    /// The places of all open ends.
    pub(super) fn ends(&self, shop: &Workshop) -> Vec<EndPlace> {
        let fragments = self.fragments.iter().copied();
        fragments
            .flat_map(|fragment| {
                let count = shop.fragment(fragment).open_ends.len();
                (0..count).map(move |index| EndPlace { fragment, index })
            })
            .collect()
    }

    /// An open end and its place, counted over all fragments.
    pub(super) fn end(
        &self,
        shop: &Workshop,
        index: usize,
    ) -> Result<(EndPlace, OpenEnd), Refusal> {
        let place = self.ends(shop).get(index).copied();
        let end = place.and_then(|place| Some((place, shop.end(place)?.clone())));
        end.ok_or_else(|| refused("a word has no open end to bind with"))
    }

    /// The acid sites that are still there.
    pub(super) fn acid_sites(&self, shop: &Workshop) -> Vec<AtomId> {
        let sites = self.acids.iter();
        let sites = sites.flat_map(|fragment| &shop.fragment(*fragment).acid_sites);
        sites.copied().filter(|atom| shop.holds(*atom)).collect()
    }

    /// Takes the first acid site.
    pub(super) fn take_acid_site(&self, shop: &mut Workshop) -> Result<AtomId, Refusal> {
        let site = self.acid_sites(shop).first().copied();
        let site = site.ok_or_else(|| refused("an acid has no hydroxy group left to bind with"))?;
        shop.drop_acid_site(site);
        Ok(site)
    }

    /// The sum of the charges. `BuildResults.getCharge`
    pub(super) fn charge(&self, shop: &Workshop) -> i32 {
        let fragments = self.fragments.iter();
        fragments.map(|fragment| shop.charge_of(*fragment)).sum()
    }
}

impl Workshop {
    pub(super) fn end(&self, place: EndPlace) -> Option<&OpenEnd> {
        self.fragment(place.fragment).open_ends.get(place.index)
    }

    pub(super) fn end_mut(&mut self, place: EndPlace) -> Option<&mut OpenEnd> {
        let fragment = self.fragment_mut(place.fragment);
        fragment.open_ends.get_mut(place.index)
    }

    pub(super) fn close_end(&mut self, place: EndPlace) {
        let ends = &mut self.fragment_mut(place.fragment).open_ends;
        if place.index < ends.len() {
            ends.remove(place.index);
        }
    }
}

impl Draft {
    /// Uses up an open end and gives its atom.
    pub(super) fn take_end(
        &mut self,
        results: &Results,
        index: usize,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        let (place, end) = results.end(&self.workshop, index)?;
        let atom = self.atom_of_end(&end, budget)?;
        self.workshop.close_end(place);
        Ok(atom)
    }

    /// Reads double and triple open ends as single ones, as in `ethylidene diacetate`.
    pub(super) fn split_ends(&mut self, results: &Results) {
        for place in results.ends(&self.workshop) {
            let order = self.workshop.end(place).map(|end| end.order);
            if order.is_some_and(|order| order != BondOrder::Single) {
                self.workshop.split_open_end(place.fragment, place.index);
            }
        }
    }

    /// Joins a word and gives what it can bind with.
    pub(super) fn join_word(
        &mut self,
        word: NodeId,
        budget: &mut Budget,
    ) -> Result<Results, Refusal> {
        self.join_parts(word, budget)?;
        Ok(Results::new(self, word))
    }
}
