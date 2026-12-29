//! One interpretation of a name while the stages work on it.

use std::collections::{BTreeMap, BTreeSet};

use crate::budget::Budget;
use crate::draft::open_compounds::OpenCompounds;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::copy::Copies;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::reading::{Doubt, Refusal};
use crate::tree::arena::{NodeId, Tree};

/// The tree of a name and the fragments that it has given so far.
///
/// The stages change both together: a group of the tree owns a fragment, and moving a bracket
/// decides which fragments meet.
#[derive(Debug)]
pub(crate) struct Draft {
    pub(crate) tree: Tree,
    pub(crate) workshop: Workshop,
    /// What was unclear. The reader prefers an interpretation without doubts.
    pub(crate) doubts: Vec<Doubt>,
    /// How many of the doubts are about the structure alone. The words are clear then.
    pub(crate) structure_doubts: usize,
    /// Whether one of the doubts is that the ions do not cancel.
    pub(crate) has_open_charge: bool,
    /// Benzo rings whose heteroatoms have no position in the name, and no usual one either.
    pub(crate) open_benzo_rings: BTreeSet<NodeId>,
    /// Fragments that got a group for which the name gives no position.
    pub(crate) loosely_joined: BTreeSet<FragmentId>,
    /// Atoms whose configuration a table has and the name does not say, as in `proline`.
    pub(crate) assumed: BTreeSet<AtomId>,
    pub(crate) open_compounds: OpenCompounds,
    /// How many compounds stand side by side when nothing says why. The reader puts the number of
    /// an earlier interpretation here.
    pub(crate) side_by_side: Option<usize>,
    owned: BTreeMap<NodeId, Owned>,
    /// The fragment of each suffix that is not joined to its group yet.
    waiting: BTreeMap<NodeId, FragmentId>,
    chosen: BTreeMap<NodeId, Sites>,
    mirror_groups: u16,
}

/// The fragments of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Owned {
    main: FragmentId,
    suffixes: Vec<FragmentId>,
}

/// The atoms that a rule chose for a suffix or another part, when the name gives no position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Sites {
    /// Exactly these. `locantID`
    Fixed(Vec<AtomId>),
    /// This one, unless a later rule finds a better one. `defaultLocantID`
    Usual(AtomId),
}

impl Draft {
    pub(crate) fn new(tree: Tree) -> Self {
        Self {
            tree,
            workshop: Workshop::default(),
            doubts: Vec::new(),
            structure_doubts: 0,
            has_open_charge: false,
            open_benzo_rings: BTreeSet::new(),
            loosely_joined: BTreeSet::new(),
            assumed: BTreeSet::new(),
            open_compounds: OpenCompounds::default(),
            side_by_side: None,
            owned: BTreeMap::new(),
            waiting: BTreeMap::new(),
            chosen: BTreeMap::new(),
            mirror_groups: 0,
        }
    }

    /// Says which fragment holds the atoms of a group. The suffixes that the group had stay.
    ///
    /// After a merge the fragment that took the atoms has to be given to the group again.
    pub(crate) fn set_fragment(&mut self, group: NodeId, main: FragmentId) {
        let new = || Owned {
            main,
            suffixes: Vec::new(),
        };
        self.owned.entry(group).or_insert_with(new).main = main;
    }

    /// The fragment of a group, or `None` as long as it has none.
    pub(crate) fn fragment(&self, group: NodeId) -> Option<FragmentId> {
        Some(self.owned.get(&group)?.main)
    }

    /// The group that owns a fragment. `None` for a suffix and for a merged fragment.
    pub(crate) fn group_of(&self, fragment: FragmentId) -> Option<NodeId> {
        let mut owned = self.owned.iter();
        owned
            .find(|(_, owned)| owned.main == fragment)
            .map(|(group, _)| *group)
    }

    /// The fragments of the suffixes of a group, in the order of the name.
    pub(crate) fn suffixes(&self, group: NodeId) -> &[FragmentId] {
        self.owned
            .get(&group)
            .map_or(&[], |owned| owned.suffixes.as_slice())
    }

    /// Changes the list of the suffixes of a group. Refused for a group without a fragment.
    pub(crate) fn suffixes_mut(&mut self, group: NodeId) -> Result<&mut Vec<FragmentId>, Refusal> {
        let missing = || refused("a suffix has no group before it");
        let owned = self.owned.get_mut(&group).ok_or_else(missing)?;
        Ok(&mut owned.suffixes)
    }

    /// The fragment of one suffix. `None` for a suffix that adds no atoms, and when its atoms are
    /// already a part of the group. `suffix.getFrag`
    pub(crate) fn suffix_fragment(&self, suffix: NodeId) -> Option<FragmentId> {
        self.waiting.get(&suffix).copied()
    }

    /// Says which fragment holds the atoms of a suffix. The list of the group is not changed: see
    /// [`Draft::suffixes_mut`].
    pub(crate) fn set_suffix_fragment(&mut self, suffix: NodeId, fragment: Option<FragmentId>) {
        if let Some(fragment) = fragment {
            self.waiting.insert(suffix, fragment);
        } else {
            self.waiting.remove(&suffix);
        }
    }

    /// The atoms that were chosen for a part.
    pub(crate) fn sites(&self, node: NodeId) -> Option<&Sites> {
        self.chosen.get(&node)
    }

    /// Chooses the atoms of a part that has no position in the name.
    pub(crate) fn set_sites(&mut self, node: NodeId, sites: Sites) {
        self.chosen.insert(node, sites);
    }

    /// A new number for [`crate::StereoGroup::Racemic`] or [`crate::StereoGroup::Relative`], from
    /// 1. `BuildState.numRacGrps`
    pub(crate) fn new_mirror_group(&mut self) -> u16 {
        self.mirror_groups = self.mirror_groups.saturating_add(1);
        self.mirror_groups
    }

    /// Copies a part of the name with all it holds, its fragments, their suffixes and the bonds
    /// between them. The copy has no place in the tree yet.
    ///
    /// The labels of the groups get `primes` more sets of primes, and those of the suffixes stay.
    /// Refused when a bond leads out of the part. `FragmentManager.cloneElement`
    pub(crate) fn copy(
        &mut self,
        node: NodeId,
        primes: usize,
        budget: &mut Budget,
    ) -> Result<NodeId, Refusal> {
        let pairs = self.tree.copy(node, budget)?;
        let mut wanted = Vec::new();
        for (original, _) in &pairs {
            if let Some(owned) = self.owned.get(original) {
                wanted.push((owned.main, primes));
                wanted.extend(owned.suffixes.iter().map(|suffix| (*suffix, 0)));
            }
        }
        // The groups of a fused ring system can own the same fragment.
        let mut seen = BTreeSet::new();
        wanted.retain(|(fragment, _)| seen.insert(*fragment));
        let copies = self.workshop.copy_together(&wanted, budget)?;
        for (original, copy) in &pairs {
            self.copy_owned(*original, *copy, &copies)?;
        }
        let nothing = || refused("there is nothing to multiply");
        pairs.first().map(|(_, copy)| *copy).ok_or_else(nothing)
    }

    /// Gives a copied node the copies of what the original has outside the tree.
    fn copy_owned(
        &mut self,
        original: NodeId,
        copy: NodeId,
        copies: &Copies,
    ) -> Result<(), Refusal> {
        let missing = || refused("a multiplied part has atoms outside of it");
        if let Some(owned) = self.owned.get(&original) {
            let of = |fragment: &FragmentId| copies.fragment(*fragment).ok_or_else(missing);
            let main = of(&owned.main)?;
            let suffixes = owned.suffixes.iter().map(of).collect::<Result<_, _>>()?;
            self.owned.insert(copy, Owned { main, suffixes });
        }
        if let Some(suffix) = self.waiting.get(&original) {
            let suffix = copies.fragment(*suffix).ok_or_else(missing)?;
            self.waiting.insert(copy, suffix);
        }
        let of = |atom: &AtomId| copies.atom(*atom).ok_or_else(missing);
        let sites = match self.chosen.get(&original) {
            None => return Ok(()),
            Some(Sites::Usual(atom)) => Sites::Usual(of(atom)?),
            Some(Sites::Fixed(atoms)) => {
                Sites::Fixed(atoms.iter().map(of).collect::<Result<_, _>>()?)
            }
        };
        self.chosen.insert(copy, sites);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::atoms::WorkAtom;
    use crate::fragment::fragments::FragmentKind;
    use crate::locant::Locant;
    use crate::molecule::{BondOrder, Element};
    use crate::options::Limits;
    use crate::tree::arena::Node;
    use crate::tree::groups::{Group, GroupKind, GroupSubkind, Notation};
    use crate::tree::part::{BracketOrigin, Part};
    use crate::tree::suffix_names::SuffixName;
    use crate::tree::suffixes::{Suffix, SuffixKind, SuffixShape};

    fn budget() -> Budget {
        Budget::new(&Limits::default())
    }

    /// A group with one atom, inside `parent`.
    fn add_group(draft: &mut Draft, parent: NodeId, element: Element) -> (NodeId, AtomId) {
        let kind = GroupKind::Substituent;
        let group = Group::new(kind, GroupSubkind::Substituent, Notation::new("C"));
        let node = Node::new(Part::Group(Box::new(group)), element.symbol());
        let node = draft.tree.append_new(parent, node).unwrap();
        let fragment = draft.workshop.add_fragment(FragmentKind::Other);
        draft.set_fragment(node, fragment);
        (node, add_atom(draft, fragment, element))
    }

    fn add_atom(draft: &mut Draft, fragment: FragmentId, element: Element) -> AtomId {
        let atom = WorkAtom::new(element);
        draft
            .workshop
            .add_atom(fragment, atom, &mut budget())
            .unwrap()
    }

    fn add_bracket(draft: &mut Draft) -> NodeId {
        let bracket = Node::added(Part::Bracket(BracketOrigin::Written));
        draft.tree.append_new(Tree::root(), bracket).unwrap()
    }

    #[test]
    fn a_copied_bracket_has_fragments_and_bonds_of_its_own() {
        let mut draft = Draft::new(Tree::new("name"));
        let bracket = add_bracket(&mut draft);
        let (first, carbon) = add_group(&mut draft, bracket, Element::CARBON);
        let (second, oxygen) = add_group(&mut draft, bracket, Element::OXYGEN);
        let shop = &mut draft.workshop;
        shop.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        shop.add_locant(carbon, Locant::from_normal("1"));
        let suffix = shop.add_fragment(FragmentKind::Suffix);
        let nitrogen = add_atom(&mut draft, suffix, Element::NITROGEN);
        draft
            .workshop
            .add_locant(nitrogen, Locant::from_normal("N"));
        draft.suffixes_mut(first).unwrap().push(suffix);
        let part = Suffix::new(SuffixKind::Root, SuffixShape::Usual, SuffixName::Amine);
        let part = Node::new(Part::Suffix(Box::new(part)), "amine");
        let suffix_node = draft.tree.append_new(bracket, part).unwrap();
        draft.set_suffix_fragment(suffix_node, Some(suffix));
        draft.set_sites(second, Sites::Fixed(vec![carbon]));

        let copy = draft.copy(bracket, 1, &mut budget()).unwrap();
        assert_eq!(draft.tree.parent(copy), None);
        let [new_first, new_second, new_node] = draft.tree.children(copy)[..] else {
            panic!("two groups and a suffix");
        };
        let new_fragment = draft.fragment(new_first).unwrap();
        assert_ne!(Some(new_fragment), draft.fragment(first));
        assert_eq!(draft.group_of(new_fragment), Some(new_first));
        let shop = &draft.workshop;
        let primed = Locant::from_normal("1'");
        let new_carbon = shop.atom_at(new_fragment, &primed).unwrap();
        let neighbours: Vec<_> = shop.neighbours(new_carbon).collect();
        let new_oxygen = shop.fragment(draft.fragment(new_second).unwrap());
        assert_eq!(neighbours, new_oxygen.atoms());
        let [new_suffix] = draft.suffixes(new_first) else {
            panic!("one suffix");
        };
        assert_eq!(draft.suffix_fragment(new_node), Some(*new_suffix));
        let nitrogen = shop.atom_at(*new_suffix, &Locant::from_normal("N"));
        assert!(nitrogen.is_some());
        let sites = Sites::Fixed(vec![new_carbon]);
        assert_eq!(draft.sites(new_second), Some(&sites));
    }

    #[test]
    fn a_part_with_a_bond_to_the_outside_is_not_copied() {
        let mut draft = Draft::new(Tree::new("name"));
        let bracket = add_bracket(&mut draft);
        let (_, inside) = add_group(&mut draft, bracket, Element::CARBON);
        let (_, outside) = add_group(&mut draft, Tree::root(), Element::CARBON);
        draft
            .workshop
            .add_bond(inside, outside, BondOrder::Single)
            .unwrap();
        draft.copy(bracket, 0, &mut budget()).unwrap_err();
    }

    #[test]
    fn a_group_without_a_fragment_has_no_suffixes() {
        let mut draft = Draft::new(Tree::new("name"));
        let bracket = add_bracket(&mut draft);
        assert_eq!(draft.fragment(bracket), None);
        assert_eq!(draft.suffixes(bracket), []);
        draft.suffixes_mut(bracket).unwrap_err();
        assert_eq!([draft.new_mirror_group(), draft.new_mirror_group()], [1, 2]);
    }
}
