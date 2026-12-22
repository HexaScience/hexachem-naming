//! Groups with suffixes for tests, made from the words of the tables, and a comparison with a
//! structure that is written as text.

use std::sync::LazyLock;

use super::attach::attach_suffixes;
use super::make::{add_prefixes, make_fragments, take_hydroxy};
use super::parts::suffixes_after;
use super::sites::choose_sites;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Conjugation, WorkElement};
use crate::fragment::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::notation::draw;
use crate::options::Limits;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Labels, Notation};
use crate::tree::part::Part;
use crate::vocabulary::lookup::{Spelling, Vocabulary};
use crate::vocabulary::symbols::SymbolSet;

pub(crate) static WORDS: LazyLock<Vocabulary> = LazyLock::new(|| Vocabulary::load().unwrap());

/// Every kind of token.
static SYMBOLS: LazyLock<SymbolSet> = LazyLock::new(|| {
    let letters = (0..0x3000).filter_map(char::from_u32);
    letters
        .filter_map(|letter| WORDS.symbols().get(letter))
        .collect()
});

/// A word with one group and its suffixes.
#[derive(Debug)]
pub(crate) struct Sample {
    pub(crate) draft: Draft,
    pub(crate) parent: NodeId,
    pub(crate) group: NodeId,
    pub(crate) budget: Budget,
}

/// The first part of the tables with these letters that `wanted` accepts.
#[track_caller]
pub(crate) fn part_of(letters: &str, wanted: impl Fn(&Part) -> bool) -> Node {
    find_part(letters, wanted).unwrap_or_else(|| panic!("no word {letters}"))
}

fn find_part(letters: &str, wanted: impl Fn(&Part) -> bool) -> Option<Node> {
    let spelling = Spelling::new(letters);
    let found = WORDS.tokens_at(&spelling, 0, &SYMBOLS);
    let whole = found
        .iter()
        .filter(|found| spelling.text(0, found) == letters);
    let mut parts = whole.filter_map(|found| WORDS.token(found.token).part.clone());
    parts.find(wanted).map(|part| Node::new(part, letters))
}

impl Sample {
    fn with(node: Node) -> Self {
        let mut draft = Draft::new(Tree::new("test"));
        let parent = draft
            .tree
            .append_new(Tree::root(), Node::added(Part::Root))
            .unwrap();
        let mut budget = Budget::new(&Limits::default());
        let group = add_group(&mut draft, parent, node, &mut budget);
        Self {
            draft,
            parent,
            group,
            budget,
        }
    }

    /// A chain or a ring with numbers, such as ethane from `CC`.
    pub(crate) fn drawn(kind: GroupKind, subkind: GroupSubkind, structure: &str) -> Self {
        let mut group = Group::new(kind, subkind, Notation::new(structure));
        group.labels = Labels::Numeric;
        Self::with(Node::new(Part::Group(Box::new(group)), structure))
    }

    pub(crate) fn chain(structure: &str) -> Self {
        Self::drawn(GroupKind::Chain, GroupSubkind::AlkaneStem, structure)
    }

    pub(crate) fn ring(structure: &str) -> Self {
        Self::drawn(GroupKind::Ring, GroupSubkind::Ring, structure)
    }

    /// A group of the tables. An acid such as `phosphor` goes before a hydride with the same name.
    #[track_caller]
    pub(crate) fn word(letters: &str) -> Self {
        let is_acid = |part: &Part| {
            matches!(
                part.group().map(|group| group.kind),
                Some(
                    GroupKind::AcidStem
                        | GroupKind::NonCarboxylicAcid
                        | GroupKind::ChalcogenAcidStem
                )
            )
        };
        let acid = find_part(letters, is_acid);
        Self::with(acid.unwrap_or_else(|| part_of(letters, |part| part.group().is_some())))
    }

    /// Adds a suffix of the tables. `at` has its positions, separated by commas.
    #[track_caller]
    pub(crate) fn suffix(mut self, letters: &str, at: &str) -> Self {
        let mut node = part_of(letters, |part| matches!(part, Part::Suffix(_)));
        let positions = at.split(',').filter(|position| !position.is_empty());
        node.locants = positions.map(Locant::from_normal).collect();
        self.draft.tree.append_new(self.parent, node).unwrap();
        self
    }

    /// Puts the atoms of `sulfon` and the like in front of the last suffix.
    #[track_caller]
    pub(crate) fn prefix(mut self, letters: &str) -> Self {
        let node = part_of(letters, |part| matches!(part, Part::SuffixPrefix(_)));
        let Part::SuffixPrefix(prefix) = node.part else {
            panic!("no prefix {letters}");
        };
        let last = *self.suffixes().last().unwrap();
        let suffix = self.draft.tree.node_mut(last).part.suffix_mut().unwrap();
        suffix.prefix = Some(prefix);
        self
    }

    pub(crate) fn suffixes(&self) -> Vec<NodeId> {
        suffixes_after(&self.draft, self.group).collect()
    }

    pub(crate) fn fragment(&self) -> FragmentId {
        self.draft.fragment(self.group).unwrap()
    }

    /// The steps without infixes.
    fn run(&mut self) -> Result<(), Refusal> {
        let mut suffixes = self.suffixes();
        let (draft, budget) = (&mut self.draft, &mut self.budget);
        choose_sites(draft, self.group, &mut suffixes, budget)?;
        make_fragments(draft, self.group, &suffixes, &WORDS, budget)?;
        add_prefixes(draft, &suffixes, budget)?;
        take_hydroxy(draft, self.group, &suffixes, &WORDS, budget)?;
        attach_suffixes(draft, self.group, &suffixes, &WORDS, budget)
    }

    #[track_caller]
    pub(crate) fn built(mut self) -> Self {
        self.run().unwrap();
        self
    }

    #[track_caller]
    pub(crate) fn refusal(mut self) -> String {
        self.run().unwrap_err().to_string()
    }

    /// Compares all atoms of the group with a text. Open ends that are certain count.
    #[track_caller]
    pub(crate) fn gives(self, structure: &str) -> Self {
        check(&self.draft.workshop, self.fragment(), structure);
        self
    }

    #[track_caller]
    pub(crate) fn without_doubt(self) -> Self {
        assert_eq!(self.draft.doubts, []);
        self
    }

    #[track_caller]
    pub(crate) fn with_doubt(self) -> Self {
        assert_eq!(self.draft.doubts.len(), 1);
        self
    }

    /// Takes away the open ends of the group, which are all certain and single bonds.
    #[track_caller]
    pub(crate) fn ends_taken(mut self, count: usize) -> Self {
        let fragment = self.fragment();
        let ends = &mut self.draft.workshop.fragment_mut(fragment).open_ends;
        let is_usual =
            |end: &OpenEnd| end.order == BondOrder::Single && end.origin == EndOrigin::Named;
        assert!(ends.iter().all(is_usual));
        assert_eq!(ends.len(), count);
        ends.clear();
        self
    }

    /// The elements of the acid sites of the group, sorted.
    #[track_caller]
    pub(crate) fn acids(self, expected: &str) -> Self {
        let shop = &self.draft.workshop;
        let sites = &shop.fragment(self.fragment()).acid_sites;
        let symbol = |site: &AtomId| {
            assert!(shop.holds(*site));
            shop.atom(*site).element.known().unwrap().symbol()
        };
        let mut found: Vec<_> = sites.iter().map(symbol).collect();
        found.sort_unstable();
        assert_eq!(found.join(" "), expected);
        self
    }
}

/// Makes the fragment of a group with what the tables say about it.
pub(crate) fn add_group(
    draft: &mut Draft,
    parent: NodeId,
    node: Node,
    budget: &mut Budget,
) -> NodeId {
    let group = node.part.group().unwrap().clone();
    let node = draft.tree.append_new(parent, node).unwrap();
    let shop = &mut draft.workshop;
    let kind = FragmentKind::Group(group.kind, group.subkind);
    let id = draw::fragment(shop, kind, &group.structure, &group.labels, budget).unwrap();
    let atom = |rank: &_| shop.atom_of_rank(id, *rank).unwrap();
    let ends: Vec<_> = group.open_ends.iter().map(atom).collect();
    let sites: Vec<_> = group.acid_sites.iter().map(atom).collect();
    let fragment = shop.fragment_mut(id);
    fragment.acid_sites = sites;
    let end = |atom| OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named);
    fragment.open_ends.extend(ends.into_iter().map(end));
    shop.find_ring_atoms(id, budget).unwrap();
    draft.set_fragment(node, id);
    node
}

/// Whether a fragment has the structure of a text.
#[track_caller]
fn check(shop: &Workshop, fragment: FragmentId, structure: &str) {
    let mut expected = Workshop::default();
    let mut budget = Budget::new(&Limits::default());
    let text = Notation::new(structure);
    let kind = FragmentKind::Other;
    let wanted = draw::fragment(&mut expected, kind, &text, &Labels::None, &mut budget).unwrap();
    let atoms = shop.fragment(fragment).atoms();
    let wanted = expected.fragment(wanted).atoms();
    let mut pairs = Vec::new();
    let same = atoms.len() == wanted.len() && pair((shop, atoms), (&expected, wanted), &mut pairs);
    let looks: Vec<_> = atoms
        .iter()
        .map(|atom| {
            let near: Vec<_> = shop.neighbours(*atom).collect();
            (*atom, look(shop, *atom), near)
        })
        .collect();
    assert!(same, "not {structure}: {looks:?}");
}

type Look = (WorkElement, i8, u8, i32, Option<u16>, Conjugation);

fn look(shop: &Workshop, id: AtomId) -> Look {
    let atom = shop.atom(id);
    let hydrogens = shop.substitutable_hydrogens(id);
    let ends = shop.open_order(id);
    (
        atom.element,
        atom.charge,
        hydrogens,
        ends,
        atom.isotope,
        atom.conjugation,
    )
}

/// Pairs the atoms of two structures, one after the other, and goes back when no partner is left.
fn pair(
    ours: (&Workshop, &[AtomId]),
    theirs: (&Workshop, &[AtomId]),
    pairs: &mut Vec<(AtomId, AtomId)>,
) -> bool {
    let Some(&atom) = ours.1.get(pairs.len()) else {
        return true;
    };
    let order = |shop: &Workshop, first, second| {
        let bond = shop.bond_between(first, second)?;
        Some(shop.bond(bond).order)
    };
    for &partner in theirs.1 {
        let is_free = pairs.iter().all(|(_, taken)| *taken != partner);
        let fits = is_free
            && look(ours.0, atom) == look(theirs.0, partner)
            && pairs
                .iter()
                .all(|(old, taken)| order(ours.0, atom, *old) == order(theirs.0, partner, *taken));
        if fits {
            pairs.push((atom, partner));
            if pair(ours, theirs, pairs) {
                return true;
            }
            pairs.pop();
        }
    }
    false
}
