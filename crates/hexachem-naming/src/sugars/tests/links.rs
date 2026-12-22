//! `D` and `L`, with the cases of OPSIN's `ComponentProcessorTest`, and linkages.

use super::names::{add_parts, budget, locant};
use crate::draft::Draft;
use crate::fragment::fragments::{EndOrigin, FragmentKind, OpenEnd};
use crate::locant::Locant;
use crate::molecule::{BondOrder, StereoGroup, Turn};
use crate::notation::draw::fragment;
use crate::reading::Refusal;
use crate::sugars::{linkages, series, stems};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::terms::{Fischer, Handed, StereoTerm};

/// `N[C@@H](C)C` as a sugar, as in the Java tests.
fn small_sugar(structure: &str, traits: &[GroupTrait]) -> (Draft, NodeId) {
    let mut draft = Draft::new(Tree::new("sugar"));
    let (kind, subkind) = (
        GroupKind::Carbohydrate,
        GroupSubkind::CarbohydrateStemAldose,
    );
    let mut group = Group::new(kind, subkind, Notation::new(structure));
    group.traits = traits.to_vec();
    let node = Node::new(Part::Group(Box::new(group)), "sugar");
    let node = draft.tree.append_new(Tree::root(), node).unwrap();
    let kind = FragmentKind::Group(kind, subkind);
    let text = Notation::new(structure);
    let shop = &mut draft.workshop;
    let new = fragment(shop, kind, &text, &Labels::None, &mut budget()).unwrap();
    draft.set_fragment(node, new);
    (draft, node)
}

fn turn_after(handed: Handed, traits: &[GroupTrait]) -> (Turn, StereoGroup) {
    let (mut draft, node) = small_sugar("N[C@@H](C)C", traits);
    assert_eq!(
        series::apply(&mut draft, node, handed, &mut budget()),
        Ok(true)
    );
    let shop = &draft.workshop;
    let centre = shop.fragment(draft.fragment(node).unwrap()).atoms()[1];
    let centre = shop.atom(centre).configuration.unwrap();
    (centre.turn, centre.group)
}

/// `testDLStereochemistryLOnCarbohydrate`, `testDLStereochemistryDOnCarbohydrate`,
/// `testDLStereochemistryInvertedNaturalOnCarbohydrate1` and `2`
#[test]
fn l_is_the_mirror_image_of_the_table() {
    let natural_l = [GroupTrait::NaturalIsMirrorImage];
    let as_written = (Turn::Clockwise, StereoGroup::Absolute);
    let mirrored = (Turn::Anticlockwise, StereoGroup::Absolute);
    assert_eq!(turn_after(Handed::D, &[]), as_written);
    assert_eq!(turn_after(Handed::DGlyceraldehyde, &[]), as_written);
    assert_eq!(turn_after(Handed::L, &[]), mirrored);
    assert_eq!(turn_after(Handed::L, &natural_l), as_written);
    assert_eq!(turn_after(Handed::D, &natural_l), mirrored);
    let both = StereoGroup::Racemic(1);
    assert_eq!(turn_after(Handed::Dl, &[]), (Turn::Clockwise, both));
}

#[test]
fn d_and_l_need_a_centre_and_glyceraldehyde() {
    let (mut draft, node) = small_sugar("NC(C)C", &[]);
    let refused = series::apply(&mut draft, node, Handed::D, &mut budget());
    assert!(matches!(refused, Err(Refusal::Contradiction(_))));
    let (mut draft, node) = small_sugar("N[C@@H](C)C", &[]);
    let refused = series::apply(&mut draft, node, Handed::LSerine, &mut budget());
    assert!(matches!(refused, Err(Refusal::Contradiction(_))));
    let hyphen = draft
        .tree
        .append_new(Tree::root(), Node::added(Part::Hyphen));
    let other = series::apply(&mut draft, hyphen.unwrap(), Handed::D, &mut budget());
    assert_eq!(other, Ok(false));
}

/// `testDStereochemistryDOnCarbohydratePrefix`, `testLStereochemistryDOnCarbohydratePrefix` and
/// `testDLStereochemistryDOnCarbohydratePrefix`
#[test]
fn l_exchanges_the_sides_of_a_prefix() {
    use Fischer::{Left, Right, Unknown};
    for (handed, before, after) in [
        (Handed::D, [Left, Right], [Left, Right]),
        (Handed::L, [Right, Left], [Left, Right]),
        (Handed::Dl, [Left, Right], [Unknown, Unknown]),
    ] {
        let mut draft = Draft::new(Tree::new("prefix"));
        let prefix = |sides: [Fischer; 2]| Part::Stereo(StereoTerm::SugarPrefix(sides.to_vec()));
        let node = Node::added(prefix(before));
        let node = draft.tree.append_new(Tree::root(), node).unwrap();
        series::apply(&mut draft, node, handed, &mut budget()).unwrap();
        assert_eq!(draft.tree.part(node), &prefix(after), "{handed:?}");
    }
}

/// A word with these parts. `(` and `)` stand for a bracket, `|` for the end of a part.
struct Word {
    draft: Draft,
    word: NodeId,
    substituents: Vec<NodeId>,
    brackets: Vec<NodeId>,
}

const GLUCOSYL: &str = "alpha D gluc pyran =yl";

impl Word {
    fn new() -> Self {
        let mut draft = Draft::new(Tree::new("word"));
        let word = Node::added(Part::Bracket(BracketOrigin::Written));
        let word = draft.tree.append_new(Tree::root(), word).unwrap();
        // The outermost part is not a bracket in a name.
        draft.tree.node_mut(word).part = Part::FunctionalTerm;
        Self {
            draft,
            word,
            substituents: Vec::new(),
            brackets: Vec::new(),
        }
    }

    fn bracket(&mut self) -> NodeId {
        let bracket = Node::added(Part::Bracket(BracketOrigin::Written));
        let bracket = self.draft.tree.append_new(self.word, bracket).unwrap();
        self.brackets.push(bracket);
        bracket
    }

    /// A sugar in `parent`, with an open end when it is a glycosyl group.
    fn sugar(&mut self, parent: NodeId, name: &str) -> NodeId {
        let is_substituent = name.ends_with("=yl");
        let part = if is_substituent {
            Part::Substituent
        } else {
            Part::Root
        };
        let draft = &mut self.draft;
        let node = draft.tree.append_new(parent, Node::added(part)).unwrap();
        add_parts(draft, node, name);
        super::names::apply_series(draft, node).unwrap();
        stems::settle(draft, node, &mut budget()).unwrap();
        if is_substituent {
            let group = draft.tree.groups(node).next().unwrap();
            let fragment = draft.fragment(group).unwrap();
            let atom = draft.workshop.atom_at(fragment, &locant("1")).unwrap();
            let end = OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named);
            let fragment = draft.workshop.fragment_mut(fragment);
            fragment.open_ends.push(end);
            self.substituents.push(node);
        }
        node
    }

    fn link(&mut self, parent: NodeId, text: &str) -> NodeId {
        let linkage = Node::new(Part::WrittenLinkage, text);
        self.draft.tree.append_new(parent, linkage).unwrap()
    }

    fn apply(&mut self) -> Result<(), Refusal> {
        let brackets = &mut self.brackets;
        linkages::apply(&mut self.draft, &self.substituents, brackets, &mut budget())
    }

    fn position(&self, node: NodeId) -> Vec<&str> {
        let locants = self.draft.tree.node(node).locants.iter();
        locants.map(Locant::as_str).collect()
    }
}

#[test]
fn a_linkage_is_the_position_of_the_sugar_before_it() {
    // alpha-D-glucopyranosyl-(1->4)-D-glucopyranose, also without the sign >
    for text in ["(1->4)", "(1-4)"] {
        let mut word = Word::new();
        let sugar = word.sugar(word.word, GLUCOSYL);
        let linkage = word.link(sugar, text);
        let root = word.sugar(word.word, "D gluc pyran");
        word.apply().unwrap();
        assert_eq!(word.position(sugar), ["O4"]);
        assert_eq!(word.position(root), [""; 0]);
        assert_eq!(word.draft.tree.parent(linkage), None);
        assert_eq!(word.brackets, []);
    }
}

#[test]
fn what_stands_before_a_linked_sugar_goes_into_a_bracket_with_it() {
    // glucosyl-(1->3)-glucosyl-(1->4)-glucose
    let mut word = Word::new();
    let first = word.sugar(word.word, GLUCOSYL);
    word.link(first, "(1->3)");
    let second = word.sugar(word.word, GLUCOSYL);
    word.link(second, "(1->4)");
    let root = word.sugar(word.word, "D gluc pyran");
    word.apply().unwrap();
    let [bracket] = word.brackets[..] else {
        panic!("one bracket");
    };
    assert_eq!(word.draft.tree.children(word.word), [bracket, root]);
    assert_eq!(word.draft.tree.children(bracket), [first, second]);
    assert_eq!(word.position(bracket), ["O4"]);
    assert_eq!(word.position(first), ["O3"]);
    assert_eq!(word.position(second), [""; 0]);
}

#[test]
fn a_branch_gives_the_position_to_its_bracket() {
    // [glucosyl-(1->6)]-glucose, with the linkage in the substituent and in the bracket
    for in_bracket in [false, true] {
        let mut word = Word::new();
        let bracket = word.bracket();
        let sugar = word.sugar(bracket, GLUCOSYL);
        word.link(if in_bracket { bracket } else { sugar }, "(1->6)");
        word.sugar(word.word, "D gluc pyran");
        word.apply().unwrap();
        assert_eq!(word.position(bracket), ["O6"]);
        assert_eq!(word.position(sugar), [""; 0]);
    }
}

#[test]
fn wrong_linkages_are_refused() {
    // It does not start at the anomeric carbon.
    let mut word = Word::new();
    let sugar = word.sugar(word.word, GLUCOSYL);
    word.link(sugar, "(2->4)");
    word.sugar(word.word, "D gluc pyran");
    word.apply().unwrap_err();
    // Nothing follows.
    let mut word = Word::new();
    let sugar = word.sugar(word.word, GLUCOSYL);
    word.link(sugar, "(1->4)");
    word.apply().unwrap_err();
    // The sugar has a position of its own.
    let mut word = Word::new();
    let sugar = word.sugar(word.word, GLUCOSYL);
    word.link(sugar, "(1->4)");
    word.sugar(word.word, "D gluc pyran");
    word.draft.tree.node_mut(sugar).locants = vec![locant("3")];
    word.apply().unwrap_err();
}

#[test]
fn a_nucleotide_binds_its_phosphorus() {
    let mut word = Word::new();
    let tree = &mut word.draft.tree;
    let part = Node::added(Part::Substituent);
    let substituent = tree.append_new(word.word, part).unwrap();
    let (kind, subkind) = (GroupKind::SimpleGroup, GroupSubkind::Biochemical);
    // A piece of a nucleotide: the phosphorus waits for the oxygen at 3'.
    let text = Notation::new("OCCO.OP(=O)-");
    let group = Group::new(kind, subkind, text.clone());
    let group = Node::new(Part::Group(Box::new(group)), "nucleotide");
    let group = tree.append_new(substituent, group).unwrap();
    let mut labels = vec![Vec::new(); 7];
    labels[1] = vec![locant("5'")];
    labels[2] = vec![locant("3'")];
    let kind = FragmentKind::Group(kind, subkind);
    let shop = &mut word.draft.workshop;
    let new = fragment(shop, kind, &text, &Labels::Listed(labels), &mut budget()).unwrap();
    word.draft.set_fragment(group, new);
    word.substituents.push(substituent);
    word.link(substituent, "(3'->5')");
    word.sugar(word.word, "D gluc pyran");
    let atoms = word.draft.workshop.fragment(new).atoms().to_vec();
    word.apply().unwrap();
    assert_eq!(word.position(substituent), ["O5'"]);
    let shop = &word.draft.workshop;
    assert!(shop.bond_between(atoms[3], atoms[5]).is_some());
}
