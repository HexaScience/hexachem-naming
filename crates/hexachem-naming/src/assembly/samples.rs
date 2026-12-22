//! Drafts that are put together by hand, as the components would leave them.

use super::join;
use super::output::{Numbering, Placed, molecule};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::fragments::FragmentKind;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Molecule};
use crate::notation::draw;
use crate::options::{Limits, Radicals};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::functions::{FunctionalClass, FunctionalGroup, FunctionalGroupKind};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::terms::{Multiplier, MultiplierKind};
use crate::tree::word_rules::{Word, WordGroup, WordKind, WordRule};

/// A draft and the budget that it is built with.
pub(crate) struct Sample {
    pub(crate) draft: Draft,
    pub(crate) budget: Budget,
}

/// The kinds that make a group act as a table entry of that kind does.
pub(crate) const CHAIN: (GroupKind, GroupSubkind) = (GroupKind::Chain, GroupSubkind::AlkaneStem);
pub(crate) const RING: (GroupKind, GroupSubkind) = (GroupKind::Ring, GroupSubkind::Ring);
pub(crate) const ELEMENT: (GroupKind, GroupSubkind) =
    (GroupKind::ElementaryAtom, GroupSubkind::None);
pub(crate) const SUBSTITUENT: (GroupKind, GroupSubkind) =
    (GroupKind::Substituent, GroupSubkind::SimpleSubstituent);
pub(crate) const PHOSPHO: (GroupKind, GroupSubkind) =
    (GroupKind::Substituent, GroupSubkind::Phospho);

impl Sample {
    pub(crate) fn new() -> Self {
        Self {
            draft: Draft::new(Tree::new("a sample")),
            budget: Budget::new(&Limits::default()),
        }
    }

    fn append(&mut self, parent: NodeId, node: Node) -> NodeId {
        self.draft.tree.append_new(parent, node).unwrap()
    }

    pub(crate) fn words(&mut self, rule: WordRule) -> NodeId {
        let words = WordGroup { rule, amount: None };
        self.append(Tree::root(), Node::added(Part::Words(words)))
    }

    pub(crate) fn word(&mut self, words: NodeId, kind: WordKind, text: &str) -> NodeId {
        let word = Word {
            kind,
            is_salt: false,
        };
        self.append(words, Node::new(Part::Word(word), text))
    }

    pub(crate) fn bracket(&mut self, parent: NodeId, origin: BracketOrigin) -> NodeId {
        self.append(parent, Node::added(Part::Bracket(origin)))
    }

    /// A substituent or a root with a group, which `structure` draws. The atoms are numbered.
    pub(crate) fn unit(
        &mut self,
        parent: NodeId,
        part: Part,
        (kind, subkind): (GroupKind, GroupSubkind),
        structure: &str,
    ) -> NodeId {
        let unit = self.append(parent, Node::added(part));
        let structure = Notation::new(structure);
        let group = Group::new(kind, subkind, structure.clone());
        let text = structure.as_str().to_owned();
        let group = self.append(unit, Node::new(Part::Group(Box::new(group)), &text));
        let shop = &mut self.draft.workshop;
        let kind = FragmentKind::Group(kind, subkind);
        let fragment =
            draw::fragment(shop, kind, &structure, &Labels::Numeric, &mut self.budget).unwrap();
        self.draft.set_fragment(group, fragment);
        unit
    }

    pub(crate) fn root(
        &mut self,
        parent: NodeId,
        kind: (GroupKind, GroupSubkind),
        structure: &str,
    ) -> NodeId {
        self.unit(parent, Part::Root, kind, structure)
    }

    pub(crate) fn substituent(&mut self, parent: NodeId, structure: &str) -> NodeId {
        self.unit(parent, Part::Substituent, SUBSTITUENT, structure)
    }

    pub(crate) fn phospho(&mut self, parent: NodeId) -> NodeId {
        self.unit(parent, Part::Substituent, PHOSPHO, "-P(=O)O")
    }

    pub(crate) fn group(&self, unit: NodeId) -> NodeId {
        self.draft.tree.group_in(unit).unwrap()
    }

    /// Makes a group join several others, as the tables say for `oxy` and `carbonyl`.
    pub(crate) fn joins_several(&mut self, unit: NodeId) {
        let node = self.group(unit);
        let group = self.draft.tree.node_mut(node).part.group_mut().unwrap();
        group.joined_ends = Some(2);
        group.traits.push(GroupTrait::AdditiveBonds);
    }

    /// Makes the atoms with these numbers, from 0, acid sites.
    pub(crate) fn acid(&mut self, unit: NodeId, sites: &[usize]) {
        let fragment = self.draft.fragment(self.group(unit)).unwrap();
        let fragment = self.draft.workshop.fragment_mut(fragment);
        fragment.acid_sites = sites.iter().map(|site| fragment.atoms()[*site]).collect();
    }

    pub(crate) fn at(&mut self, node: NodeId, locants: &[&str]) {
        let locants = locants.iter().map(|text| Locant::from_normal(text));
        self.draft.tree.node_mut(node).locants = locants.collect();
    }

    /// Puts a multiplier in front of a part.
    pub(crate) fn times(&mut self, node: NodeId, count: u16) {
        self.draft.tree.node_mut(node).copies = Some(count);
        let multiplier = self.multiplier(count);
        self.draft.tree.prepend(node, multiplier).unwrap();
    }

    fn multiplier(&mut self, count: u16) -> NodeId {
        let kind = MultiplierKind::Basic;
        let part = Part::Multiplier(Multiplier { kind, count });
        self.draft.tree.add(Node::added(part))
    }

    /// A word such as `ether` or `dioxide`.
    pub(crate) fn function(
        &mut self,
        words: NodeId,
        kind: FunctionalGroupKind,
        structure: &str,
        count: Option<u16>,
    ) -> NodeId {
        let word = self.word(words, WordKind::FunctionalTerm, "function");
        let term = self.append(word, Node::added(Part::FunctionalTerm));
        if let Some(count) = count {
            let multiplier = self.multiplier(count);
            self.draft.tree.append(term, multiplier).unwrap();
        }
        let group = FunctionalGroup {
            kind,
            structure: Notation::new(structure),
            labels: Labels::None,
        };
        self.append(term, Node::added(Part::FunctionalGroup(group)));
        term
    }

    pub(crate) fn part(&mut self, parent: NodeId, part: Part, locants: &[&str]) -> NodeId {
        let node = self.append(parent, Node::added(part));
        self.at(node, locants);
        node
    }

    /// A word such as `glycol`, which stands for no group of its own.
    pub(crate) fn class(&mut self, words: NodeId, class: FunctionalClass, text: &str) {
        let word = self.word(words, WordKind::FunctionalTerm, text);
        self.append(word, Node::new(Part::FunctionalClass(class), text));
    }

    /// The structure, whatever is doubtful about it, and the number of doubts.
    pub(crate) fn doubtful_structure(mut self) -> (String, usize) {
        let molecule = self.finish(Radicals::Refuse).unwrap();
        (describe(&molecule), self.draft.doubts.len())
    }

    pub(crate) fn finish(&mut self, radicals: Radicals) -> Result<Molecule, Refusal> {
        join(&mut self.draft, &mut self.budget)?;
        let shop = &self.draft.workshop;
        molecule(shop, &Numbering::new(shop), Placed::default(), radicals)
    }

    /// The structure, which has to be certain.
    pub(crate) fn structure(mut self) -> String {
        let molecule = self.finish(Radicals::Refuse).unwrap();
        assert!(self.draft.doubts.is_empty(), "{:?}", self.draft.doubts);
        describe(&molecule)
    }

    pub(crate) fn refusal(mut self) -> Refusal {
        self.finish(Radicals::Refuse).unwrap_err()
    }
}

/// Each atom with its hydrogens, its charge and its neighbours, the same text for each order of the
/// atoms: `CH3(-C)`. The neighbours have theirs too, down to three bonds away, which tells the
/// small molecules of these tests apart.
pub(crate) fn describe(molecule: &Molecule) -> String {
    let atoms = molecule.atoms().iter();
    let mut texts: Vec<String> = atoms
        .map(|atom| {
            let isotope = atom.isotope.map(|mass| mass.to_string());
            let hydrogens = match atom.hydrogens {
                0 => String::new(),
                1 => "H".to_owned(),
                count => format!("H{count}"),
            };
            let charge = match atom.charge {
                0 => String::new(),
                charge => format!("{charge:+}"),
            };
            let isotope = isotope.unwrap_or_default();
            format!("{isotope}{}{hydrogens}{charge}", atom.element)
        })
        .collect();
    let names = texts.clone();
    for _ in 0..3 {
        let around = |index: usize| {
            let bonds = molecule.bonds().iter();
            let mut around: Vec<_> = bonds
                .filter_map(|bond| {
                    let [from, to] = bond.ends.map(|end| end.0);
                    let other = match index {
                        _ if index == from => to,
                        _ if index == to => from,
                        _ => return None,
                    };
                    let sign = match bond.order {
                        BondOrder::Single => '-',
                        BondOrder::Double => '=',
                        BondOrder::Triple => '#',
                    };
                    Some(format!("{sign}{}", texts[other]))
                })
                .collect();
            around.sort();
            around.join(",")
        };
        let next = (0..texts.len()).map(|index| format!("{}({})", names[index], around(index)));
        texts = next.collect();
    }
    texts.sort();
    texts.join(" ")
}

/// The text of [`describe`] for a SMILES text, one fragment for each part between the dots.
pub(crate) fn smiles(text: &str) -> String {
    let mut sample = Sample::new();
    for part in text.split('.') {
        let shop = &mut sample.draft.workshop;
        let (kind, structure) = (FragmentKind::Other, Notation::new(part));
        let id = draw::fragment(shop, kind, &structure, &Labels::None, &mut sample.budget).unwrap();
        shop.place_double_bonds(id, &mut sample.budget).unwrap();
    }
    let shop = &sample.draft.workshop;
    let numbering = Numbering::new(shop);
    describe(&molecule(shop, &numbering, Placed::default(), Radicals::Refuse).unwrap())
}
