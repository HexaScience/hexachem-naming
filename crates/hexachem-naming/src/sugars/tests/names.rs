//! A sugar whose name is written as a row of parts, such as `alpha D gluc pyran`.

use std::collections::BTreeSet;
use std::sync::OnceLock;

use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Place, WorkAtom};
use crate::fragment::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use crate::fragment::symmetry::ranking::Ranking;
use crate::fragment::symmetry::surroundings::Surroundings;
use crate::fragment::turns::turn_in_order;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element, StereoGroup, Turn};
use crate::notation::draw::fragment;
use crate::options::Limits;
use crate::reading::Refusal;
use crate::sugars::parts::end_oxygen;
use crate::sugars::{prefixes, series, stems};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::{Suffix, SuffixKind, SuffixShape};
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{Handed, LocantStyle, Multiplier, MultiplierKind, StereoTerm};
use crate::tree::word_rules::{WordGroup, WordRule};
use crate::vocabulary::lookup::{Spelling, Vocabulary};

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

pub(super) fn locant(text: &str) -> Locant {
    Locant::from_normal(text)
}

fn vocabulary() -> &'static Vocabulary {
    static VOCABULARY: OnceLock<Vocabulary> = OnceLock::new();
    VOCABULARY.get_or_init(|| Vocabulary::load().unwrap())
}

/// The sugar part of the tables with exactly these letters.
fn table_part(text: &str) -> Part {
    let vocabulary = vocabulary();
    let letters = '\0'..'\u{250}';
    let all = letters.filter_map(|letter| vocabulary.symbols().get(letter));
    let found = vocabulary.tokens_at(&Spelling::new(text), 0, &all.collect());
    let whole = found.iter().filter(|token| token.end == text.len());
    let mut parts = whole.filter_map(|token| vocabulary.token(token.token).part.clone());
    let is_sugar = |part: &Part| match part.group() {
        Some(group) => group.kind == GroupKind::Carbohydrate,
        None => matches!(
            part,
            Part::SugarRing(_) | Part::Stereo(StereoTerm::SugarPrefix(_))
        ),
    };
    parts
        .find(is_sugar)
        .unwrap_or_else(|| panic!("no sugar part {text}"))
}

/// A word such as `alpha` or `1,5` gives positions, `D`, `L` and `DL` the series, `x2` a multiplier,
/// `=ulose` a suffix, and any other word a part of the tables. `_` stands for a space.
fn part(text: &str) -> Part {
    let first = text.chars().next().unwrap();
    if first.is_ascii_digit() || text.starts_with("alpha") || text.starts_with("beta") {
        return Part::Locants {
            style: LocantStyle::Plain,
            at: text.split(',').map(locant).collect(),
        };
    }
    if let Some(handed) = Handed::from_table(&text.to_ascii_lowercase()) {
        return Part::Stereo(StereoTerm::Handed(handed));
    }
    let count = text.strip_prefix('x').and_then(|count| count.parse().ok());
    if let Some(count) = count {
        let kind = MultiplierKind::Basic;
        return Part::Multiplier(Multiplier { kind, count });
    }
    if let Some(name) = text.strip_prefix('=') {
        let name = SuffixName::from_table(&name.replace('_', " ")).unwrap();
        let suffix = Suffix::new(SuffixKind::Root, SuffixShape::Usual, name);
        return Part::Suffix(Box::new(suffix));
    }
    table_part(&text.replace('_', " "))
}

pub(super) struct Sugar {
    pub(super) draft: Draft,
    pub(super) root: NodeId,
    pub(super) group: NodeId,
    pub(super) fragment: FragmentId,
}

/// Puts the parts into `parent`, with the fragment of each group.
pub(super) fn add_parts(draft: &mut Draft, parent: NodeId, name: &str) {
    for text in name.split(' ') {
        let node = Node::new(part(text), &text.replace('_', " "));
        let node = draft.tree.append_new(parent, node).unwrap();
        let Some(group) = draft.tree.part(node).group().cloned() else {
            continue;
        };
        let kind = FragmentKind::Group(group.kind, group.subkind);
        let (text, labels) = (&group.structure, &group.labels);
        let shop = &mut draft.workshop;
        let new = fragment(shop, kind, text, labels, &mut budget()).unwrap();
        for rank in &group.open_ends {
            let atom = shop.atom_of_rank(new, *rank).unwrap();
            let end = OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named);
            shop.fragment_mut(new).open_ends.push(end);
        }
        draft.set_fragment(node, new);
    }
}

/// Uses the terms `D` and `L` as the list of steps does.
pub(super) fn apply_series(draft: &mut Draft, parent: NodeId) -> Result<(), Refusal> {
    for node in draft.tree.children(parent).to_vec() {
        if let Part::Stereo(StereoTerm::Handed(handed)) = *draft.tree.part(node) {
            let target = draft.tree.next_sibling(node).unwrap();
            assert!(series::apply(draft, target, handed, &mut budget())?);
            draft.tree.detach(node);
        }
    }
    Ok(())
}

/// The parts of a name in a word of this kind, before the first step.
pub(super) fn unsettled(name: &str, rule: WordRule) -> (Draft, NodeId) {
    let mut draft = Draft::new(Tree::new(name));
    let words = Node::added(Part::Words(WordGroup { rule, amount: None }));
    let words = draft.tree.append_new(Tree::root(), words).unwrap();
    let root = Node::added(Part::Root);
    let root = draft.tree.append_new(words, root).unwrap();
    add_parts(&mut draft, root, name);
    (draft, root)
}

pub(super) fn try_settled(name: &str) -> Result<Sugar, Refusal> {
    settled_in(name, WordRule::Simple)
}

pub(super) fn settled_in(name: &str, rule: WordRule) -> Result<Sugar, Refusal> {
    let (mut draft, root) = unsettled(name, rule);
    apply_series(&mut draft, root)?;
    stems::settle(&mut draft, root, &mut budget())?;
    let group = draft.tree.groups(root).next().unwrap();
    let fragment = draft.fragment(group).unwrap();
    Ok(Sugar {
        draft,
        root,
        group,
        fragment,
    })
}

pub(super) fn settled(name: &str) -> Sugar {
    try_settled(name).unwrap_or_else(|refusal| panic!("{name}: {refusal}"))
}

impl Sugar {
    pub(super) fn atom(&self, position: &str) -> AtomId {
        let atom = self
            .draft
            .workshop
            .atom_at(self.fragment, &locant(position));
        atom.unwrap_or_else(|| panic!("no atom {position}"))
    }

    /// What is left of the name, with the positions that the parts were given.
    pub(super) fn parts(&self) -> String {
        let children = self.draft.tree.children(self.root).iter();
        let texts = children.map(|id| {
            let node = self.draft.tree.node(*id);
            let at: Vec<_> = node.locants.iter().map(Locant::as_str).collect();
            if at.is_empty() {
                node.text.to_string()
            } else {
                format!("{}@{}", node.text, at.join(","))
            }
        });
        texts.collect::<Vec<_>>().join(" ")
    }

    /// `deoxy`, as package L writes it.
    pub(super) fn deoxy(mut self, position: &str) -> Self {
        let atom = self.atom(position);
        let shop = &mut self.draft.workshop;
        let (_, oxygen) = end_oxygen(shop, atom, BondOrder::Single).unwrap();
        shop.remove_atom(oxygen);
        if let Some(centre) = &mut shop.atom_mut(atom).configuration {
            let mut places = centre.neighbours.iter_mut();
            *places.find(|place| **place == Place::Atom(oxygen)).unwrap() = Place::DeoxyHydrogen;
        }
        self
    }

    /// The suffix `-uronic acid` at the position that it was given, as package H writes it.
    pub(super) fn acid(mut self) -> Self {
        let tree = &self.draft.tree;
        let suffix = tree.children(self.root).last().unwrap();
        let end = self.atom(tree.node(*suffix).locants[0].as_str());
        let shop = &mut self.draft.workshop;
        let (bond, _) = end_oxygen(shop, end, BondOrder::Single).unwrap();
        shop.bond_mut(bond).order = BondOrder::Double;
        let hydroxy = WorkAtom::new(Element::OXYGEN);
        let hydroxy = shop.add_atom(self.fragment, hydroxy, &mut budget());
        shop.add_bond(end, hydroxy.unwrap(), BondOrder::Single)
            .unwrap();
        self
    }

    /// Uses the prefixes for all centres, and gives what was settled.
    pub(super) fn apply_prefixes(&mut self) -> Result<BTreeSet<AtomId>, Refusal> {
        let children = self.draft.tree.children(self.root).iter().copied();
        let is_prefix = |id: &NodeId| {
            let part = self.draft.tree.part(*id);
            matches!(part, Part::Stereo(StereoTerm::SugarPrefix(_)))
        };
        let terms: Vec<_> = children.filter(is_prefix).collect();
        let open = self.centres();
        prefixes::apply(&mut self.draft, &terms, &open, &mut budget())
    }

    fn surroundings(&self) -> Surroundings {
        let shop = &self.draft.workshop;
        let atoms = shop.fragment(self.fragment).atoms().iter().copied();
        Surroundings::new(shop, atoms, &mut budget()).unwrap()
    }

    fn centres(&self) -> BTreeSet<AtomId> {
        let centres = self.surroundings().centres(&mut budget()).unwrap();
        centres.into_iter().map(|centre| centre.atom).collect()
    }

    /// The centres with `R`, `S` or `?`, such as `2R 3S 4R 5R`, by the CIP rules of the library.
    /// Only a configuration that is worth less than an absolute one has more than that.
    pub(super) fn cip(&self) -> String {
        let shop = &self.draft.workshop;
        shop.check_valences(self.fragment).unwrap();
        let surroundings = self.surroundings();
        let mut labels = Vec::new();
        for atom in self.centres() {
            let data = shop.atom(atom);
            let locant = data.locants().first().map_or("", Locant::as_str);
            let place = data.locants().first().and_then(Locant::ring_place);
            let Some(configuration) = data.configuration else {
                labels.push((place, format!("{locant}?")));
                continue;
            };
            let ranking = surroundings.rank(atom, None, &mut budget()).unwrap();
            let Ranking::Sorted(sorted) = ranking else {
                panic!("no order at {locant}");
            };
            let order = [sorted[3], sorted[0], sorted[1], sorted[2]];
            // Seen from the lowest one, R turns the other way.
            let symbol = match turn_in_order(&configuration, order).unwrap() {
                Turn::Anticlockwise => "R",
                Turn::Clockwise => "S",
            };
            let group = match configuration.group {
                StereoGroup::Absolute => String::new(),
                StereoGroup::Racemic(number) => format!("&{number}"),
                StereoGroup::Relative(number) => format!("o{number}"),
            };
            labels.push((place, format!("{locant}{symbol}{group}")));
        }
        labels.sort();
        let labels: Vec<_> = labels.into_iter().map(|(_, label)| label).collect();
        labels.join(" ")
    }

    /// The atoms of a ring through the anomeric carbon.
    pub(super) fn ring_size(&self) -> Option<usize> {
        let shop = &self.draft.workshop;
        let rings = shop.smallest_rings(self.fragment, &mut budget()).unwrap();
        rings.first().map(|ring| ring.atoms().len())
    }
}
