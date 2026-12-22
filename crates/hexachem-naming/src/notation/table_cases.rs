//! Reads every SMILES text of `resources/`.
//!
//! The module `vocabulary` loads the tables for the product. This small reader finds the texts by
//! itself, so that the test does not depend on it.

use std::collections::BTreeMap;
use std::mem;

use super::atom_text::{AtomText, WrittenHydrogens};
use super::draw::fragment;
use super::symbols::{Cursor, Symbol};
use crate::budget::Budget;
use crate::fragment::atoms::Conjugation;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::valence_table::usual_valence;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::options::Limits;
use crate::tree::groups::{AtomRank, Labels, Notation};

macro_rules! tables {
    ($($name:literal)*) => {
        [$(($name, include_str!(concat!("../../resources/", $name, ".xml")))),*]
    };
}

/// The tables that hold at least one SMILES text, and the rules of the suffixes.
const TABLES: [(&str, &str); 28] = tables! {
    "alkanes" "aminoAcids" "arylGroups" "arylSubstituents" "atomHydrides" "carbohydrates"
    "carboxylicAcids" "cyclicUnsaturableHydrocarbon" "elementaryAtoms" "functionalTerms"
    "fusionComponents" "germanTokens" "groupStemsAllowingAllSuffixes"
    "groupStemsAllowingInlineSuffixes" "heteroAtoms" "hwHeteroAtoms" "hwSuffixes" "infixes"
    "miscTokens" "multiRadicalSubstituents" "naturalProducts" "nonCarboxylicAcids" "phanes"
    "simpleCyclicGroups" "simpleGroups" "simpleSubstituents" "substituents" "suffixPrefix"
};
const SUFFIX_RULES: (&str, &str) = (
    "suffixRules",
    include_str!("../../resources/suffixRules.xml"),
);

type Attributes<'xml> = BTreeMap<&'xml str, &'xml str>;

/// The opening tags of a file, with their attributes.
fn tags(xml: &str) -> Vec<(String, BTreeMap<String, String>)> {
    let mut text = String::new();
    let mut rest = xml;
    while let Some((before, comment)) = rest.split_once("<!--") {
        text.push_str(before);
        rest = comment.split_once("-->").unwrap().1;
    }
    text.push_str(rest);
    let tags = text.split('<').skip(1).map(|tag| {
        let tag = tag.split_once('>').unwrap().0;
        let (name, rest) = tag.split_once(char::is_whitespace).unwrap_or((tag, ""));
        let parts: Vec<_> = rest.split('"').collect();
        let pairs = parts.as_chunks::<2>().0.iter();
        let attributes = pairs.map(|pair| {
            let name = pair[0].trim().trim_end_matches('=');
            (name.to_owned(), pair[1].to_owned())
        });
        (name.to_owned(), attributes.collect())
    });
    tags.collect()
}

/// A SMILES text of a table.
struct TableText {
    table: &'static str,
    smiles: String,
    labels: Labels,
    /// The atoms that the other attributes name by their rank.
    ranks: Vec<u16>,
    /// The number of atoms that the attribute `addGroup` adds. They count for the ranks.
    added: usize,
}

fn table_labels(text: &str) -> Labels {
    match text {
        "" | "none" => Labels::None,
        "numeric" => Labels::Numeric,
        "fusedRing" => Labels::FusedRing,
        _ => {
            let lists = text.split('/').map(|list| {
                let labels = list.split(',').filter(|label| !label.is_empty());
                labels.map(Locant::from_normal).collect()
            });
            Labels::Listed(lists.collect())
        }
    }
}

fn ranks(attributes: &Attributes<'_>) -> Vec<u16> {
    let names = [
        "outIDs",
        "functionalIDs",
        "suffixAppliesTo",
        "suffixAppliesToByDefault",
        "defaultInID",
    ];
    let lists = names.iter().filter_map(|name| attributes.get(name));
    let ranks = lists.flat_map(|list| list.split(','));
    ranks.map(|rank| rank.parse().unwrap()).collect()
}

/// The texts of one token, which depend on the kind of its list.
fn token_texts(tagname: &str, subtype: &str, token: &Attributes<'_>) -> Vec<(String, String)> {
    let value = token["value"];
    let labels = token.get("labels").copied().unwrap_or_default();
    let own = |smiles: &str| (smiles.to_owned(), labels.to_owned());
    match (tagname, subtype) {
        ("group", _) => {
            let mut texts = vec![own(value)];
            if let Some(open_chain) = token.get("additionalValue") {
                texts.push(((*open_chain).to_owned(), String::new()));
            }
            for name in ["addGroup", "addHeteroAtom"] {
                let Some(additions) = token.get(name) else {
                    continue;
                };
                for addition in additions.split(';') {
                    let words: Vec<_> = addition.split(' ').collect();
                    let label = words.get(3).copied().unwrap_or_default();
                    texts.push((words[0].to_owned(), label.to_owned()));
                }
            }
            texts
        }
        // The two atoms of an acetal are joined with a dot. `StructureBuilder.buildAcetal`
        ("functionalClass", "acetalLike") => vec![own(&value.replace(',', "."))],
        ("functionalClass", "glycolOrHalohydrin")
        | ("functionalGroup" | "heteroatom" | "suffixPrefix" | "fusedRingBridge", _) => {
            vec![own(value)]
        }
        ("infix", _) => vec![own(value.split_once(':').unwrap().1)],
        _ => Vec::new(),
    }
}

fn table_texts() -> Vec<TableText> {
    let mut texts = Vec::new();
    for (table, xml) in TABLES {
        let mut list = (String::new(), String::new());
        for (name, attributes) in tags(xml) {
            let get = |name: &str| attributes.get(name).cloned().unwrap_or_default();
            if name == "tokenList" {
                list = (get("tagname"), get("subType"));
            } else if name == "token" {
                let attributes = attributes.iter().map(|(k, v)| (k.as_str(), v.as_str()));
                let attributes = attributes.collect();
                let found = token_texts(&list.0, &list.1, &attributes);
                let groups = attributes.get("addGroup").copied().unwrap_or_default();
                let added = groups
                    .split(';')
                    .filter_map(|group| group.split(' ').next());
                let added = added.map(|smiles| written_atoms(smiles).len()).sum();
                let mut ranks = ranks(&attributes);
                for (smiles, labels) in found {
                    texts.push(TableText {
                        table,
                        smiles,
                        labels: table_labels(&labels),
                        // They belong to the first text, the one of the token itself.
                        ranks: mem::take(&mut ranks),
                        added,
                    });
                }
            }
        }
    }
    for (_, attributes) in tags(SUFFIX_RULES.1) {
        if let Some(smiles) = attributes.get("SMILES") {
            let attributes = attributes.iter().map(|(k, v)| (k.as_str(), v.as_str()));
            let attributes: Attributes<'_> = attributes.collect();
            let labels = attributes.get("labels").copied().unwrap_or_default();
            texts.push(TableText {
                table: SUFFIX_RULES.0,
                smiles: smiles.clone(),
                labels: table_labels(labels),
                ranks: ranks(&attributes),
                added: 0,
            });
        }
    }
    texts
}

fn read(shop: &mut Workshop, text: &TableText) -> FragmentId {
    let mut budget = Budget::new(&Limits::default());
    let smiles = Notation::new(&text.smiles);
    let kind = FragmentKind::Other;
    fragment(shop, kind, &smiles, &text.labels, &mut budget)
        .unwrap_or_else(|refusal| panic!("{} {}: {refusal}", text.table, text.smiles))
}

/// The atoms as they are written, in the order of the text.
fn written_atoms(smiles: &str) -> Vec<AtomText> {
    let mut cursor = Cursor::new(smiles);
    let mut atoms = Vec::new();
    while let Some(symbol) = cursor.next_symbol().unwrap() {
        if let Symbol::Atom(atom) = symbol {
            atoms.push(atom);
        }
    }
    atoms
}

#[test]
fn every_text_of_the_tables_is_read() {
    let texts = table_texts();
    assert_eq!(texts.len(), 4_095);
    for text in &texts {
        let mut shop = Workshop::default();
        let id = read(&mut shop, text);
        let atoms = shop.fragment(id).atoms().len();
        for rank in &text.ranks {
            let place = format!("{} {} {rank}", text.table, text.smiles);
            if usize::from(*rank) <= atoms {
                let atom = shop.atom_of_rank(id, AtomRank::new(*rank).unwrap());
                assert!(atom.is_some(), "{place}");
            } else {
                assert!(usize::from(*rank) <= atoms + text.added, "{place}");
            }
        }
    }
}

#[test]
fn every_atom_of_the_tables_has_a_right_valence() {
    for text in table_texts() {
        let mut shop = Workshop::default();
        let id = read(&mut shop, &text);
        let place = format!("{} {}", text.table, text.smiles);
        assert_eq!(shop.check_valences(id), Ok(()), "{place}");
        let atoms = shop.fragment(id).atoms();
        let texts = written_atoms(&text.smiles);
        let written_count = texts.len();
        for (atom, written) in atoms.iter().zip(texts) {
            let WrittenHydrogens::Count(count) = written.hydrogens else {
                continue;
            };
            // The rest of a valence can stay open: `[Sn]` and `[Ca+]` wait for bonds that come
            // later, and `[NH2]` for the place that the table names.
            let element = written.element.known();
            let is_metal = element.and_then(usual_valence).is_none();
            let is_part = written.charge == 0 && (count == 0 || text.smiles == "[NH2]");
            if written.valence.is_some() || is_part || (is_metal && count == 0) {
                continue;
            }
            // The double bond that is due takes the place of a hydrogen, except at an atom that
            // brings a lone pair instead, as `[nH]` and `[cH-]`.
            let is_due = shop.atom(*atom).conjugation == Conjugation::Pending
                && (written.charge > 0
                    || (written.charge == 0 && !written.has_indicated_hydrogen()));
            let expected = usize::from(count) + usize::from(is_due);
            // The hydrogens of a metal are atoms, and stand behind the atoms of the text.
            let made = &atoms[written_count..];
            let explicit = shop.neighbours(*atom).filter(|other| made.contains(other));
            let found = usize::from(shop.substitutable_hydrogens(*atom)) + explicit.count();
            assert_eq!(found, expected, "{place}: {written:?}");
        }
    }
}
