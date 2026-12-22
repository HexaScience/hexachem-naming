//! Whether a word is the one that a word rule looks for.

use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::vocabulary::word_rules::{WordRole, WordTest};

/// The suffixes of acids, whose name in the tables ends in `ic`, `ous`, `ic acid` or `ous acid`.
const ACID_SUFFIXES: [SuffixName; 23] = [
    SuffixName::AricAcid,
    SuffixName::Arsonous,
    SuffixName::Azonic,
    SuffixName::Azonous,
    SuffixName::Boronic,
    SuffixName::Carbamic,
    SuffixName::Carboxylic,
    SuffixName::Hydrazonic,
    SuffixName::Hydroxamic,
    SuffixName::Ic,
    SuffixName::NitrolicAcid,
    SuffixName::OnicAcid,
    SuffixName::OsonicAcid,
    SuffixName::Ous,
    SuffixName::Phosphonous,
    SuffixName::Selenenic,
    SuffixName::Stibonous,
    SuffixName::Sulfamic,
    SuffixName::Sulfenic,
    SuffixName::Sulfenoselenoic,
    SuffixName::Sulfenothioic,
    SuffixName::Tellurenic,
    SuffixName::UronicAcid,
];

/// The suffixes of esters, salts and amides, whose name in the tables ends in `ate`, `ite` or
/// `amide`, and the one of glycosides. The `-olate` of an alcohol is not one of them.
const ATE_SUFFIXES: [SuffixName; 29] = [
    SuffixName::Amide,
    SuffixName::Arate,
    SuffixName::Arsonite,
    SuffixName::Ate,
    SuffixName::Azonate,
    SuffixName::Azonite,
    SuffixName::Boronate,
    SuffixName::Carbamate,
    SuffixName::Carboxamide,
    SuffixName::Carboxylate,
    SuffixName::Carboxylite,
    SuffixName::Glycoside,
    SuffixName::Hydroxamate,
    SuffixName::Ite,
    SuffixName::Onamide,
    SuffixName::Onate,
    SuffixName::Osonamide,
    SuffixName::Osonate,
    SuffixName::Phosphonite,
    SuffixName::Selenenate,
    SuffixName::Stibonite,
    SuffixName::Sulfamate,
    SuffixName::Sulfenamide,
    SuffixName::Sulfenate,
    SuffixName::Sulfenoselenoate,
    SuffixName::Sulfenothioate,
    SuffixName::Tellurenate,
    SuffixName::Uronamide,
    SuffixName::Uronate,
];

/// Whether a word passes a test, apart from its kind. `WordRulesInstance.matchWordRule`
pub(super) fn passes(tree: &Tree, word: NodeId, test: &WordTest) -> bool {
    let letters = &tree.node(word).text;
    let last = last_part(tree, word);
    let same_text = |wanted: &str| letters.eq_ignore_ascii_case(wanted);
    let group = || {
        let part = tree.part(last_group(tree, last)?);
        part.group()
    };
    test.function.is_none_or(|function| {
        let is_closing =
            |part: &Part| matches!(part, Part::CloseBracket | Part::StructuralCloseBracket);
        let term = before_closing(tree, last, is_closing);
        term.is_some_and(|term| function.accepts(tree.part(term)))
    }) && test.role.is_none_or(|role| has_role(tree, last, role))
        && test.text.as_deref().is_none_or(same_text)
        && test.letters.is_none_or(|wanted| wanted.accept(letters))
        && test
            .group_kind
            .is_none_or(|kind| group().is_some_and(|group| group.kind == kind))
        && test
            .group_subkind
            .is_none_or(|subkind| group().is_some_and(|group| group.subkind == subkind))
}

/// The last part of a word that holds nothing. `getLastElementInWord`
pub(super) fn last_part(tree: &Tree, word: NodeId) -> NodeId {
    let mut last = word;
    while let Some(child) = tree.children(last).last() {
        last = *child;
    }
    last
}

/// The part itself, or the nearest one in front of it that is not a closing sign.
fn before_closing(tree: &Tree, part: NodeId, is_closing: impl Fn(&Part) -> bool) -> Option<NodeId> {
    if is_closing(tree.part(part)) {
        let mut before = tree.siblings_before(part);
        before.find(|id| !is_closing(tree.part(*id)))
    } else {
        Some(part)
    }
}

/// The last group beside the last part of a word. `getLastGroupInWordRule`
fn last_group(tree: &Tree, last: NodeId) -> Option<NodeId> {
    let is_group = |id: &NodeId| matches!(tree.part(*id), Part::Group(_));
    if is_group(&last) {
        Some(last)
    } else {
        tree.siblings_before(last).find(is_group)
    }
}

/// `endsWithGroupPredicateSatisfied`
fn has_role(tree: &Tree, last: NodeId, role: WordRole) -> bool {
    let is_closing = |part: &Part| {
        matches!(
            part,
            Part::CloseBracket | Part::StructuralCloseBracket | Part::WrittenIsotopes(_)
        )
    };
    let Some(end) = before_closing(tree, last, is_closing) else {
        return false;
    };
    let node = tree.node(end);
    if let Part::Group(group) = &node.part {
        return !group.acid_sites.is_empty()
            && match role {
                WordRole::Acid => is_acid(&node.text) || group.kind == GroupKind::AminoAcid,
                WordRole::Ate => is_ate(&node.text),
            };
    }
    let suffix = |id: NodeId| tree.part(id).suffix().map(|suffix| suffix.name);
    let Some(name) = suffix(end) else {
        return false;
    };
    match role {
        WordRole::Acid => ACID_SUFFIXES.contains(&name),
        // The suffix of a glycoside is not always the last one.
        WordRole::Ate => {
            let is_ate = |name: SuffixName| ATE_SUFFIXES.contains(&name);
            is_ate(name) || tree.siblings_before(end).filter_map(suffix).any(is_ate)
        }
    }
}

/// `icOrOusAcid`
fn is_acid(text: &str) -> bool {
    let stem = text.strip_suffix("acid");
    let stem = stem.map(|stem| stem.strip_suffix(' ').unwrap_or(stem));
    let ends = |text: &str| text.ends_with("ic") || text.ends_with("ous");
    ends(text) || stem.is_some_and(ends)
}

/// `ateOrIteOrAmide`
fn is_ate(text: &str) -> bool {
    let stem = text.strip_suffix('e').unwrap_or(text);
    ["at", "it", "amid"].iter().any(|end| stem.ends_with(end))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::table_enum::TableValue as _;

    #[test]
    fn the_end_of_a_group_says_what_it_does() {
        for text in ["acetic acid", "aceticacid", "ferrous", "phosphoric"] {
            assert!(is_acid(text), "{text}");
        }
        for text in ["acid", "ethane", "acetic  acid", "acetic acids"] {
            assert!(!is_acid(text), "{text}");
        }
        for text in ["pidolate", "pidolat", "nitrite", "formamide"] {
            assert!(is_ate(text), "{text}");
        }
        assert!(!is_ate("ethane"));
    }

    /// The two lists agree with the expressions of OPSIN, for every suffix of the tables.
    #[test]
    fn every_suffix_has_the_role_that_its_name_says() {
        let tables = [
            include_str!("../../resources/suffixApplicability.xml"),
            include_str!("../../resources/suffixes.xml"),
            include_str!("../../resources/inlineSuffixes.xml"),
            include_str!("../../resources/carbohydrateSuffixes.xml"),
        ];
        let mut found = 0;
        for text in tables.iter().flat_map(|table| table.split("value=\"")) {
            let text = text.split('"').next().unwrap();
            let Some(name) = SuffixName::from_table(text) else {
                continue;
            };
            found += 1;
            assert_eq!(ACID_SUFFIXES.contains(&name), is_acid(text), "{text}");
            let expected = is_ate(text) && text != "olate" || text == "glycoside";
            let is_listed = ATE_SUFFIXES.contains(&name);
            assert_eq!(is_listed, expected, "{text}");
        }
        assert!(found > 200, "{found}");
    }
}
