//! Compares the enums with the files of `resources/`, so that no value of a table is without a
//! variant. A scan of the attributes is enough here: the vocabulary has the real reader.

use std::collections::BTreeSet;

use super::functions::{FunctionalGroupKind, Modifier};
use super::groups::{GroupKind, GroupSubkind, GroupTrait};
use super::suffix_names::SuffixName;
use super::suffixes::{InfixTarget, SuffixKind};
use super::terms::{
    AlkaneShape, BridgeSide, Certainty, CisTrans, Fischer, Handed, Hydro, HydrocarbonRings,
    IsotopeSystem, MultiplierKind, PolySpiro, WrittenStereo,
};
use super::word_rules::{WordKind, WordRule};
use crate::tree::table_enum::TableValue as _;

/// Every file that lists tokens.
const TOKENS: [&str; 36] = [
    include_str!("../../resources/alkanes.xml"),
    include_str!("../../resources/aminoAcids.xml"),
    include_str!("../../resources/arylGroups.xml"),
    include_str!("../../resources/arylSubstituents.xml"),
    include_str!("../../resources/atomHydrides.xml"),
    include_str!("../../resources/carbohydrateSuffixes.xml"),
    include_str!("../../resources/carbohydrates.xml"),
    include_str!("../../resources/carboxylicAcids.xml"),
    include_str!("../../resources/chargeAndOxidationNumberSpecifiers.xml"),
    include_str!("../../resources/cyclicUnsaturableHydrocarbon.xml"),
    include_str!("../../resources/elementaryAtoms.xml"),
    include_str!("../../resources/functionalTerms.xml"),
    include_str!("../../resources/fusionComponents.xml"),
    include_str!("../../resources/germanTokens.xml"),
    include_str!("../../resources/groupStemsAllowingAllSuffixes.xml"),
    include_str!("../../resources/groupStemsAllowingInlineSuffixes.xml"),
    include_str!("../../resources/heteroAtoms.xml"),
    include_str!("../../resources/hwHeteroAtoms.xml"),
    include_str!("../../resources/hwSuffixes.xml"),
    include_str!("../../resources/infixes.xml"),
    include_str!("../../resources/inlineChargeSuffixes.xml"),
    include_str!("../../resources/inlineSuffixes.xml"),
    include_str!("../../resources/miscTokens.xml"),
    include_str!("../../resources/multiRadicalSubstituents.xml"),
    include_str!("../../resources/multipliers.xml"),
    include_str!("../../resources/naturalProducts.xml"),
    include_str!("../../resources/nonCarboxylicAcids.xml"),
    include_str!("../../resources/phanes.xml"),
    include_str!("../../resources/regexTokens.xml"),
    include_str!("../../resources/simpleCyclicGroups.xml"),
    include_str!("../../resources/simpleGroups.xml"),
    include_str!("../../resources/simpleSubstituents.xml"),
    include_str!("../../resources/substituents.xml"),
    include_str!("../../resources/suffixPrefix.xml"),
    include_str!("../../resources/suffixes.xml"),
    include_str!("../../resources/unsaturators.xml"),
];
const WORD_RULES: &str = include_str!("../../resources/wordRules.xml");

/// The elements called `name`: the text of the start tag, then what follows it up to the next
/// element of that name.
fn elements<'text>(xml: &'text str, name: &str) -> impl Iterator<Item = (&'text str, &'text str)> {
    let pieces: Vec<_> = xml.split(&format!("<{name} ")).skip(1).collect();
    pieces.into_iter().filter_map(|piece| {
        // A value can hold the sign that ends the tag, as `(1->4)` does.
        let mut quoted = false;
        piece.split_once(|letter| {
            quoted ^= letter == '"';
            letter == '>' && !quoted
        })
    })
}

fn attribute<'text>(tag: &'text str, name: &str) -> Option<&'text str> {
    let (_, rest) = tag.split_once(&format!("{name}=\""))?;
    rest.split_once('"').map(|(value, _)| value)
}

/// The lists of tokens with one tag name: the start tag, then the tokens.
fn lists(tag_name: &str) -> impl Iterator<Item = (&'static str, &'static str)> {
    TOKENS.into_iter().flat_map(move |file| {
        let lists = elements(file, "tokenList").chain(elements(file, "regexToken"));
        lists.filter(move |(tag, _)| attribute(tag, "tagname") == Some(tag_name))
    })
}

/// The values of one attribute of the tokens in the lists with one tag name.
fn values(tag_name: &str, name: &str) -> BTreeSet<&'static str> {
    let tokens = lists(tag_name).flat_map(|(_, body)| elements(body, "token"));
    tokens.filter_map(|(tag, _)| attribute(tag, name)).collect()
}

/// The values of one attribute of the lists themselves.
fn list_values(tag_name: &str, name: &str) -> BTreeSet<&'static str> {
    let tags = lists(tag_name).filter_map(|(tag, _)| attribute(tag, name));
    tags.collect()
}

#[track_caller]
fn all_known<T>(texts: &BTreeSet<&str>, from_table: impl Fn(&str) -> Option<T>) {
    assert!(!texts.is_empty());
    let unknown: Vec<_> = texts.iter().filter(|t| from_table(t).is_none()).collect();
    assert!(unknown.is_empty(), "no variant for {unknown:?}");
}

/// The tag names that a [`super::Part`] stands for. A new one in the tables needs a variant.
const TAG_NAMES: [&str; 46] = [
    "acidSymbols",
    "acidWord",
    "alkaneStemComponent",
    "alkaneStemModifier",
    "annulen",
    "biochemicalLinkage",
    "bridgeFormingO",
    "carbohydrateRingSize",
    "chargeSpecifier",
    "closebracket",
    "colonOrSemiColonDelimitedLocant",
    "cyclo",
    "fractionalMultiplier",
    "functionalClass",
    "functionalGroup",
    "functionalModifier",
    "fusedRingBridge",
    "fusion",
    "group",
    "heteroatom",
    "hydro",
    "hydrocarbonFusedRingSystem",
    "hyphen",
    "indicatedHydrogen",
    "ine",
    "infix",
    "isotopeSpecification",
    "lambdaConvention",
    "locant",
    "multiplier",
    "openbracket",
    "orthoMetaPara",
    "oxidationNumberSpecifier",
    "phaneLocants",
    "polyCyclicSpiro",
    "ringAssemblyMultiplier",
    "spiro",
    "spiroLocant",
    "stereoChemistry",
    "structuralCloseBracket",
    "structuralOpenBracket",
    "subtractivePrefix",
    "suffix",
    "suffixPrefix",
    "unsaturator",
    "vonBaeyer",
];

#[test]
fn every_kind_of_token_has_a_part() {
    let mut found = BTreeSet::new();
    for file in TOKENS {
        let lists = elements(file, "tokenList").chain(elements(file, "regexToken"));
        found.extend(lists.filter_map(|(tag, _)| attribute(tag, "tagname")));
    }
    // Tokens that only steer the grammar.
    assert!(found.remove("NA"));
    assert_eq!(found, BTreeSet::from(TAG_NAMES));
}

#[test]
fn every_group_has_its_type() {
    all_known(&list_values("group", "type"), GroupKind::from_table);
    all_known(&list_values("group", "subType"), GroupSubkind::from_table);
    for name in [
        GroupTrait::Joiner,
        GroupTrait::AdditiveBonds,
        GroupTrait::IminoLike,
        GroupTrait::NaturalIsMirrorImage,
    ] {
        let yes = BTreeSet::from(["yes"]);
        assert_eq!(values("group", name.as_table()), yes, "{name:?}");
    }
}

#[test]
fn every_suffix_has_its_type() {
    all_known(&list_values("suffix", "type"), SuffixKind::from_table);
    let mut names = values("suffix", "value");
    names.extend(values("suffix", "additionalValue"));
    // Letters that the grammar reads and nobody uses.
    assert!(names.remove("ose"));
    all_known(&names, SuffixName::from_table);
    let targets = values("infix", "value");
    let targets = targets.iter().filter_map(|text| text.split_once(':'));
    let targets = targets.map(|(target, _)| target).collect();
    all_known(&targets, InfixTarget::from_table);
}

#[test]
fn every_word_has_its_type() {
    let words = |name| {
        let rules = elements(WORD_RULES, "wordRule");
        let texts = rules.filter_map(move |(tag, _)| attribute(tag, name));
        texts.collect::<BTreeSet<_>>()
    };
    all_known(&words("name"), WordRule::from_table);
    all_known(&words("type"), WordKind::from_table);
    all_known(&values("functionalModifier", "value"), Modifier::from_table);
    let kinds = list_values("functionalGroup", "type")
        .into_iter()
        .filter(|kind| *kind != "functionalClass");
    let subkinds = list_values("functionalGroup", "subType")
        .into_iter()
        .filter(|kind| *kind != "none");
    let kinds = kinds.chain(subkinds).collect();
    all_known(&kinds, FunctionalGroupKind::from_table);
}

#[test]
fn every_small_part_has_its_type() {
    let shapes = values("alkaneStemModifier", "value");
    all_known(&shapes, AlkaneShape::from_table);
    all_known(&values("hydro", "value"), Hydro::from_table);
    let rings = values("hydrocarbonFusedRingSystem", "value");
    all_known(&rings, HydrocarbonRings::from_table);
    let mut spiro = values("polyCyclicSpiro", "value");
    spiro.extend(list_values("polyCyclicSpiro", "value"));
    all_known(&spiro, PolySpiro::from_table);
    let kinds = list_values("multiplier", "type");
    all_known(&kinds, MultiplierKind::from_table);
    let systems = list_values("isotopeSpecification", "type");
    all_known(&systems, IsotopeSystem::from_table);
}

#[test]
fn every_stereochemical_term_has_its_type() {
    let of = |kind: &str| {
        let lists = lists("stereoChemistry");
        let lists = lists.filter(|(tag, _)| attribute(tag, "type") == Some(kind));
        let tokens = lists.flat_map(|(_, body)| elements(body, "token"));
        let texts = tokens.filter_map(|(tag, _)| attribute(tag, "value"));
        texts.collect::<BTreeSet<_>>()
    };
    all_known(&of("cisOrTrans"), CisTrans::from_table);
    all_known(&of("endoExoSynAnti"), BridgeSide::from_table);
    all_known(&of("dlStereochemistry"), Handed::from_table);
    let prefixes = of("carbohydrateConfigurationalPrefix");
    let sides = prefixes.iter().flat_map(|text| text.split('/')).collect();
    all_known(&sides, Fischer::from_table);
    let groups = values("stereoChemistry", "stereoGroup");
    all_known(&groups, Certainty::from_table);
    let mut written = list_values("stereoChemistry", "type");
    // The types whose tokens are in the lists above, and the sign of rotation.
    for kind in [
        "RorS",
        "carbohydrateConfigurationalPrefix",
        "cisOrTrans",
        "dlStereochemistry",
        "endoExoSynAnti",
        "opticalRotation",
    ] {
        assert!(written.remove(kind), "{kind}");
    }
    all_known(&written, WrittenStereo::from_table);
}
