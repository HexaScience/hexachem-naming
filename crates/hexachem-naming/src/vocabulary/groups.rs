//! The columns of the tokens that have atoms.

use super::tables::Row;
use super::values::{
    atom_labels, bond_order, labels, list_of, locant, notation, number, rank, ranks,
};
use crate::reading::LoadError;
use crate::tree::groups::{
    Added, Addition, AdditionPlace, AtomPlace, FaceAtom, Group, GroupKind, GroupSubkind,
    GroupTrait, OxidationStates,
};
use crate::tree::table_enum::TableValue as _;

/// Every column of a group.
const COLUMNS: [&str; 20] = [
    "value",
    "acceptsAdditiveBonds",
    "addBond",
    "addGroup",
    "addHeteroAtom",
    "additionalValue",
    "alphaBetaClockWiseAtomOrdering",
    "commonOxidationStatesAndMax",
    "defaultInID",
    "defaultInLocant",
    "frontLocantsExpected",
    "functionalIDs",
    "fusedRingNumbering",
    "iminoLike",
    "labels",
    "naturalEntIsOpposite",
    "outIDs",
    "suffixAppliesTo",
    "suffixAppliesToByDefault",
    "usableAsAJoiner",
];

/// The traits that the tables have a column for.
const TRAITS: [GroupTrait; 4] = [
    GroupTrait::Joiner,
    GroupTrait::AdditiveBonds,
    GroupTrait::IminoLike,
    GroupTrait::NaturalIsMirrorImage,
];

pub(super) fn group(list: &Row<'_>, row: &Row<'_>) -> Result<Group, LoadError> {
    row.only(&COLUMNS)?;
    let kind = list.needed_typed("type", GroupKind::from_table)?;
    let subkind = list.needed_typed("subType", GroupSubkind::from_table)?;
    let mut group = Group::new(kind, subkind, row.needed_typed("value", notation)?);
    group.labels = labels(row)?;
    for asked in TRAITS {
        if row.yes(asked.as_table())? {
            group.traits.push(asked);
        }
    }
    group.open_ends = ranks(row, "outIDs")?;
    group.acid_sites = ranks(row, "functionalIDs")?;
    group.suffix_sites = ranks(row, "suffixAppliesTo")?;
    group.usual_suffix_sites = ranks(row, "suffixAppliesToByDefault")?;
    let rank = row.typed("defaultInID", rank)?.map(AtomPlace::Rank);
    let label = row.typed("defaultInLocant", locant)?.map(AtomPlace::Locant);
    if rank.is_some() && label.is_some() {
        return Err(row.wrong("two atoms for a substituent without a position"));
    }
    group.entry = rank.or(label);
    let front = row.typed("frontLocantsExpected", |text| list_of(text, ',', locant))?;
    group.front_locants = front.unwrap_or_default();
    group.additions = additions(row)?;
    group.open_chain = row.typed("additionalValue", notation)?;
    let fused = row.typed("fusedRingNumbering", atom_labels)?;
    group.fused_labels = fused.unwrap_or_default();
    let faces = row.typed("alphaBetaClockWiseAtomOrdering", |text| {
        list_of(text, '/', face_atom)
    })?;
    group.face_order = faces.unwrap_or_default();
    group.oxidation = row.typed("commonOxidationStatesAndMax", oxidation_states)?;
    Ok(group)
}

fn face_atom(text: &str) -> Option<FaceAtom> {
    if text == "UnlabelledO" {
        Some(FaceAtom::UnlabelledOxygen)
    } else {
        locant(text).map(FaceAtom::Locant)
    }
}

/// `2,3:6`
fn oxidation_states(text: &str) -> Option<OxidationStates> {
    let (common, highest) = text.split_once(':')?;
    Some(OxidationStates {
        common: list_of(common, ',', number)?,
        highest: number(highest)?,
    })
}

/// The three columns that add something to the structure. No token has more than one of them.
fn additions(row: &Row<'_>) -> Result<Vec<Addition>, LoadError> {
    let group = |text: &str| notation(text).map(Added::Group);
    let heteroatom = |text: &str| notation(text).map(Added::Heteroatom);
    let bond = |text: &str| bond_order(text).map(Added::Bond);
    let read = |column, what: &dyn Fn(&str) -> Option<Added>| {
        row.typed(column, |text| list_of(text, ';', |one| addition(one, what)))
    };
    let columns = [
        read("addGroup", &group)?,
        read("addHeteroAtom", &heteroatom)?,
        read("addBond", &bond)?,
    ];
    Ok(columns.into_iter().flatten().flatten().collect())
}

/// `C defaultLocant 4 alpha`: what is added, the word for the place, the place, and the label of
/// the new atom. The label may be missing, and so may the place.
fn addition(text: &str, what: impl Fn(&str) -> Option<Added>) -> Option<Addition> {
    let words: Vec<_> = text.split(' ').collect();
    let (added, place, label) = match *words.as_slice() {
        [added] => (added, AdditionPlace::Unstated, None),
        [added, word, place] => (added, addition_place(word, place)?, None),
        [added, word, place, label] => (added, addition_place(word, place)?, Some(locant(label)?)),
        _ => return None,
    };
    Some(Addition {
        what: what(added)?,
        place,
        label,
    })
}

fn addition_place(word: &str, place: &str) -> Option<AdditionPlace> {
    if place == "required" {
        return (word == "locant").then_some(AdditionPlace::Required);
    }
    let by_rank = || rank(place).map(AtomPlace::Rank);
    let by_label = || locant(place).map(AtomPlace::Locant);
    match word {
        "id" => by_rank().map(AdditionPlace::Fixed),
        "locant" => by_label().map(AdditionPlace::Fixed),
        "defaultId" => by_rank().map(AdditionPlace::Usual),
        "defaultLocant" => by_label().map(AdditionPlace::Usual),
        _ => None,
    }
}
