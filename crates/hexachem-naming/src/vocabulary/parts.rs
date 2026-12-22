//! What each token of the tables is in a tree.

use super::groups::group;
use super::tables::Row;
use super::values::{bond_order, labels, locant, notation, number};
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::LoadError;
use crate::tree::functions::{FunctionalClass, FunctionalGroup, FunctionalGroupKind, Modifier};
use crate::tree::groups::Notation;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::{Infix, InfixTarget, Suffix, SuffixKind, SuffixShape};
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{
    AlkaneShape, BridgeSide, Certainty, ChiralSymbol, CisTrans, Fischer, Fraction, Handed,
    Heteroatom, Hydro, HydrocarbonRings, IsotopeSystem, LocantStyle, Multiplier, MultiplierKind,
    PolySpiro, StereoTerm, Subtraction, WrittenStereo,
};

/// A token of the tables.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Token {
    /// What it is in the tree. `None` for a token that only the grammar needs, such as the end of
    /// a substituent: it gives no node.
    pub(crate) part: Option<Part>,
    /// The position that the token brings with it, for [`crate::tree::arena::Node::locants`]. An
    /// acid suffix of a sugar always stands at position 1, and `ane` must not take a position
    /// that belongs to something else.
    pub(crate) locant: Option<Locant>,
}

/// The columns that a token may have when it is not a group.
const COLUMNS: [&str; 5] = [
    "value",
    "additionalValue",
    "labels",
    "locant",
    "stereoGroup",
];

/// Reads a token of a list. The tag name, the type and the subtype are columns of the list.
pub(super) fn token(list: &Row<'_>, row: &Row<'_>) -> Result<Token, LoadError> {
    let tag = list.needed("tagname")?;
    if tag != "group" {
        row.only(&COLUMNS)?;
    }
    of_tag(tag, list, row)
}

/// Reads a token that an expression gives. One row holds every column.
pub(super) fn token_of_pattern(row: &Row<'_>) -> Result<Token, LoadError> {
    of_tag(row.needed("tagname")?, row, row)
}

fn of_tag(tag: &str, list: &Row<'_>, row: &Row<'_>) -> Result<Token, LoadError> {
    if list.yes("ignoreWhenWritingXML")? {
        return Ok(Token {
            part: None,
            locant: None,
        });
    }
    let part = match without_value(tag) {
        Some(part) => part,
        None => with_value(tag, list, row)?,
    };
    Ok(Token {
        part: Some(part),
        locant: row.typed("locant", locant)?,
    })
}

/// The parts that are the same for every token of a tag name.
fn without_value(tag: &str) -> Option<Part> {
    Some(match tag {
        "acidSymbols" => Part::AcidSymbols,
        "acidWord" => Part::AcidWord,
        "annulen" => Part::Annulen,
        "biochemicalLinkage" => Part::WrittenLinkage,
        "bridgeFormingO" => Part::BridgeEnding,
        "closebracket" => Part::CloseBracket,
        "colonOrSemiColonDelimitedLocant" => Part::WrittenLocantSets,
        "cyclo" => Part::Cyclo,
        "fusion" => Part::WrittenFusion,
        "hyphen" => Part::Hyphen,
        "indicatedHydrogen" => Part::WrittenHydrogens,
        "ine" => Part::Ine,
        "lambdaConvention" => Part::WrittenLambda,
        "openbracket" => Part::OpenBracket,
        "orthoMetaPara" => Part::OrthoMetaPara,
        "phaneLocants" => Part::WrittenPhaneLocants,
        "spiro" => Part::WrittenSpiro,
        "spiroLocant" => Part::WrittenSpiroLocants,
        "structuralCloseBracket" => Part::StructuralCloseBracket,
        "structuralOpenBracket" => Part::StructuralOpenBracket,
        "vonBaeyer" => Part::WrittenBicycle,
        _ => return None,
    })
}

/// The parts that depend on the value, the type or the subtype.
fn with_value(tag: &str, list: &Row<'_>, row: &Row<'_>) -> Result<Part, LoadError> {
    Ok(match tag {
        "alkaneStemComponent" => Part::AlkaneCount(row.needed_typed("value", number)?),
        "alkaneStemModifier" => Part::AlkaneShape(row.typed("value", AlkaneShape::from_table)?),
        "carbohydrateRingSize" => Part::SugarRing(row.needed_typed("value", number)?),
        "chargeSpecifier" => Part::Charge(row.needed_typed("value", number)?),
        "fractionalMultiplier" => Part::Fraction(row.needed_typed("value", fraction)?),
        "functionalClass" => Part::FunctionalClass(functional_class(list, row)?),
        "functionalGroup" => Part::FunctionalGroup(functional_group(list, row)?),
        "functionalModifier" => Part::Modifier(row.needed_typed("value", Modifier::from_table)?),
        "fusedRingBridge" => Part::RingBridge(row.needed_typed("value", notation)?),
        "group" => Part::Group(Box::new(group(list, row)?)),
        "heteroatom" => Part::Heteroatom(Heteroatom {
            structure: row.needed_typed("value", notation)?,
            lambda: None,
        }),
        "hydro" => Part::Hydro(row.needed_typed("value", Hydro::from_table)?),
        "hydrocarbonFusedRingSystem" => {
            Part::HydrocarbonRings(row.needed_typed("value", HydrocarbonRings::from_table)?)
        }
        "infix" => Part::Infix(row.needed_typed("value", infix)?),
        "isotopeSpecification" => {
            Part::WrittenIsotopes(list.needed_typed("type", IsotopeSystem::from_table)?)
        }
        "locant" => {
            let style = list.typed("type", |text| {
                (text == "bracketedLocant").then_some(LocantStyle::Bracketed)
            })?;
            Part::WrittenLocants(style.unwrap_or(LocantStyle::Plain))
        }
        "multiplier" => Part::Multiplier(Multiplier {
            kind: list.needed_typed("type", MultiplierKind::from_table)?,
            count: row.needed_typed("value", number)?,
        }),
        "oxidationNumberSpecifier" => Part::OxidationNumber(row.needed_typed("value", number)?),
        "polyCyclicSpiro" => Part::PolySpiro(row.needed_typed("value", PolySpiro::from_table)?),
        "ringAssemblyMultiplier" => Part::RingAssembly(row.needed_typed("value", number)?),
        "stereoChemistry" => Part::Stereo(stereo_term(list, row)?),
        "subtractivePrefix" => Part::Subtraction(subtraction(list, row)?),
        "suffix" => Part::Suffix(Box::new(suffix(list, row)?)),
        "suffixPrefix" => Part::SuffixPrefix(row.needed_typed("value", notation)?),
        "unsaturator" => Part::Unsaturation(row.needed_typed("value", bond_order)?),
        _ => return Err(list.wrong(format_args!("no part for the tag name {tag}"))),
    })
}

/// `3/2`
fn fraction(text: &str) -> Option<Fraction> {
    let (numerator, denominator) = text.split_once('/')?;
    Some(Fraction {
        numerator: number(numerator)?,
        denominator: number(denominator)?,
    })
}

/// `-O:[Se|2]`: what is replaced, then what replaces it.
fn infix(text: &str) -> Option<Infix> {
    let (target, by) = text.split_once(':')?;
    Some(Infix {
        replaces: InfixTarget::from_table(target)?,
        by: Notation::new(by),
    })
}

fn functional_class(list: &Row<'_>, row: &Row<'_>) -> Result<FunctionalClass, LoadError> {
    match list.column("subType") {
        None => row.needed_typed("value", |text| match text {
            "ester" => Some(FunctionalClass::Ester),
            "salt" => Some(FunctionalClass::Salt),
            _ => None,
        }),
        Some("acetalLike") => row.needed_typed("value", |text| {
            let (one, other) = text.split_once(',')?;
            let elements = [Element::from_symbol(one)?, Element::from_symbol(other)?];
            Some(FunctionalClass::Acetal(elements))
        }),
        Some("glycolOrHalohydrin") => row
            .needed_typed("value", notation)
            .map(FunctionalClass::Glycol),
        Some(_) => Err(list.wrong("unknown subtype of a functional class")),
    }
}

fn functional_group(list: &Row<'_>, row: &Row<'_>) -> Result<FunctionalGroup, LoadError> {
    let column = if list.column("type") == Some("functionalClass") {
        "subType"
    } else {
        "type"
    };
    Ok(FunctionalGroup {
        kind: list.needed_typed(column, FunctionalGroupKind::from_table)?,
        structure: row.needed_typed("value", notation)?,
        labels: labels(row)?,
    })
}

fn stereo_term(list: &Row<'_>, row: &Row<'_>) -> Result<StereoTerm, LoadError> {
    Ok(match list.needed("type")? {
        "RorS" => StereoTerm::Chiral {
            symbol: row.needed_typed("value", ChiralSymbol::from_table)?,
            certainty: row
                .typed("stereoGroup", Certainty::from_table)?
                .unwrap_or(Certainty::Absolute),
        },
        "carbohydrateConfigurationalPrefix" => {
            let sides = |text: &str| text.split('/').map(Fischer::from_table).collect();
            StereoTerm::SugarPrefix(row.needed_typed("value", sides)?)
        }
        "cisOrTrans" => StereoTerm::CisTrans(row.needed_typed("value", CisTrans::from_table)?),
        "dlStereochemistry" => StereoTerm::Handed(row.needed_typed("value", Handed::from_table)?),
        "endoExoSynAnti" => StereoTerm::Bridge(row.needed_typed("value", BridgeSide::from_table)?),
        "opticalRotation" => StereoTerm::OpticalRotation,
        _ => StereoTerm::Written(list.needed_typed("type", WrittenStereo::from_table)?),
    })
}

fn subtraction(list: &Row<'_>, row: &Row<'_>) -> Result<Subtraction, LoadError> {
    let element = || row.needed_typed("value", Element::from_symbol);
    match list.needed("type")? {
        "anhydro" => Ok(Subtraction::Anhydro),
        "dehydro" => Ok(Subtraction::Dehydro),
        "deoxy" => element().map(Subtraction::Deoxy),
        "heteratomRemoval" => element().map(Subtraction::Heteroatom),
        _ => Err(list.wrong("unknown type of a subtractive prefix")),
    }
}

fn suffix(list: &Row<'_>, row: &Row<'_>) -> Result<Suffix, LoadError> {
    let kind = list.needed_typed("type", SuffixKind::from_table)?;
    let shape = list.typed("subType", |text| match text {
        "cycleformer" => Some(SuffixShape::CycleFormer),
        "terminal" => Some(SuffixShape::Terminal),
        _ => None,
    })?;
    let name = row.needed_typed("value", SuffixName::from_table)?;
    let mut suffix = Suffix::new(kind, shape.unwrap_or(SuffixShape::Usual), name);
    suffix.also = row.typed("additionalValue", SuffixName::from_table)?;
    Ok(suffix)
}
