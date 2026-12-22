//! The values that several tables write in the same way.

use std::str::FromStr;

use super::tables::Row;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::LoadError;
use crate::tree::groups::{AtomRank, Labels, Notation};

pub(super) fn number<N: FromStr>(text: &str) -> Option<N> {
    text.parse().ok()
}

pub(super) fn bond_order(text: &str) -> Option<BondOrder> {
    match text {
        "1" => Some(BondOrder::Single),
        "2" => Some(BondOrder::Double),
        "3" => Some(BondOrder::Triple),
        _ => None,
    }
}

/// A SMILES text. It is read by the module `notation`, so only an empty one is refused here.
pub(super) fn notation(text: &str) -> Option<Notation> {
    (!text.is_empty()).then(|| Notation::new(text))
}

/// A label. The tables write them in their normal form.
pub(super) fn locant(text: &str) -> Option<Locant> {
    (!text.is_empty()).then(|| Locant::from_normal(text))
}

/// The column `labels` of a group or of a group that a suffix adds.
pub(super) fn labels(row: &Row<'_>) -> Result<Labels, LoadError> {
    let labels = row.typed("labels", |text| match text {
        "none" => Some(Labels::None),
        "numeric" => Some(Labels::Numeric),
        "fusedRing" => Some(Labels::FusedRing),
        _ => atom_labels(text).map(Labels::Listed),
    })?;
    Ok(labels.unwrap_or(Labels::None))
}

/// A column with the places of atoms, as `1,1,4`. An atom may be there several times.
pub(super) fn ranks(row: &Row<'_>, column: &str) -> Result<Vec<AtomRank>, LoadError> {
    let ranks = row.typed(column, |text| list_of(text, ',', rank))?;
    Ok(ranks.unwrap_or_default())
}

pub(super) fn rank(text: &str) -> Option<AtomRank> {
    number(text).and_then(AtomRank::new)
}

/// The values between the signs. `None` when one of them does not fit.
pub(super) fn list_of<T>(
    text: &str,
    sign: char,
    read: impl Fn(&str) -> Option<T>,
) -> Option<Vec<T>> {
    text.split(sign).map(read).collect()
}

/// `1/2,ortho//3`: the labels of each atom. The third atom of the example has none.
pub(super) fn atom_labels(text: &str) -> Option<Vec<Vec<Locant>>> {
    list_of(text, '/', |atom| {
        if atom.is_empty() {
            Some(Vec::new())
        } else {
            list_of(atom, ',', locant)
        }
    })
}
