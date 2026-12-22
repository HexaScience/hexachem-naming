//! The configurations of double bonds, from the slashes beside them.

use std::collections::BTreeMap;

use super::symbols::{Problem, Slash};
use crate::fragment::atoms::{AtomId, BondId, DoubleBondSides};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Side};

/// The slashes of a text. Each one is read along the ends of its bond, the first one first.
pub(super) type Slashes = BTreeMap<BondId, Slash>;

/// Places the configuration of each double bond with a slash on both sides.
/// `SMILESFragmentBuilder.addBondStereoElements`
pub(super) fn place_sides(
    shop: &mut Workshop,
    fragment: FragmentId,
    slashes: &Slashes,
) -> Result<(), Problem> {
    if slashes.is_empty() {
        return Ok(());
    }
    for id in shop.fragment(fragment).bonds().to_vec() {
        let bond = shop.bond(id);
        if bond.order == BondOrder::Double {
            let sides = sides(shop, bond.ends(), slashes)?;
            shop.bond_mut(id).configuration = sides;
        }
    }
    Ok(())
}

/// Takes the first neighbour with a slash at each end, and checks that the others agree.
fn sides(
    shop: &Workshop,
    [from, to]: [AtomId; 2],
    slashes: &Slashes,
) -> Result<Option<DoubleBondSides>, Problem> {
    let before = heights(shop, from, slashes)?;
    let after = heights(shop, to, slashes)?;
    let (Some(before), Some(after)) = (before, after) else {
        return Ok(None);
    };
    Ok(Some(DoubleBondSides {
        path: [before.atom, from, to, after.atom],
        side: if before.height == after.height {
            Side::Same
        } else {
            Side::Opposite
        },
    }))
}

/// A neighbour of an end of a double bond, and whether it is above or below that end.
#[derive(Debug, Clone, Copy)]
struct Neighbour {
    atom: AtomId,
    height: Slash,
}

/// The first neighbour whose height is known. Two of them have to be on different sides.
fn heights(shop: &Workshop, end: AtomId, slashes: &Slashes) -> Result<Option<Neighbour>, Problem> {
    let mut first: Option<Neighbour> = None;
    for id in shop.atom(end).bonds() {
        let Some(slash) = slashes.get(id) else {
            continue;
        };
        let bond = shop.bond(*id);
        let atom = bond.other_end(end);
        let height = if bond.ends() == [end, atom] {
            *slash
        } else {
            slash.reversed()
        };
        if first.is_some_and(|first| first.height == height) {
            return Err(Problem::Wrong("the slashes at a double bond disagree"));
        }
        first = first.or(Some(Neighbour { atom, height }));
    }
    Ok(first)
}

impl Slash {
    const fn reversed(self) -> Self {
        match self {
            Self::Up => Self::Down,
            Self::Down => Self::Up,
        }
    }
}
