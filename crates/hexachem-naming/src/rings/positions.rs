//! Small steps that several kinds of rings share.

use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::reading::Refusal;

/// Whether the name says where the heteroatoms or the common bonds of a ring system are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub(crate) enum Positions {
    Known,
    /// The name left them out, the first free places were taken and others are possible. The rest
    /// of the name can make up for it, as in `benzofuran`, so the caller decides whether this is a
    /// doubt.
    Assumed,
}

/// A name whose parts do not fit together, as a refusal that says why.
pub(super) fn broken(reason: impl Into<String>) -> Refusal {
    Refusal::Contradiction(reason.into())
}

/// The atom at a position, or the refusal that names the position.
///
/// A ring system without certain numbers has no positions, so its name ends here too.
pub(super) fn atom_at(
    shop: &Workshop,
    fragment: FragmentId,
    locant: &Locant,
) -> Result<AtomId, Refusal> {
    let atom = shop.atom_at(fragment, locant);
    atom.ok_or_else(|| broken(format!("the ring has no position {locant}")))
}

/// The atom at a position whose prime may be forgotten, as in `2,2-bipyridine`.
pub(super) fn atom_at_or_primed(
    shop: &Workshop,
    fragment: FragmentId,
    locant: &Locant,
) -> Result<AtomId, Refusal> {
    if locant.primes() == 0 && shop.atom_at(fragment, locant).is_none() {
        return atom_at(shop, fragment, &locant.with_primes(1));
    }
    atom_at(shop, fragment, locant)
}

/// Adds primes to the numbers of a fragment. Labels such as `N` stay.
/// `FragmentTools.relabelNumericLocants`
pub(super) fn add_primes(shop: &mut Workshop, fragment: FragmentId, primes: usize) {
    if primes == 0 {
        return;
    }
    for atom in shop.fragment(fragment).atoms().to_vec() {
        let old: Vec<_> = shop.atom(atom).locants().to_vec();
        shop.remove_locants(atom, |_| true);
        for label in old {
            let new = if label.is_numeric() {
                label.with_primes(label.primes() + primes)
            } else {
                label
            };
            shop.add_locant(atom, new);
        }
    }
}

/// Lets `new` wait for a double bond when `old`, whose place it takes, does.
pub(super) fn carry_conjugation(shop: &mut Workshop, old: AtomId, new: AtomId) {
    if shop.atom(old).conjugation == Conjugation::Pending {
        shop.atom_mut(new).conjugation = Conjugation::Pending;
    }
}

/// What stands between the first opening bracket and the last sign: `4.5` for `spiro[4.5]-`.
pub(super) fn inside_brackets(text: &str) -> Result<&str, Refusal> {
    let open = ['[', '(', '{'];
    let close = [']', ')', '}'];
    let inside = text
        .split_once(open)
        .and_then(|(_, rest)| rest.trim_end_matches('-').strip_suffix(close));
    inside.ok_or_else(|| broken(format!("{text} has no brackets")))
}

/// A number of a ring descriptor. A length that no molecule has is refused here.
pub(super) fn number(text: &str) -> Result<usize, Refusal> {
    let number = text.parse::<u16>().map(usize::from);
    number.map_err(|error| broken(format!("{text} is no length of a chain: {error}")))
}

/// The amount as units of work.
pub(super) fn units(amount: usize) -> u64 {
    u64::try_from(amount).unwrap_or(u64::MAX)
}
