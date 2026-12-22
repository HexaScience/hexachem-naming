//! Which atom of an acid has the hydrogen, as `S-acid` says.

use std::collections::BTreeSet;

use super::parts::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::reading::Refusal;

/// Reads the elements in the letters of a suffix: S and Se in `ic s,se-acid`.
/// `SuffixApplier.getAcidicElements`
pub(super) fn elements_in(suffix: &str) -> Result<Vec<Element>, Refusal> {
    let unknown = || refused(format!("-{suffix} does not say which atom is acidic"));
    let start = suffix.split_once(' ').map_or(suffix, |(_, rest)| rest);
    let (symbols, _) = start.rsplit_once('-').ok_or_else(unknown)?;
    let element = |symbol: &str| {
        let mut letters = symbol.chars();
        let first = letters.next()?.to_ascii_uppercase();
        let rest = letters.as_str().to_ascii_lowercase();
        Element::from_symbol(&format!("{first}{rest}"))
    };
    let elements = symbols.split(',').map(element);
    elements.collect::<Option<_>>().ok_or_else(unknown)
}

/// Gives the acid hydrogens to these elements, as in `C(=S)O` to `C(=O)S`. Each element takes
/// another acid site. `SuffixApplier.swapElementsSuchThatThisElementIsAcidic`
pub(super) fn make_acidic(
    shop: &mut Workshop,
    fragment: FragmentId,
    elements: &[Element],
) -> Result<(), Refusal> {
    let mut settled = BTreeSet::new();
    for element in elements {
        let atom = settle(shop, fragment, *element, &settled).ok_or_else(|| {
            let symbol = element.symbol();
            refused(format!("no {symbol} of this acid can have the hydrogen"))
        })?;
        settled.insert(atom);
    }
    Ok(())
}

fn settle(
    shop: &mut Workshop,
    fragment: FragmentId,
    element: Element,
    settled: &BTreeSet<AtomId>,
) -> Option<AtomId> {
    let sites = &shop.fragment(fragment).acid_sites;
    let open: Vec<_> = sites
        .iter()
        .copied()
        .filter(|site| !settled.contains(site))
        .collect();
    let mut fitting = open.iter().copied();
    if let Some(site) = fitting.find(|site| shop.atom(*site).element == element) {
        shop.leave_alike(site);
        return Some(site);
    }
    let (site, other) = open.into_iter().find_map(|site| {
        let mut alike = shop.alike(site).iter().copied();
        let other = alike.find(|other| shop.atom(*other).element == element)?;
        Some((site, other))
    })?;
    exchange(shop, site, other);
    shop.leave_alike(other);
    shop.leave_alike(site);
    Some(site)
}

/// Exchanges the elements and the labels of two atoms.
fn exchange(shop: &mut Workshop, first: AtomId, second: AtomId) {
    let labels = [first, second].map(|atom| shop.atom(atom).locants().to_vec());
    let elements = [first, second].map(|atom| shop.atom(atom).element);
    for atom in [first, second] {
        shop.remove_locants(atom, |_| true);
    }
    for (atom, (labels, element)) in [second, first]
        .into_iter()
        .zip(labels.into_iter().zip(elements))
    {
        for label in labels {
            shop.add_locant(atom, label);
        }
        shop.atom_mut(atom).element = element;
    }
}
