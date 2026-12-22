//! The atom of an acid that an ester binds to, when the name gives its position.

use super::results::Results;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// `O`, `S`, `Se` and `Te`, which can stand in pairs.
const CHALCOGENS: [Element; 4] = [
    Element::OXYGEN,
    Element::SULFUR,
    Element::SELENIUM,
    Element::TELLURIUM,
];

impl Draft {
    /// Takes the acid site that a position such as `O`, `5` or `OS` names.
    /// `StructureBuilder.determineFunctionalAtomToUse`
    pub(super) fn take_acid_site_at(
        &mut self,
        acid: &Results,
        locant: &Locant,
    ) -> Result<AtomId, Refusal> {
        let shop = &mut self.workshop;
        let sites = acid.acid_sites(shop);
        let found = find_site(shop, &sites, locant);
        let site = found.ok_or_else(|| refused(format!("the acid has no free place {locant}")))?;
        shop.drop_acid_site(site);
        Ok(site)
    }
}

fn find_site(shop: &mut Workshop, sites: &[AtomId], locant: &Locant) -> Option<AtomId> {
    let is_element = |shop: &Workshop, atom: AtomId, symbol: &str| {
        let element = shop.atom(atom).element.known();
        element.is_some_and(|element| element.symbol() == symbol)
    };
    if let Some([neighbour, own]) = chalcogen_pair(locant) {
        // `OS-methyl`: the sulfur beside oxygen.
        let found = sites.iter().copied().find(|site| {
            let mut around = shop.neighbours(*site);
            let beside = around.next();
            around.next().is_none()
                && is_element(shop, *site, own.symbol())
                && beside.is_some_and(|beside| is_element(shop, beside, neighbour.symbol()))
        })?;
        shop.leave_alike(found);
        return Some(found);
    }
    let mut all = sites.iter().copied();
    if let Some(found) = all.find(|site| shop.has_locant(*site, locant)) {
        shop.leave_alike(found);
        return Some(found);
    }
    if locant.is_numeric() {
        // `5-methyl 2-aminopentanedioate`
        let mut all = sites.iter().copied();
        let found = all.find(|site| shop.leads_to(*site, locant))?;
        shop.leave_alike(found);
        return Some(found);
    }
    if !locant.is_element() {
        return None;
    }
    // Without primes the label means any atom of its element, as in `O,O-diethyl carbonate`. It
    // can also choose the atom that is sulfur, as in `S-methyl thioacetate`.
    let symbol = (locant.primes() == 0).then(|| locant.as_str());
    for site in sites {
        if symbol.is_some_and(|symbol| is_element(shop, *site, symbol)) {
            return Some(*site);
        }
        let alike = shop.alike(*site).iter().copied();
        let other = alike.filter(|other| other != site).find(|other| {
            shop.has_locant(*other, locant)
                || symbol.is_some_and(|symbol| is_element(shop, *other, symbol))
        });
        if let Some(other) = other {
            exchange(shop, *site, other);
            shop.leave_alike(*site);
            return Some(*site);
        }
    }
    None
}

/// Gives each of two atoms the element and the labels of the other.
fn exchange(shop: &mut Workshop, first: AtomId, second: AtomId) {
    let [old, new] = [first, second].map(|atom| shop.atom(atom).element);
    let labels = [first, second].map(|atom| shop.atom(atom).locants().to_vec());
    for atom in [first, second] {
        shop.remove_locants(atom, |_| true);
    }
    let [of_first, of_second] = labels;
    for (atom, element, labels) in [(first, new, of_second), (second, old, of_first)] {
        shop.atom_mut(atom).element = element;
        for label in labels {
            shop.add_locant(atom, label);
        }
    }
}

/// `OS` or `SeS`
fn chalcogen_pair(locant: &Locant) -> Option<[Element; 2]> {
    let named = |symbol: &str| {
        let mut all = CHALCOGENS.into_iter();
        all.find(|element| element.symbol() == symbol)
    };
    CHALCOGENS.into_iter().find_map(|first| {
        let rest = locant.as_str().strip_prefix(first.symbol())?;
        Some([first, named(rest)?])
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_of_chalcogens_is_told_from_one_symbol() {
        let pair = |text| chalcogen_pair(&Locant::from_normal(text));
        assert_eq!(pair("OS"), Some([Element::OXYGEN, Element::SULFUR]));
        assert_eq!(pair("SeS"), Some([Element::SELENIUM, Element::SULFUR]));
        assert_eq!(pair("STe"), Some([Element::SULFUR, Element::TELLURIUM]));
        assert_eq!(pair("Se"), None);
        assert_eq!(pair("O"), None);
        assert_eq!(pair("O'"), None);
    }
}
