//! The text of an isotope term, such as `(2-14C)` or `-1,1-d2`.

use super::terms::IsotopeSystem;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// Atoms of one element that get a mass number.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Isotopes {
    pub(crate) element: Element,
    pub(crate) mass: u16,
    pub(crate) count: u16,
    /// One for each atom, or none at all when the name gives no position.
    pub(crate) locants: Vec<Locant>,
}

impl Isotopes {
    /// Reads the text of one token. `IsotopeSpecificationParser.parseIsotopeSpecification`
    pub(crate) fn read(text: &str, system: IsotopeSystem) -> Result<Self, Refusal> {
        let unknown = || Refusal::Unknown {
            rest: text.to_owned(),
        };
        let (positions, isotope) = match (text.rsplit_once('-'), system) {
            // `-1-d` and `-d`: the term follows the group.
            (Some(("", isotope)), IsotopeSystem::Boughton) => (None, isotope),
            (Some((positions, isotope)), IsotopeSystem::Boughton) => (
                Some(positions.strip_prefix('-').ok_or_else(unknown)?),
                isotope,
            ),
            (None, IsotopeSystem::Boughton) => return Err(unknown()),
            // `1-14C` and `14C`: the term stands in brackets in front of the group.
            (Some((positions, isotope)), IsotopeSystem::Iupac) => (Some(positions), isotope),
            (None, IsotopeSystem::Iupac) => split_heavy_carbon(text).unwrap_or((None, text)),
        };
        let nuclide = isotope.trim_end_matches(|last: char| last.is_ascii_digit());
        let count = isotope
            .strip_prefix(nuclide)
            .filter(|count| !count.is_empty());
        let (mass, element) = if nuclide == "d" && system == IsotopeSystem::Boughton {
            (2, Element::HYDROGEN)
        } else {
            let symbol = nuclide.trim_start_matches(|first: char| first.is_ascii_digit());
            let mass = nuclide.strip_suffix(symbol).ok_or_else(unknown)?;
            let mass = mass.parse::<u16>().map_err(|_error| unknown())?;
            (mass, Element::from_symbol(symbol).ok_or_else(unknown)?)
        };
        let count = count.map(str::parse::<u16>).transpose();
        let count = count.map_err(|_error| unknown())?;
        let locants = positions.map_or_else(Vec::new, |list| list.split(',').map(label).collect());
        if locants.iter().any(|locant| locant.as_str().is_empty()) || count == Some(0) {
            return Err(unknown());
        }
        if !exists(element, mass) {
            let reason = format!("\"{text}\" names an atom of {element} that does not exist");
            return Err(Refusal::Contradiction(reason));
        }
        let positions = u16::try_from(locants.len()).map_err(|_error| unknown())?;
        let count = match count {
            Some(count) if positions != 0 && positions != count => {
                return Err(Refusal::Contradiction(format!(
                    "\"{text}\" has {positions} positions for {count} atoms"
                )));
            }
            Some(count) => count,
            None => positions.max(1),
        };
        Ok(Self {
            element,
            mass,
            count,
            locants,
        })
    }

    /// Whether the mass is one that chemists use as a label. Another one is more likely an error,
    /// or a configuration: `28S` can be the position 28.
    pub(crate) fn is_usual(&self) -> bool {
        let usual = match self.element {
            Element::HYDROGEN => 1..=3,
            Element::CARBON => 11..=14,
            Element::NITROGEN => 13..=15,
            Element::OXYGEN => 15..=18,
            Element::PHOSPHORUS => 30..=33,
            Element::SULFUR => 32..=38,
            _ => return true,
        };
        usual.contains(&self.mass)
    }
}

/// The lightest and the heaviest known atom of the elements up to argon, from the evaluation
/// NUBASE2020 (Chinese Physics C 45, 030001).
const KNOWN_MASSES: [[u16; 2]; 18] = [
    [1, 7],
    [3, 10],
    [4, 13],
    [5, 16],
    [6, 21],
    [8, 23],
    [10, 25],
    [11, 28],
    [13, 31],
    [15, 34],
    [17, 39],
    [19, 40],
    [21, 43],
    [22, 45],
    [24, 47],
    [26, 49],
    [28, 52],
    [29, 54],
];

/// Whether an atom with this mass is possible. OPSIN only asks for as many particles as protons.
///
/// The known atoms of every element behind argon have between 1.6 and 3.2 times as many particles
/// as protons.
fn exists(element: Element, mass: u16) -> bool {
    let protons = u16::from(element.number());
    let known = usize::from(protons).checked_sub(1);
    if let Some([lightest, heaviest]) = known.and_then(|place| KNOWN_MASSES.get(place)) {
        return (*lightest..=*heaviest).contains(&mass);
    }
    (protons * 16..=protons * 32).contains(&mass.saturating_mul(10))
}

/// `113C` for `1-13C`, as some programs write it. Carbon has no nuclide above 22, so the two last
/// digits are the mass.
fn split_heavy_carbon(text: &str) -> Option<(Option<&str>, &str)> {
    let end = text.find('C')?;
    let digits = text.get(..end)?;
    let is_count = text
        .get(end + 1..)?
        .bytes()
        .all(|sign| sign.is_ascii_digit());
    let is_long = digits.len() > 2 && digits.bytes().all(|sign| sign.is_ascii_digit());
    let split = end.checked_sub(2)?;
    let (position, isotope) = text.split_at_checked(split)?;
    let is_carbon =
        isotope.starts_with("11") || isotope.starts_with("13") || isotope.starts_with("14");
    (is_long && is_count && is_carbon).then_some((Some(position), isotope))
}

/// A label with `1A` corrected to `1a`. `OpsinTools.fixLocantCapitalisation`
fn label(text: &str) -> Locant {
    let digits = text.strip_suffix(|last: char| ('A'..='G').contains(&last));
    let is_number =
        |digits: &str| !digits.is_empty() && digits.bytes().all(|digit| digit.is_ascii_digit());
    if digits.is_some_and(is_number) {
        Locant::from_normal(&text.to_ascii_lowercase())
    } else {
        Locant::from_normal(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str, system: IsotopeSystem) -> (&'static str, u16, u16, String) {
        let term = Isotopes::read(text, system).unwrap();
        let locants: Vec<_> = term.locants.iter().map(Locant::as_str).collect();
        let symbol = term.element.symbol();
        (symbol, term.mass, term.count, locants.join(","))
    }

    /// OPSIN has no unit test for its class. Most of these terms come from the names in
    /// `fixtures/names/isotopes.txt` of the corpus, and the others follow its two patterns.
    #[test]
    fn terms_of_cas_follow_the_group() {
        let cases = [
            ("-d", ("H", 2, 1, "")),
            ("-d4", ("H", 2, 4, "")),
            ("-2-d", ("H", 2, 1, "2")),
            ("-N,N,N',N'-d4", ("H", 2, 4, "N,N,N',N'")),
            ("-N,3-d2", ("H", 2, 2, "N,3")),
            ("-1-13C", ("C", 13, 1, "1")),
            ("-15N2", ("N", 15, 2, "")),
            ("-1A-d", ("H", 2, 1, "1a")),
        ];
        for (text, (symbol, mass, count, locants)) in cases {
            let expected = (symbol, mass, count, locants.to_owned());
            assert_eq!(read(text, IsotopeSystem::Boughton), expected, "{text}");
        }
    }

    #[test]
    fn terms_of_iupac_stand_before_the_group() {
        let cases = [
            ("14C", ("C", 14, 1, "")),
            ("2H3", ("H", 2, 3, "")),
            ("2-14C", ("C", 14, 1, "2")),
            ("1,2-13C2", ("C", 13, 2, "1,2")),
            ("1,2-13C", ("C", 13, 2, "1,2")),
            ("alpha,alpha,alpha-2H3", ("H", 2, 3, "alpha,alpha,alpha")),
            ("131I", ("I", 131, 1, "")),
            ("4a-36Cl", ("Cl", 36, 1, "4a")),
            // Without its hyphen.
            ("113C", ("C", 13, 1, "1")),
            ("1214C", ("C", 14, 1, "12")),
        ];
        for (text, (symbol, mass, count, locants)) in cases {
            let expected = (symbol, mass, count, locants.to_owned());
            assert_eq!(read(text, IsotopeSystem::Iupac), expected, "{text}");
        }
    }

    #[test]
    fn positions_and_atoms_are_as_many() {
        let refused = Isotopes::read("1,2-13C3", IsotopeSystem::Iupac);
        assert!(matches!(refused, Err(Refusal::Contradiction(_))));
        let refused = Isotopes::read("-1-d2", IsotopeSystem::Boughton);
        assert!(matches!(refused, Err(Refusal::Contradiction(_))));
    }

    #[test]
    fn an_atom_has_a_possible_mass() {
        let read = |text| Isotopes::read(text, IsotopeSystem::Iupac);
        for text in [
            "12S", "11S", "10S", "25S", "50S", "9N", "26N", "200C", "4-12S", "8H2", "60I", "999U",
        ] {
            assert!(
                matches!(read(text), Err(Refusal::Contradiction(_))),
                "{text}"
            );
        }
        for text in [
            "35S", "14C", "8C", "125I", "131I", "99Tc", "235U", "75Se", "40K",
        ] {
            read(text).unwrap();
        }
        let usual = ["32S", "15N", "18O", "2H3", "32P", "125I"];
        let strange = ["28S", "45S", "10N", "20C", "24P"];
        assert!(usual.into_iter().all(|text| read(text).unwrap().is_usual()));
        assert!(
            !strange
                .into_iter()
                .any(|text| read(text).unwrap().is_usual())
        );
    }

    #[test]
    fn other_texts_are_refused() {
        let boughton = [
            "", "d", "1-d", "-", "-d0", "-1,-d", "-14", "-14Xx", "-99999C",
        ];
        let iupac = ["", "C", "d", "14c", "14", ",1-14C", "-14C", "14C99999"];
        let boughton = boughton.map(|text| (text, IsotopeSystem::Boughton));
        let iupac = iupac.map(|text| (text, IsotopeSystem::Iupac));
        for (text, system) in boughton.into_iter().chain(iupac) {
            let rest = text.to_owned();
            let refused = Isotopes::read(text, system);
            assert_eq!(refused, Err(Refusal::Unknown { rest }), "{text}");
        }
    }
}
