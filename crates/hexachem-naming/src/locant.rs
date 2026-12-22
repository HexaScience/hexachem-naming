//! The label of a position, such as `2`, `4a`, `N'` or `alpha`.

use std::fmt;

use crate::molecule::Element;

/// The Greek letters that can follow an element, as in `Nalpha`.
const GREEK: [&str; 8] = [
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "omega",
];

/// A label in its normal form.
///
/// Greek letters are spelled out in lower case, primes are `'` and stand at the end, and a
/// superscript follows `^`. The two ends of a bond are `4(10)`. Only the package that reads locants builds one from the text of a
/// name, so that two labels for the same position are always equal.
///
/// The type has no order on purpose: `10` stands before `2` in a dictionary. Use
/// [`Locant::ring_place`] to sort positions.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(crate) struct Locant(Box<str>);

/// The place of a numbered position in a ring. The fields are in the order of the comparison, so
/// `2` stands before `2a`, `2a` before `3`, and all of them before `1'`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct RingPlace {
    primes: usize,
    number: u32,
    letter: Option<char>,
}

/// A label such as `N5` or `O'beta`: the element beside a numbered atom, not the atom itself.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ElementBeside {
    pub(crate) element: Element,
    /// The primes behind the element: how many atoms of this element to pass over.
    pub(crate) primes: usize,
    /// The label of the atom beside it.
    pub(crate) neighbour: Locant,
}

impl Locant {
    /// Wraps a label that is already in its normal form.
    pub(crate) fn from_normal(text: &str) -> Self {
        Self(text.into())
    }

    /// The symbol of an element with primes, such as `N'` for the second nitrogen.
    pub(crate) fn from_element(element: Element, primes: usize) -> Self {
        Self(format!("{element}{}", "'".repeat(primes)).into())
    }

    pub(crate) fn as_str(&self) -> &str {
        &self.0
    }

    /// The label without the primes at its end.
    pub(crate) fn base(&self) -> &str {
        self.0.trim_end_matches('\'')
    }

    /// The number of primes at the end: 2 for `3''`.
    pub(crate) fn primes(&self) -> usize {
        self.0.len() - self.base().len()
    }

    /// The same label with another number of primes.
    pub(crate) fn with_primes(&self, primes: usize) -> Self {
        Self(format!("{}{}", self.base(), "'".repeat(primes)).into())
    }

    /// Whether the label is the symbol of an element, with or without primes, such as `N'`.
    ///
    /// Any capital with or without a small letter counts, as in OPSIN, so `R` does too.
    pub(crate) fn is_element(&self) -> bool {
        let mut letters = self.base().chars();
        letters
            .next()
            .is_some_and(|first| first.is_ascii_uppercase())
            && letters.next().is_none_or(|next| next.is_ascii_lowercase())
            && letters.next().is_none()
    }

    /// Whether the label is a number, with or without a superscript, a letter and primes, such as
    /// `2`, `4a'` or `1^4`.
    pub(crate) fn is_numeric(&self) -> bool {
        is_numeric(self.base())
    }

    /// The place among the numbered positions of a ring. `None` for `N`, `alpha` or `1^4`, which
    /// have no such place.
    pub(crate) fn ring_place(&self) -> Option<RingPlace> {
        let base = self.base();
        let digits = base.trim_end_matches(|last: char| last.is_ascii_lowercase());
        let mut letters = base.strip_prefix(digits)?.chars();
        let letter = letters.next();
        if letters.next().is_some() || !is_number(digits) {
            return None;
        }
        Some(RingPlace {
            primes: self.primes(),
            number: digits.parse().ok()?,
            letter,
        })
    }

    /// The two ends of a bond that is written as `4(10)`. `None` for every other label.
    pub(crate) fn bond_ends(&self) -> Option<[Self; 2]> {
        let (from, rest) = self.0.split_once('(')?;
        let to = Self::from_normal(rest.strip_suffix(')')?);
        (!from.is_empty() && to.is_numeric()).then(|| [Self::from_normal(from), to])
    }

    /// Splits `N5`, `N'5` or `Nalpha`. `None` for every other label.
    pub(crate) fn element_beside(&self) -> Option<ElementBeside> {
        let second = self.0.chars().nth(1)?;
        // The short symbol comes first, so that `Nbeta` is nitrogen beside beta. OPSIN tries the
        // long one, takes `Nbeta` for niobium beside eta, and finds nothing.
        let lengths: &[usize] = if second.is_ascii_lowercase() {
            &[1, 2]
        } else {
            &[1]
        };
        lengths.iter().find_map(|&length| {
            let (symbol, rest) = self.0.split_at_checked(length)?;
            let neighbour = rest.trim_start_matches('\'');
            let label = Self::from_normal(neighbour);
            if !(is_numeric(label.base()) || GREEK.contains(&label.base())) {
                return None;
            }
            Some(ElementBeside {
                element: Element::from_symbol(symbol)?,
                primes: rest.len() - neighbour.len(),
                neighbour: label,
            })
        })
    }
}

impl fmt::Display for Locant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// Digits, then a superscript of digits or nothing, then a small letter or nothing.
fn is_numeric(base: &str) -> bool {
    let digits = base
        .strip_suffix(|last: char| last.is_ascii_lowercase())
        .unwrap_or(base);
    match digits.split_once('^') {
        Some((number, superscript)) => is_number(number) && is_number(superscript),
        None => is_number(digits),
    }
}

fn is_number(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|byte| byte.is_ascii_digit())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn locant(text: &str) -> Locant {
        Locant::from_normal(text)
    }

    #[test]
    fn primes_stand_at_the_end() {
        let label = locant("3a''");
        assert_eq!((label.base(), label.primes()), ("3a", 2));
        assert_eq!(label.with_primes(1), locant("3a'"));
        assert_eq!(label.with_primes(0), locant("3a"));
    }

    #[test]
    fn labels_have_kinds() {
        for text in ["N", "N'", "Se''", "R"] {
            assert!(locant(text).is_element(), "{text}");
        }
        for text in ["", "'", "2", "alpha", "N5", "OS", "Nal"] {
            assert!(!locant(text).is_element(), "{text}");
        }
        for text in ["2", "10a", "4a'", "1^4", "1^4b''"] {
            assert!(locant(text).is_numeric(), "{text}");
        }
        for text in ["", "a", "N", "alpha", "4aa", "1^", "^4", "1(6)"] {
            assert!(!locant(text).is_numeric(), "{text}");
        }
    }

    /// `FragmentTools.SortByLocants`.
    #[test]
    fn ring_places_are_sorted_by_primes_then_number_then_letter() {
        let sorted = ["2", "2a", "2b", "3", "10", "1'", "1a'", "1''"];
        let places: Vec<_> = sorted.map(|text| locant(text).ring_place()).into();
        assert!(places.iter().all(Option::is_some));
        assert!(places.is_sorted());
        for text in ["N", "alpha", "1^4", "2ab", "a", ""] {
            assert_eq!(locant(text).ring_place(), None, "{text}");
        }
    }

    #[test]
    fn a_bond_can_name_both_ends() {
        let ends = Some([locant("4a"), locant("10'")]);
        assert_eq!(locant("4a(10')").bond_ends(), ends);
        for text in ["4", "4(", "4(R)", "(4)5", "(4)"] {
            assert_eq!(locant(text).bond_ends(), None, "{text}");
        }
    }

    #[test]
    fn an_element_can_stand_beside_a_position() {
        let split = |text: &str| {
            locant(text).element_beside().map(|label| {
                let neighbour = label.neighbour.as_str().to_owned();
                (label.element.symbol(), label.primes, neighbour)
            })
        };
        assert_eq!(split("N5"), Some(("N", 0, "5".to_owned())));
        assert_eq!(split("N'5a'"), Some(("N", 1, "5a'".to_owned())));
        assert_eq!(split("Se1^4"), Some(("Se", 0, "1^4".to_owned())));
        assert_eq!(split("Nalpha"), Some(("N", 0, "alpha".to_owned())));
        assert_eq!(split("Neta"), Some(("N", 0, "eta".to_owned())));
        assert_eq!(split("Nbeta"), Some(("N", 0, "beta".to_owned())));
        for text in ["N", "N'", "5", "alpha", "OS", "é5", "N(5)"] {
            assert_eq!(split(text), None, "{text}");
        }
    }
}
