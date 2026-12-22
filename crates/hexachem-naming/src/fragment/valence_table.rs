//! The valences that OPSIN expects of each element: the tables of `ValencyChecker`.

use crate::molecule::Element;

/// The stable valences for one charge.
type Charged = (i8, &'static [u8]);

/// The stable valences of the main group elements, the lowest first. The transition metals are not
/// here, and nothing is refused about them.
const STABLE: &[(&str, &[Charged])] = &[
    ("H", &[(0, &[1]), (1, &[0])]),
    ("He", &[(0, &[0])]),
    ("Li", &[(0, &[1]), (1, &[0])]),
    ("Be", &[(0, &[2]), (1, &[1]), (2, &[0])]),
    (
        "B",
        &[(0, &[3]), (2, &[1]), (1, &[2]), (-1, &[4]), (-2, &[3])],
    ),
    (
        "C",
        &[(0, &[4]), (2, &[2]), (1, &[3]), (-1, &[3]), (-2, &[2])],
    ),
    (
        "N",
        &[(0, &[3]), (2, &[3]), (1, &[4]), (-1, &[2]), (-2, &[1])],
    ),
    (
        "O",
        &[(0, &[2]), (2, &[4]), (1, &[3, 5]), (-1, &[1]), (-2, &[0])],
    ),
    ("F", &[(0, &[1]), (2, &[3, 5]), (1, &[2]), (-1, &[0])]),
    ("Ne", &[(0, &[0])]),
    ("Na", &[(0, &[1]), (1, &[0]), (-1, &[0])]),
    ("Mg", &[(0, &[2]), (2, &[0])]),
    (
        "Al",
        &[
            (0, &[3]),
            (3, &[0]),
            (2, &[1]),
            (1, &[2]),
            (-1, &[4]),
            (-2, &[3, 5]),
        ],
    ),
    (
        "Si",
        &[(0, &[4]), (2, &[2]), (1, &[3]), (-1, &[3, 5]), (-2, &[2])],
    ),
    (
        "P",
        &[
            (0, &[3, 5]),
            (2, &[3]),
            (1, &[4]),
            (-1, &[2, 4, 6]),
            (-2, &[1, 3, 5, 7]),
        ],
    ),
    (
        "S",
        &[
            (0, &[2, 4, 6]),
            (2, &[4]),
            (1, &[3, 5]),
            (-1, &[1, 3, 5, 7]),
            (-2, &[0]),
        ],
    ),
    (
        "Cl",
        &[
            (0, &[1, 3, 5, 7]),
            (2, &[3, 5]),
            (1, &[2, 4, 6]),
            (-1, &[0, 2]),
        ],
    ),
    ("Ar", &[(0, &[0])]),
    ("K", &[(0, &[1]), (1, &[0]), (-1, &[0])]),
    ("Ca", &[(0, &[2]), (2, &[0]), (1, &[1])]),
    (
        "Ga",
        &[
            (0, &[3]),
            (3, &[0]),
            (2, &[1]),
            (1, &[0]),
            (-1, &[4]),
            (-2, &[3, 5]),
        ],
    ),
    (
        "Ge",
        &[
            (0, &[4]),
            (4, &[0]),
            (1, &[3]),
            (-1, &[3, 5]),
            (-2, &[2, 4, 6]),
        ],
    ),
    (
        "As",
        &[
            (0, &[3, 5]),
            (2, &[3]),
            (1, &[4]),
            (-1, &[2, 4, 6]),
            (-2, &[1, 3, 5, 7]),
            (-3, &[0]),
        ],
    ),
    (
        "Se",
        &[
            (0, &[2, 4, 6]),
            (2, &[4]),
            (1, &[3, 5]),
            (-1, &[1, 3, 5, 7]),
            (-2, &[0]),
        ],
    ),
    (
        "Br",
        &[
            (0, &[1, 3, 5, 7]),
            (2, &[3, 5]),
            (1, &[2, 4, 6]),
            (-1, &[0, 2]),
        ],
    ),
    ("Kr", &[(0, &[0, 2])]),
    ("Rb", &[(0, &[1]), (1, &[0]), (-1, &[0])]),
    ("Sr", &[(0, &[2]), (2, &[0]), (1, &[1])]),
    (
        "In",
        &[
            (0, &[3]),
            (3, &[0]),
            (2, &[1]),
            (1, &[0]),
            (-1, &[2, 4]),
            (-2, &[3, 5]),
        ],
    ),
    (
        "Sn",
        &[
            (0, &[2, 4]),
            (4, &[0]),
            (2, &[0]),
            (1, &[3]),
            (-1, &[3, 5]),
            (-2, &[2, 4, 6]),
        ],
    ),
    (
        "Sb",
        &[
            (0, &[3, 5]),
            (3, &[0]),
            (2, &[3]),
            (1, &[2, 4]),
            (-1, &[2, 4, 6]),
            (-2, &[1, 3, 5, 7]),
        ],
    ),
    (
        "Te",
        &[
            (0, &[2, 4, 6]),
            (2, &[2, 4]),
            (1, &[3, 5]),
            (-1, &[1, 3, 5, 7]),
            (-2, &[0]),
        ],
    ),
    (
        "I",
        &[
            (0, &[1, 3, 5, 7]),
            (2, &[3, 5]),
            (1, &[2, 4, 6]),
            (-1, &[0, 2]),
        ],
    ),
    ("Xe", &[(0, &[0, 2, 4, 6, 8])]),
    ("Cs", &[(0, &[1]), (1, &[0]), (-1, &[0])]),
    ("Ba", &[(0, &[2]), (2, &[0]), (1, &[1])]),
    ("Tl", &[(0, &[1, 3])]),
    (
        "Pb",
        &[
            (0, &[2, 4]),
            (2, &[0]),
            (1, &[3]),
            (-1, &[3, 5]),
            (-2, &[2, 4, 6]),
        ],
    ),
    (
        "Bi",
        &[
            (0, &[3, 5]),
            (3, &[0]),
            (2, &[3]),
            (1, &[2, 4]),
            (-1, &[2, 4, 6]),
            (-2, &[1, 3, 5, 7]),
        ],
    ),
    ("Po", &[(0, &[2, 4, 6])]),
    (
        "At",
        &[
            (0, &[1, 3, 5, 7]),
            (2, &[3, 5]),
            (1, &[2, 4, 6]),
            (-1, &[0, 2]),
        ],
    ),
    ("Rn", &[(0, &[0, 2, 4, 6, 8])]),
    ("Fr", &[(0, &[1]), (1, &[0])]),
    ("Ra", &[(0, &[2]), (2, &[0]), (1, &[1])]),
];

/// The valence that an element without charge takes when a name says nothing about it.
/// `getDefaultValency`
pub(crate) fn usual_valence(element: Element) -> Option<u8> {
    match element.symbol() {
        "F" | "Cl" | "Br" | "I" | "At" => Some(1),
        "O" | "S" | "Se" | "Te" | "Po" => Some(2),
        "B" | "Al" | "In" | "Ga" | "Tl" | "N" | "P" | "As" | "Sb" | "Bi" => Some(3),
        "C" | "Si" | "Ge" | "Sn" | "Pb" => Some(4),
        _ => None,
    }
}

/// The valence of an element in the names of rings, such as `oxazole`. `getHWValency`
pub(crate) fn ring_valence(element: Element) -> Option<u8> {
    match element.symbol() {
        "F" | "Cl" | "Br" | "I" => Some(1),
        "O" | "S" | "Se" | "Te" | "Hg" => Some(2),
        "N" | "P" | "As" | "Sb" | "Bi" | "B" | "Al" | "Ga" | "In" | "Tl" => Some(3),
        "Si" | "Ge" | "Sn" | "Pb" | "C" => Some(4),
        _ => None,
    }
}

/// The stable valences of an element with a charge, the lowest first. `getPossibleValencies`
pub(crate) fn stable_valences(element: Element, charge: i8) -> Option<&'static [u8]> {
    let (_, charges) = STABLE
        .iter()
        .find(|(symbol, _)| *symbol == element.symbol())?;
    let (_, valences) = charges.iter().find(|(known, _)| *known == charge)?;
    Some(valences)
}

/// The highest stable valence of an element with a charge. `getMaximumValency`
pub(crate) fn highest_valence(element: Element, charge: i8) -> Option<u8> {
    stable_valences(element, charge)?.last().copied()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn element(symbol: &str) -> Element {
        Element::from_symbol(symbol).unwrap()
    }

    #[test]
    fn every_row_is_usable() {
        for (symbol, charges) in STABLE {
            assert!(Element::from_symbol(symbol).is_some(), "{symbol}");
            for (charge, valences) in *charges {
                assert!(!valences.is_empty(), "{symbol} {charge}");
                assert!(valences.is_sorted(), "{symbol} {charge}");
            }
        }
        assert_eq!(STABLE.len(), 44);
    }

    #[test]
    fn valences_depend_on_the_charge() {
        let nitrogen = element("N");
        assert_eq!(usual_valence(nitrogen), Some(3));
        assert_eq!(highest_valence(nitrogen, 0), Some(3));
        assert_eq!(highest_valence(nitrogen, 1), Some(4));
        assert_eq!(highest_valence(nitrogen, -1), Some(2));
        assert_eq!(highest_valence(nitrogen, 3), None);
        assert_eq!(stable_valences(element("S"), 0), Some([2, 4, 6].as_slice()));
    }

    #[test]
    fn a_ring_can_have_mercury_and_no_polonium() {
        let [mercury, polonium] = ["Hg", "Po"].map(element);
        assert_eq!(
            (usual_valence(mercury), ring_valence(mercury)),
            (None, Some(2))
        );
        assert_eq!(
            (usual_valence(polonium), ring_valence(polonium)),
            (Some(2), None)
        );
        assert_eq!(highest_valence(element("Fe"), 0), None);
    }
}
