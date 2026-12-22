//! Which of two elements comes first: the tables of `AtomProperties` in OPSIN.

use crate::molecule::Element;

/// The electronegativities of Pauling, in hundredths, so that they compare exactly.
const ELECTRONEGATIVITIES: [(&str, u16); 100] = [
    ("H", 220),
    ("Li", 98),
    ("Be", 157),
    ("B", 204),
    ("C", 255),
    ("N", 304),
    ("O", 344),
    ("F", 398),
    ("Na", 93),
    ("Mg", 131),
    ("Al", 161),
    ("Si", 190),
    ("P", 219),
    ("S", 258),
    ("Cl", 316),
    ("K", 82),
    ("Ca", 100),
    ("Sc", 136),
    ("Ti", 154),
    ("V", 163),
    ("Cr", 166),
    ("Mn", 155),
    ("Fe", 183),
    ("Co", 188),
    ("Ni", 191),
    ("Cu", 190),
    ("Zn", 165),
    ("Ga", 181),
    ("Ge", 201),
    ("As", 218),
    ("Se", 255),
    ("Br", 296),
    ("Kr", 300),
    ("Rb", 82),
    ("Sr", 95),
    ("Y", 122),
    ("Zr", 133),
    ("Nb", 160),
    ("Mo", 216),
    ("Tc", 190),
    ("Ru", 220),
    ("Rh", 228),
    ("Pd", 220),
    ("Ag", 193),
    ("Cd", 169),
    ("In", 178),
    ("Sn", 196),
    ("Sb", 205),
    ("Te", 210),
    ("I", 266),
    ("Xe", 260),
    ("Cs", 79),
    ("Ba", 89),
    ("La", 110),
    ("Ce", 112),
    ("Pr", 113),
    ("Nd", 114),
    ("Pm", 113),
    ("Sm", 117),
    ("Eu", 120),
    ("Gd", 120),
    ("Tb", 110),
    ("Dy", 122),
    ("Ho", 123),
    ("Er", 124),
    ("Tm", 125),
    ("Yb", 110),
    ("Lu", 127),
    ("Hf", 130),
    ("Ta", 150),
    ("W", 236),
    ("Re", 190),
    ("Os", 220),
    ("Ir", 220),
    ("Pt", 228),
    ("Au", 254),
    ("Hg", 200),
    ("Tl", 162),
    ("Pb", 233),
    ("Bi", 202),
    ("Po", 200),
    ("At", 220),
    ("Rn", 220),
    ("Fr", 70),
    ("Ra", 90),
    ("Ac", 110),
    ("Th", 130),
    ("Pa", 150),
    ("U", 138),
    ("Np", 136),
    ("Pu", 128),
    ("Am", 113),
    ("Cm", 128),
    ("Bk", 130),
    ("Cf", 130),
    ("Es", 130),
    ("Fm", 130),
    ("Md", 130),
    ("No", 130),
    ("Lr", 130),
];

/// The elements of ring names such as `oxazole`, the one that is named first at the start.
const RING_ORDER: [&str; 23] = [
    "F", "Cl", "Br", "I", "O", "S", "Se", "Te", "N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb",
    "B", "Al", "Ga", "In", "Tl", "Hg",
];

/// The electronegativity of an element, in hundredths. `getPaulingElectronegativity`
pub(crate) fn electronegativity(element: Element) -> Option<u16> {
    let mut rows = ELECTRONEGATIVITIES.iter();
    let row = rows.find(|(symbol, _)| *symbol == element.symbol())?;
    Some(row.1)
}

/// Whether two elements share electrons, and do not form a salt or a metal.
/// `FragmentTools.isCovalent`
pub(crate) fn is_covalent(one: Element, other: Element) -> bool {
    let both = electronegativity(one).zip(electronegativity(other));
    both.is_some_and(|(one, other)| {
        // Half of the sum is at least 1.6, and the difference less than 1.76 times this half
        // minus 3.03. In hundredths there is nothing to round.
        let sum = u32::from(one) + u32::from(other);
        sum >= 320 && 100 * u32::from(one.abs_diff(other)) + 30_300 < 88 * sum
    })
}

/// The place of an element in ring names: 0 for fluorine, which is named first, and more for each
/// one after it. `None` for carbon and the metals. `getHwpriority`, which counts the other way.
pub(crate) fn ring_priority(element: Element) -> Option<usize> {
    RING_ORDER
        .iter()
        .position(|symbol| *symbol == element.symbol())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_symbol_is_an_element() {
        let symbols = ELECTRONEGATIVITIES.iter().map(|(symbol, _)| symbol);
        for symbol in symbols.chain(&RING_ORDER) {
            assert!(Element::from_symbol(symbol).is_some(), "{symbol}");
        }
    }

    #[test]
    fn oxygen_comes_before_sulfur_and_nitrogen() {
        let [oxygen, sulfur, nitrogen] = [Element::OXYGEN, Element::SULFUR, Element::NITROGEN];
        assert!(ring_priority(oxygen) < ring_priority(sulfur));
        assert!(ring_priority(sulfur) < ring_priority(nitrogen));
        assert_eq!(ring_priority(Element::CARBON), None);
        assert_eq!(electronegativity(oxygen), Some(344));
        assert_eq!(electronegativity(Element::from_symbol("Og").unwrap()), None);
    }

    #[test]
    fn a_metal_and_a_halogen_form_a_salt() {
        let pairs = [
            ("C", "Cl", true),
            ("Ag", "O", true),
            ("Hg", "Cl", true),
            ("Na", "Cl", false),
            ("Al", "Cl", false),
            ("Na", "Mg", false),
            ("He", "Cl", false),
        ];
        for (one, other, expected) in pairs {
            let element = |symbol| Element::from_symbol(symbol).unwrap();
            let found = is_covalent(element(one), element(other));
            assert_eq!(found, expected, "{one} {other}");
        }
    }
}
