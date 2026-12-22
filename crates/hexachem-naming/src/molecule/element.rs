//! The chemical elements.

use std::fmt;

/// The symbols in the order of the atomic numbers, from hydrogen.
const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

/// A chemical element, from hydrogen to oganesson.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Element {
    number: u8,
    symbol: &'static str,
}

/// The elements that the rules of names speak about.
impl Element {
    /// Hydrogen, `H`.
    pub const HYDROGEN: Self = Self::fixed(1, "H");
    /// Boron, `B`.
    pub const BORON: Self = Self::fixed(5, "B");
    /// Carbon, `C`.
    pub const CARBON: Self = Self::fixed(6, "C");
    /// Nitrogen, `N`.
    pub const NITROGEN: Self = Self::fixed(7, "N");
    /// Oxygen, `O`.
    pub const OXYGEN: Self = Self::fixed(8, "O");
    /// Fluorine, `F`.
    pub const FLUORINE: Self = Self::fixed(9, "F");
    /// Aluminium, `Al`.
    pub const ALUMINIUM: Self = Self::fixed(13, "Al");
    /// Silicon, `Si`.
    pub const SILICON: Self = Self::fixed(14, "Si");
    /// Phosphorus, `P`.
    pub const PHOSPHORUS: Self = Self::fixed(15, "P");
    /// Sulfur, `S`.
    pub const SULFUR: Self = Self::fixed(16, "S");
    /// Chlorine, `Cl`.
    pub const CHLORINE: Self = Self::fixed(17, "Cl");
    /// Germanium, `Ge`.
    pub const GERMANIUM: Self = Self::fixed(32, "Ge");
    /// Arsenic, `As`.
    pub const ARSENIC: Self = Self::fixed(33, "As");
    /// Selenium, `Se`.
    pub const SELENIUM: Self = Self::fixed(34, "Se");
    /// Bromine, `Br`.
    pub const BROMINE: Self = Self::fixed(35, "Br");
    /// Tin, `Sn`.
    pub const TIN: Self = Self::fixed(50, "Sn");
    /// Tellurium, `Te`.
    pub const TELLURIUM: Self = Self::fixed(52, "Te");
    /// Iodine, `I`.
    pub const IODINE: Self = Self::fixed(53, "I");
    /// Lead, `Pb`.
    pub const LEAD: Self = Self::fixed(82, "Pb");

    /// A test compares each use with [`Element::from_symbol`].
    const fn fixed(number: u8, symbol: &'static str) -> Self {
        Self { number, symbol }
    }
}

impl Element {
    /// The element with this symbol, written with the usual capital letter.
    ///
    /// ```
    /// use hexachem_naming::Element;
    ///
    /// assert_eq!(Element::from_symbol("Cl").map(Element::number), Some(17));
    /// assert_eq!(Element::from_symbol("cl"), None);
    /// ```
    #[must_use]
    pub fn from_symbol(symbol: &str) -> Option<Self> {
        (1..)
            .zip(SYMBOLS)
            .find(|(_, known)| *known == symbol)
            .map(|(number, symbol)| Self { number, symbol })
    }

    /// The atomic number, 1 for hydrogen.
    #[must_use]
    pub const fn number(self) -> u8 {
        self.number
    }

    /// Whether it is fluorine or one of the elements below it.
    pub(crate) const fn is_halogen(self) -> bool {
        matches!(self.number, 9 | 17 | 35 | 53 | 85)
    }

    /// Whether it is a metal. The elements on the border from boron to tellurium are not.
    pub(crate) const fn is_metal(self) -> bool {
        !matches!(
            self.number,
            1 | 2 | 5..=10 | 14..=18 | 32..=36 | 52..=54 | 85 | 86 | 117 | 118
        )
    }

    /// The symbol, such as `Cl`.
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        self.symbol
    }
}

impl fmt::Display for Element {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_constant_is_the_element_of_its_symbol() {
        for element in [
            Element::HYDROGEN,
            Element::BORON,
            Element::CARBON,
            Element::NITROGEN,
            Element::OXYGEN,
            Element::FLUORINE,
            Element::ALUMINIUM,
            Element::SILICON,
            Element::PHOSPHORUS,
            Element::SULFUR,
            Element::CHLORINE,
            Element::GERMANIUM,
            Element::ARSENIC,
            Element::SELENIUM,
            Element::BROMINE,
            Element::TIN,
            Element::TELLURIUM,
            Element::IODINE,
            Element::LEAD,
        ] {
            assert_eq!(Element::from_symbol(element.symbol()), Some(element));
        }
    }
}
