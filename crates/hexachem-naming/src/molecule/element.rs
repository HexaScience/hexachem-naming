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
