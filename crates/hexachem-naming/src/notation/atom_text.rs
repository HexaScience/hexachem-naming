//! Reads one atom of a text.

use super::symbols::{Cursor, Problem, TOO_LARGE, small};
use crate::fragment::atoms::{Conjugation, WorkElement};
use crate::molecule::{Element, Turn};

/// The elements that need no brackets.
const BARE: [&str; 10] = ["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];

/// The elements that can be conjugated, which a small letter says. The last five need brackets.
const CONJUGATED: [(&str, &str); 10] = [
    ("c", "C"),
    ("n", "N"),
    ("o", "O"),
    ("p", "P"),
    ("s", "S"),
    ("si", "Si"),
    ("as", "As"),
    ("se", "Se"),
    ("sb", "Sb"),
    ("te", "Te"),
];

/// An atom as it is written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct AtomText {
    pub(super) element: WorkElement,
    pub(super) conjugation: Conjugation,
    pub(super) isotope: Option<u16>,
    pub(super) charge: i8,
    /// The turn of the neighbours: `@` is anticlockwise and `@@` clockwise.
    pub(super) turn: Option<Turn>,
    pub(super) hydrogens: WrittenHydrogens,
    /// The valence behind `|`.
    pub(super) valence: Option<u8>,
}

/// What a text says about the hydrogens of an atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum WrittenHydrogens {
    /// As many as the usual valence asks for: an atom without brackets, or `H?`.
    Usual,
    /// This many. An atom in brackets without `H` has none.
    Count(u8),
}

impl AtomText {
    const fn new(element: WorkElement, conjugation: Conjugation) -> Self {
        Self {
            element,
            conjugation,
            isotope: None,
            charge: 0,
            turn: None,
            hydrogens: WrittenHydrogens::Usual,
            valence: None,
        }
    }

    /// Reads an atom without brackets that starts with this letter.
    pub(super) fn bare(first: char, cursor: &mut Cursor<'_>) -> Result<Self, Problem> {
        if first.is_ascii_uppercase() {
            // `Cl` and not carbon before something else.
            let mut long = *cursor;
            let second = long.next_if(|next| next.is_ascii_lowercase());
            let symbol: String = [first].into_iter().chain(second).collect();
            if second.is_some() && BARE.contains(&symbol.as_str()) {
                *cursor = long;
                return Self::from_symbol(&symbol);
            }
        }
        let symbol = first.to_string();
        let known = first == '*'
            || BARE.contains(&symbol.as_str())
            || CONJUGATED.iter().any(|(small, _)| *small == symbol);
        if !known {
            return Err(Problem::Wrong("a letter needs brackets or is no element"));
        }
        Self::from_symbol(&symbol)
    }

    /// Reads what stands between `[` and `]`.
    pub(super) fn in_brackets(inside: &str) -> Result<Self, Problem> {
        let mut cursor = Cursor::new(inside);
        let isotope = cursor.digits();
        let first = cursor
            .next_char()
            .ok_or(Problem::Wrong("no element in the brackets"))?;
        let second = first
            .is_ascii_alphabetic()
            .then(|| cursor.next_if(|next| next.is_ascii_lowercase()))
            .flatten();
        let symbol: String = [first].into_iter().chain(second).collect();
        let mut atom = Self::from_symbol(&symbol)?;
        if !isotope.is_empty() {
            atom.isotope = Some(number(isotope)?);
        }
        atom.read_details(cursor)?;
        Ok(atom)
    }

    fn from_symbol(symbol: &str) -> Result<Self, Problem> {
        if symbol == "*" {
            return Ok(Self::new(WorkElement::Any, Conjugation::None));
        }
        let pair = CONJUGATED.iter().find(|(small, _)| *small == symbol);
        let (symbol, conjugation) = match pair {
            Some((_, symbol)) => (*symbol, Conjugation::Pending),
            None => (symbol, Conjugation::None),
        };
        let element = Element::from_symbol(symbol).ok_or(Problem::Wrong("an unknown element"))?;
        Ok(Self::new(element.into(), conjugation))
    }

    /// Reads what follows the element. Each detail may be there once. The turn stands before the
    /// hydrogens, because its place among the neighbours depends on them.
    fn read_details(&mut self, mut cursor: Cursor<'_>) -> Result<(), Problem> {
        let mut hydrogens = None;
        let mut charge = None;
        while let Some(sign) = cursor.next_char() {
            match sign {
                '@' if self.turn.is_none() && hydrogens.is_none() => {
                    self.turn = Some(if cursor.eat('@') {
                        Turn::Clockwise
                    } else {
                        Turn::Anticlockwise
                    });
                }
                'H' if hydrogens.is_none() => {
                    hydrogens = Some(if cursor.eat('?') {
                        WrittenHydrogens::Usual
                    } else {
                        WrittenHydrogens::Count(number_or_one(cursor.digits())?)
                    });
                }
                '+' | '-' if charge.is_none() => {
                    let mut size: i8 = number_or_one(cursor.digits())?;
                    while cursor.eat(sign) {
                        size = size.checked_add(1).ok_or(TOO_LARGE)?;
                    }
                    charge = Some(if sign == '+' { size } else { -size });
                }
                '|' if self.valence.is_none() => {
                    self.valence = Some(number(cursor.digits())?);
                }
                _ => return Err(Problem::Wrong("an unexpected letter in brackets")),
            }
        }
        self.hydrogens = hydrogens.unwrap_or(WrittenHydrogens::Count(0));
        self.charge = charge.unwrap_or(0);
        Ok(())
    }

    /// Whether the atom has a hydrogen where the others have the end of a double bond, as `[nH]`.
    pub(super) fn has_indicated_hydrogen(&self) -> bool {
        let least = if self.element == Element::CARBON || self.element == Element::SILICON {
            2
        } else {
            1
        };
        self.conjugation == Conjugation::Pending
            && matches!(self.hydrogens, WrittenHydrogens::Count(count) if count >= least)
    }
}

fn number<T: TryFrom<u32>>(digits: &str) -> Result<T, Problem> {
    let number: u32 = digits
        .parse()
        .ok()
        .ok_or(Problem::Wrong("a number is missing or too large"))?;
    small(number)
}

fn number_or_one<T: TryFrom<u32>>(digits: &str) -> Result<T, Problem> {
    if digits.is_empty() {
        small(1)
    } else {
        number(digits)
    }
}
