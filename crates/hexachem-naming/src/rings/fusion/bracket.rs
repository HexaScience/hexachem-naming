//! The text between two components: `[2,3-b]` or `[4',5':4,5]`.

use super::super::positions::{broken, inside_brackets};
use crate::locant::Locant;
use crate::reading::Refusal;

/// Where one component is fused.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Joint {
    /// To a parent component, whose sides have letters: `2,3-b`. The numbers or the letters can be
    /// left out.
    Sides {
        numbers: Vec<Locant>,
        /// The first side and how many there are; side `a` is 0.
        sides: Option<Sides>,
        /// The primes of the letters: 1 for the second of two parent components.
        primes: usize,
    },
    /// To another component: `4',5':4,5`.
    Atoms {
        own: Vec<Locant>,
        other: Vec<Locant>,
    },
}

/// Sides of a parent component in a row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Sides {
    pub(super) first: usize,
    pub(super) count: usize,
}

/// Splits a bracket for several components or several parents: at each `;`, or else at each `:`, or
/// else at each `,` between letters.
///
/// OPSIN splits `2,3-b` at its comma too, and then cannot read `bifuro[2,3-b]pyridine`.
pub(super) fn split(bracket: &str) -> Result<Vec<&str>, Refusal> {
    let text = inside_brackets(bracket)?;
    let has_letters_only = !text.contains(|sign: char| sign.is_ascii_digit());
    let sign = [';', ':', ',']
        .into_iter()
        .find(|sign| text.contains(*sign));
    let sign = sign.filter(|sign| *sign != ',' || has_letters_only);
    Ok(sign.map_or_else(|| vec![text], |sign| text.split(sign).collect()))
}

impl Joint {
    /// Reads a bracket, or a part of one. Capital letters count as small ones.
    pub(super) fn read(part: &str) -> Result<Self, Refusal> {
        let part = part.to_lowercase();
        if let Some((own, other)) = part.split_once(':') {
            return Ok(Self::Atoms {
                own: numbers(own)?,
                other: numbers(other)?,
            });
        }
        let (digits, letters) = match part.split_once('-') {
            Some((digits, letters)) => (digits, letters),
            None if part.contains(',') => (part.as_str(), ""),
            None => ("", part.as_str()),
        };
        let numbers = if digits.is_empty() {
            Vec::new()
        } else {
            numbers(digits)?
        };
        let base = letters.trim_end_matches('\'');
        let primes = letters.len() - base.len();
        // `b'c'` is the same as `bc'`.
        let mark = letters.get(base.len()..).unwrap_or_default();
        let plain = base.replace('\'', "");
        let sides_with_marks = letters.split_inclusive(mark);
        let is_marked_each = !mark.is_empty()
            && sides_with_marks.clone().count() == plain.len()
            && sides_with_marks
                .zip(plain.chars())
                .all(|(one, side)| one.strip_prefix(side) == Some(mark));
        let base = if is_marked_each { &plain } else { base };
        Ok(Self::Sides {
            numbers,
            sides: sides(base)?,
            primes,
        })
    }
}

/// At least two atoms, since rings are fused by bonds.
fn numbers(text: &str) -> Result<Vec<Locant>, Refusal> {
    let numbers: Vec<_> = text.split(',').map(Locant::from_normal).collect();
    let is_position = |number: &Locant| number.ring_place().is_some();
    if numbers.len() < 2 || !numbers.iter().all(is_position) {
        return Err(broken(format!("{text} is no bond of a ring")));
    }
    Ok(numbers)
}

/// `bcd` is three sides in a row. The letters of a side beyond `z` are not read.
fn sides(letters: &str) -> Result<Option<Sides>, Refusal> {
    let all: Vec<_> = letters.chars().collect();
    let Some(first) = all.first() else {
        return Ok(None);
    };
    let Some(place) = ('a'..='z').position(|letter| letter == *first) else {
        return Err(broken(format!("{letters} names no side of a ring")));
    };
    if !('a'..='z')
        .skip(place)
        .take(all.len())
        .eq(all.iter().copied())
    {
        return Err(broken(format!("the sides {letters} are not in a row")));
    }
    Ok(Some(Sides {
        first: place,
        count: all.len(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn locants(texts: &[&str]) -> Vec<Locant> {
        texts.iter().copied().map(Locant::from_normal).collect()
    }

    fn by_sides(numbers: &[&str], first: usize, count: usize, primes: usize) -> Joint {
        Joint::Sides {
            numbers: locants(numbers),
            sides: Some(Sides { first, count }),
            primes,
        }
    }

    #[test]
    fn brackets_name_sides_and_atoms() {
        assert_eq!(Joint::read("2,3-b"), Ok(by_sides(&["2", "3"], 1, 1, 0)));
        assert_eq!(Joint::read("4,5-B'"), Ok(by_sides(&["4", "5"], 1, 1, 1)));
        assert_eq!(
            Joint::read("1,2,3-de"),
            Ok(by_sides(&["1", "2", "3"], 3, 2, 0))
        );
        assert_eq!(Joint::read("e"), Ok(by_sides(&[], 4, 1, 0)));
        for text in ["4,5-bc'", "4,5-b'c'"] {
            assert_eq!(Joint::read(text), Ok(by_sides(&["4", "5"], 1, 2, 1)));
        }
        let numbers_only = Joint::Sides {
            numbers: locants(&["4", "5"]),
            sides: None,
            primes: 0,
        };
        assert_eq!(Joint::read("4,5"), Ok(numbers_only));
        let atoms = Joint::Atoms {
            own: locants(&["1'", "2'"]),
            other: locants(&["1", "2"]),
        };
        assert_eq!(Joint::read("1',2':1,2"), Ok(atoms));
    }

    #[test]
    fn a_bracket_for_several_components_has_parts() {
        assert_eq!(split("[1,2-b:4,5-b']"), Ok(vec!["1,2-b", "4,5-b'"]));
        assert_eq!(
            split("[1',2':3,4;1'',2'':5,6]").map(|parts| parts.len()),
            Ok(2)
        );
        assert_eq!(split("[b,e]"), Ok(vec!["b", "e"]));
        assert_eq!(split("[b]"), Ok(vec!["b"]));
        assert_eq!(split("[2,3-b]"), Ok(vec!["2,3-b"]));
    }

    #[test]
    fn other_texts_are_refused() {
        for text in ["2-b", "2,3-bd", "2,3-cb", "2,x-b", "1:2,3", "é", "2,3-yz{"] {
            assert!(Joint::read(text).is_err(), "{text}");
        }
    }
}
