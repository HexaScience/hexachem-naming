//! Molecules for tests, written as SMILES texts.
//!
//! The reader of SMILES comes in a later module, so tests here cannot use it. This one knows
//! plain atoms, atoms in brackets with a mass number and a charge, bonds, branches and rings with
//! one digit. Hydrogen in brackets is an atom of its own, as in the tests of OPSIN.

use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Hydrogens, WorkAtom};
use crate::fragment::fragments::FragmentKind;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};
use crate::options::Limits;

pub(crate) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

/// Adds one fragment and gives its atoms in the order of the text.
pub(crate) fn draw(shop: &mut Workshop, text: &str) -> Vec<AtomId> {
    let fragment = shop.add_fragment(FragmentKind::Other);
    let mut atoms = Vec::new();
    let mut last: Option<AtomId> = None;
    let mut branches = Vec::new();
    let mut rings: Vec<(char, AtomId, BondOrder)> = Vec::new();
    let mut order = BondOrder::Single;
    let mut letters = text.chars().peekable();
    while let Some(letter) = letters.next() {
        let atom = match letter {
            '(' => {
                branches.push(last);
                continue;
            }
            ')' => {
                last = branches.pop().unwrap();
                continue;
            }
            '.' => {
                last = None;
                continue;
            }
            '=' => {
                order = BondOrder::Double;
                continue;
            }
            '#' => {
                order = BondOrder::Triple;
                continue;
            }
            '0'..='9' => {
                let here = last.unwrap();
                if let Some(open) = rings.iter().position(|(digit, ..)| *digit == letter) {
                    let (_, start, first) = rings.remove(open);
                    let order = if first == BondOrder::Single {
                        order
                    } else {
                        first
                    };
                    shop.add_bond(start, here, order).unwrap();
                } else {
                    rings.push((letter, here, order));
                }
                order = BondOrder::Single;
                continue;
            }
            '[' => {
                let inside: String = letters.by_ref().take_while(|next| *next != ']').collect();
                bracket(&inside)
            }
            _ => {
                let mut symbol = String::from(letter);
                if let Some(next) = letters.next_if(|next| "lr".contains(*next)) {
                    symbol.push(next);
                }
                WorkAtom::new(Element::from_symbol(&symbol).unwrap())
            }
        };
        let new = shop.add_atom(fragment, atom, &mut budget()).unwrap();
        atoms.push(new);
        if let Some(last) = last {
            shop.add_bond(last, new, order).unwrap();
        }
        order = BondOrder::Single;
        last = Some(new);
    }
    assert!(rings.is_empty() && branches.is_empty(), "{text}");
    atoms
}

/// `2H`, `N+` or `O-`.
fn bracket(text: &str) -> WorkAtom {
    let rest = text.trim_start_matches(|letter: char| letter.is_ascii_digit());
    let symbol = rest.trim_end_matches(['+', '-']);
    let mut atom = WorkAtom::new(Element::from_symbol(symbol).unwrap());
    atom.isotope = text.strip_suffix(rest).unwrap().parse().ok();
    atom.hydrogens = Hydrogens::AsWritten;
    atom.charge = match rest.strip_prefix(symbol).unwrap() {
        "+" => 1,
        "-" => -1,
        _ => 0,
    };
    atom
}
