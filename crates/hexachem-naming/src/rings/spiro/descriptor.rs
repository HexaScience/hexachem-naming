//! `spiro[4.5]decane` and `dispiro[5.1.7^8.2^6]heptadecane`.

use super::super::chains::loose_atoms;
use super::super::positions::{broken, inside_brackets, number};
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;

/// One number of the descriptor: the atoms up to the next spiro atom, and the number of that atom
/// when it was passed before.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Stretch {
    length: usize,
    back_to: Option<usize>,
}

/// `ComponentGenerator.getSpiroBridges`
fn read(text: &str) -> Result<Vec<Stretch>, Refusal> {
    let pieces = inside_brackets(text)?.split(['.', ',']);
    let stretch = |piece: &str| {
        let end = piece.find(|sign: char| !sign.is_ascii_digit());
        let (length, rest) = piece
            .split_at_checked(end.unwrap_or(piece.len()))
            .unwrap_or((piece, ""));
        if !rest.is_empty() {
            let back: String = rest.chars().filter(char::is_ascii_digit).collect();
            return Ok(Stretch {
                length: number(length)?,
                back_to: Some(number(&back)?),
            });
        }
        // `04` can only be a bond back to the atom 4.
        let back = length.strip_prefix('0').filter(|back| !back.is_empty());
        Ok(match back {
            Some(back) => Stretch {
                length: 0,
                back_to: Some(number(back)?),
            },
            None => Stretch {
                length: number(length)?,
                back_to: None,
            },
        })
    };
    pieces.map(stretch).collect()
}

/// Reads `24` as `2^4` from the third number on, when no superscript is written as one.
fn with_superscripts(stretches: &[Stretch]) -> Result<Vec<Stretch>, Refusal> {
    let split = |(place, stretch): (usize, &Stretch)| {
        let text = stretch.length.to_string();
        let parts = text.split_at_checked(1);
        let Some((length, back)) = parts.filter(|_| place > 1 && stretch.length >= 11) else {
            return Ok(*stretch);
        };
        let back = number(back)?;
        if back == 0 {
            return Ok(*stretch);
        }
        Ok(Stretch {
            length: number(length)?,
            back_to: Some(back),
        })
    };
    stretches.iter().enumerate().map(split).collect()
}

fn atoms(stretches: &[Stretch], spiro_atoms: usize) -> usize {
    let lengths = stretches.iter().map(|stretch| stretch.length);
    lengths.sum::<usize>() + spiro_atoms
}

/// Turns a chain into the ring system of a descriptor such as `spiro[4.5]`. The numbers of the
/// atoms stay: 1 is beside a spiro atom in a ring at the end.
///
/// `spiro_atoms` is the number in front, 2 for `dispiro`.
/// `ComponentGenerator.processSpiroSystem`
///
/// The numbers of the descriptor are a walk through the system. After a spiro atom that was passed
/// before, OPSIN goes on from the last one that it opened; this is always the same atom in a
/// correct name.
pub(crate) fn build_spiro(
    shop: &mut Workshop,
    chain: FragmentId,
    spiro_atoms: usize,
    descriptor: &str,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut stretches = read(descriptor)?;
    let size = shop.fragment(chain).atoms().len();
    let mut signs = inside_brackets(descriptor)?.chars();
    let is_written = signs.any(|sign| !matches!(sign, '0'..='9' | '.' | ','));
    if atoms(&stretches, spiro_atoms) > size && stretches.len() > 2 && !is_written {
        stretches = with_superscripts(&stretches)?;
    }
    let expected = atoms(&stretches, spiro_atoms);
    if expected != size {
        let reason = format!("{descriptor} has {expected} atoms and the chain {size}");
        return Err(broken(reason));
    }
    let atoms = loose_atoms(shop, chain, budget)?;
    let mut walk = Walk {
        shop,
        atoms,
        used: 0,
        at: None,
        spiro: Vec::new(),
        most: spiro_atoms,
    };
    let mut stretches = stretches.into_iter();
    let first = stretches.next().filter(|first| first.back_to.is_none());
    let first = first.ok_or_else(|| broken("a spiro system begins with a ring"))?;
    walk.first_ring(first.length)?;
    for stretch in stretches {
        walk.follow(stretch)?;
    }
    if walk.spiro.len() != spiro_atoms || walk.spiro.iter().any(|spiro| !spiro.is_closed) {
        return Err(broken(format!("{descriptor} leaves a ring open")));
    }
    Ok(())
}

/// A spiro atom that the walk has passed.
struct Spiro {
    atom: AtomId,
    number: usize,
    /// Whether a second ring came back to it.
    is_closed: bool,
}

struct Walk<'shop> {
    shop: &'shop mut Workshop,
    atoms: Vec<AtomId>,
    used: usize,
    at: Option<AtomId>,
    spiro: Vec<Spiro>,
    /// The number of spiro atoms in the end.
    most: usize,
}

impl Walk<'_> {
    /// Takes the atom with the next number and joins it to the one before.
    fn step(&mut self) -> Result<AtomId, Refusal> {
        let atom = self.atoms.get(self.used).copied();
        let atom = atom.ok_or_else(|| broken("the chain is too short for its rings"))?;
        self.used += 1;
        if let Some(before) = self.at {
            self.shop.add_bond(before, atom, BondOrder::Single)?;
        }
        self.at = Some(atom);
        Ok(atom)
    }

    fn new_spiro_atom(&mut self) -> Result<AtomId, Refusal> {
        let atom = self.step()?;
        self.spiro.push(Spiro {
            atom,
            number: self.used,
            is_closed: false,
        });
        Ok(atom)
    }

    fn first_ring(&mut self, length: usize) -> Result<(), Refusal> {
        let first = self.step()?;
        for _ in 1..length {
            self.step()?;
        }
        let spiro = self.new_spiro_atom()?;
        self.shop.add_bond(spiro, first, BondOrder::Single)?;
        Ok(())
    }

    fn follow(&mut self, stretch: Stretch) -> Result<(), Refusal> {
        for _ in 0..stretch.length {
            self.step()?;
        }
        let passed = &mut self.spiro;
        let spiro = match stretch.back_to {
            Some(number) => {
                let spiro = passed.iter_mut().find(|spiro| spiro.number == number);
                spiro.ok_or_else(|| broken(format!("{number} is no spiro atom")))?
            }
            None if passed.len() < self.most => {
                self.new_spiro_atom()?;
                return Ok(());
            }
            None => {
                let open = passed.iter_mut().rev().find(|spiro| !spiro.is_closed);
                open.ok_or_else(|| broken("a spiro system has a ring too many"))?
            }
        };
        spiro.is_closed = true;
        let target = spiro.atom;
        if let Some(from) = self.at.replace(target) {
            self.shop.add_bond(from, target, BondOrder::Single)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::samples::{assert_skeleton, bonds, budget, chain};
    use super::*;

    fn build(size: usize, spiro: usize, text: &str) -> Result<(Workshop, FragmentId), Refusal> {
        let mut shop = Workshop::default();
        let id = chain(&mut shop, size);
        build_spiro(&mut shop, id, spiro, text, &mut budget())?;
        Ok((shop, id))
    }

    /// Names and InChI of `spiro.txt` of OPSIN.
    #[test]
    fn spiro_systems_of_opsin() {
        let trispiro = "InChI=1S/C11H16/c1-2-9(1)7-10(3-4-10)11(8-9)5-6-11/h1-8H2";
        let dispiro = "InChI=1S/C17H30/c1-2-5-9-16(10-6-3-1)13-14-17(15-16)11-7-4-8-12-17/h1-15H2";
        let cases = [
            (
                8,
                1,
                "spiro[3.4]",
                "InChI=1S/C8H14/c1-2-5-8(4-1)6-3-7-8/h1-7H2",
            ),
            (
                7,
                1,
                "spiro[3.3]",
                "InChI=1S/C7H12/c1-3-7(4-1)5-2-6-7/h1-6H2",
            ),
            (
                10,
                1,
                "spiro[4.5]",
                "InChI=1S/C10H18/c1-2-6-10(7-3-1)8-4-5-9-10/h1-9H2",
            ),
            (
                10,
                1,
                "spiro-[4,5]-",
                "InChI=1S/C10H18/c1-2-6-10(7-3-1)8-4-5-9-10/h1-9H2",
            ),
            (11, 3, "spiro[2.0.2^(4).1.2^(8).1^(3)]", trispiro),
            (11, 3, "spiro[2.0.24.1.28.13]", trispiro),
            (17, 2, "spiro[5.1.7.2]", dispiro),
            (17, 2, "spiro[5.1.7^8.2^6]", dispiro),
            (
                15,
                5,
                "spiro[2.0.24.0.27.0.210.0.213.03]",
                "InChI=1S/C15H20/c1-2-11(1)12(3-4-12)14(7-8-14)15(9-10-15)13(11)5-6-13/h1-10H2",
            ),
        ];
        for (size, spiro, text, inchi) in cases {
            let (shop, id) = build(size, spiro, text).unwrap();
            assert_skeleton(&shop, id, inchi);
        }
    }

    /// P-24.2.1: the numbers start beside the spiro atom, in the smaller ring.
    #[test]
    fn the_smaller_ring_comes_first() {
        let (shop, id) = build(10, 1, "spiro[4.5]").unwrap();
        let expected = [
            "1-2", "1-5", "2-3", "3-4", "4-5", "5-10", "5-6", "6-7", "7-8", "8-9", "9-10",
        ];
        assert_eq!(bonds(&shop, id), expected);
    }

    #[test]
    fn a_descriptor_has_to_fit_the_chain() {
        for (size, spiro, text) in [
            (9, 1, "[4.5]"),
            (10, 2, "[4.4]"),
            (12, 2, "[3.3.4]"),
            (11, 1, "[3.3.4]"),
            (12, 2, "[3.1^9.3.3]"),
            (8, 1, "[7]"),
            (8, 1, "[1^3.6]"),
        ] {
            assert!(build(size, spiro, text).is_err(), "{size} {spiro} {text}");
        }
    }
}
