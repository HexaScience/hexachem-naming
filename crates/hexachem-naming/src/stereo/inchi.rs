//! Compares a molecule with an InChI text of the corpus.
//!
//! The InChI library is written in C and only the tool `naming-corpus` may use it, so this reads
//! what a test here needs: the atoms, the bonds without their order, the hydrogens and the
//! configurations of one compound without a charge.

use std::collections::{BTreeMap, BTreeSet};

use crate::fragment::turns::opposite;
use crate::molecule::{Element, Molecule, Neighbour, Side, StereoGroup, Turn};

const FILES: [&str; 5] = [
    include_str!("../../../naming-corpus/fixtures/names/stereochemistry.txt"),
    include_str!("../../../naming-corpus/fixtures/names/aminoAcids.txt"),
    include_str!("../../../naming-corpus/fixtures/names/isotopes.txt"),
    include_str!("../../../naming-corpus/fixtures/names/implicitBracketting.txt"),
    include_str!("../../../naming-corpus/fixtures/names/fragranceNames.txt"),
];

/// A structure with the numbers of its InChI text, from 1.
#[derive(Debug, Default)]
pub(super) struct Published {
    elements: Vec<Element>,
    hydrogens: BTreeMap<usize, u8>,
    /// The atoms that share movable hydrogens.
    mobile: BTreeSet<usize>,
    bonds: BTreeSet<[usize; 2]>,
    /// The turn of the neighbours in the order of their numbers, with a hydrogen first.
    centres: BTreeMap<usize, Turn>,
    /// Where the neighbours with the highest numbers stand.
    double_bonds: BTreeMap<[usize; 2], Side>,
}

fn sorted([one, other]: [usize; 2]) -> [usize; 2] {
    [one.min(other), one.max(other)]
}

/// The number at the start of a text, and the rest.
fn number(text: &str) -> (usize, &str) {
    let rest = text.trim_start_matches(|letter: char| letter.is_ascii_digit());
    (text.strip_suffix(rest).unwrap().parse().unwrap(), rest)
}

impl Published {
    /// The structure that the corpus has for a name.
    pub(super) fn of(name: &str) -> Self {
        let mut lines = FILES.iter().flat_map(|file| file.lines());
        let line = lines.find_map(|line| line.strip_prefix(name)?.strip_prefix('\t'));
        Self::read(line.unwrap_or_else(|| panic!("{name} is not in the corpus")))
    }

    fn read(text: &str) -> Self {
        assert!(!text.contains([';', '*']), "one compound: {text}");
        let mut layers = text.trim_end().split('/').skip(1);
        let mut found = Self::default();
        found.read_formula(layers.next().unwrap());
        let mut is_mirrored = false;
        for layer in layers {
            let (kind, rest) = layer.split_at(1);
            match kind {
                "c" => found.read_bonds(rest),
                "h" => found.read_hydrogens(rest),
                "b" => found.read_double_bonds(rest),
                "t" => found.read_centres(rest),
                "m" => is_mirrored = rest == "1",
                "s" | "i" => {}
                _ => panic!("the layer {layer}"),
            }
        }
        if is_mirrored {
            for turn in found.centres.values_mut() {
                *turn = opposite(*turn);
            }
        }
        found
    }

    fn read_formula(&mut self, text: &str) {
        let mut rest = text;
        while !rest.is_empty() {
            let is_next = |(place, letter): &(usize, char)| *place > 0 && !letter.is_lowercase();
            let next = rest.char_indices().find(is_next);
            let end = next.map_or(rest.len(), |(place, _)| place);
            let (symbol, behind) = rest.split_at(end);
            let (count, behind) = if behind.starts_with(|letter: char| letter.is_ascii_digit()) {
                number(behind)
            } else {
                (1, behind)
            };
            rest = behind;
            if symbol != "H" {
                let element = Element::from_symbol(symbol).unwrap();
                self.elements.extend(std::iter::repeat_n(element, count));
            }
        }
    }

    fn read_bonds(&mut self, text: &str) {
        let mut rest = text;
        let mut last = None;
        let mut branches = Vec::new();
        while let Some(sign) = rest.chars().next() {
            if sign.is_ascii_digit() {
                let (atom, behind) = number(rest);
                if let Some(last) = last {
                    self.bonds.insert(sorted([last, atom]));
                }
                last = Some(atom);
                rest = behind;
                continue;
            }
            match sign {
                '(' => branches.push(last),
                ',' => last = *branches.last().unwrap(),
                ')' => last = branches.pop().unwrap(),
                _ => assert_eq!(sign, '-'),
            }
            rest = rest.strip_prefix(sign).unwrap();
        }
    }

    /// `1-5,7H,9H2,(H,10,11)`
    fn read_hydrogens(&mut self, text: &str) {
        let (fixed, mobile) = text.split_once('(').unwrap_or((text, ""));
        let mut waiting = Vec::new();
        for item in fixed.split(',').filter(|item| !item.is_empty()) {
            let (first, rest) = number(item);
            let (last, rest) = rest.strip_prefix('-').map_or((first, rest), number);
            waiting.extend(first..=last);
            if let Some(count) = rest.strip_prefix('H') {
                let count = if count.is_empty() {
                    1
                } else {
                    count.parse().unwrap()
                };
                self.hydrogens.extend(
                    std::mem::take(&mut waiting)
                        .into_iter()
                        .map(|atom| (atom, count)),
                );
            }
        }
        let items = mobile.split([',', '(', ')']);
        self.mobile
            .extend(items.filter_map(|item| item.parse::<usize>().ok()));
    }

    fn read_centres(&mut self, text: &str) {
        for item in text.split(',') {
            let (atom, sign) = number(item);
            match sign {
                "+" => self.centres.insert(atom, Turn::Clockwise),
                "-" => self.centres.insert(atom, Turn::Anticlockwise),
                _ => None,
            };
        }
    }

    fn read_double_bonds(&mut self, text: &str) {
        for item in text.split(',') {
            let (from, rest) = number(item);
            let (to, sign) = number(rest.strip_prefix('-').unwrap());
            let side = match sign {
                "+" => Side::Opposite,
                "-" => Side::Same,
                _ => continue,
            };
            self.double_bonds.insert(sorted([from, to]), side);
        }
    }

    /// Whether a molecule is this structure, with exactly these configurations.
    pub(super) fn is(&self, molecule: &Molecule) -> bool {
        let seen = Seen::new(molecule);
        seen.heavy.len() == self.elements.len()
            && seen.bonds.len() == self.bonds.len()
            && self.extend(&seen, &self.order(), &mut Vec::new())
    }

    /// The numbers from neighbour to neighbour, so that a wrong way ends soon.
    fn order(&self) -> Vec<usize> {
        let mut order = vec![1];
        let mut next = 0;
        while let Some(atom) = order.get(next).copied() {
            next += 1;
            let bonds = self.bonds.iter().filter(|bond| bond.contains(&atom));
            for other in bonds.flatten() {
                if !order.contains(other) {
                    order.push(*other);
                }
            }
        }
        assert_eq!(order.len(), self.elements.len());
        order
    }

    /// Finds an atom for each number, until one way fits everywhere.
    fn extend(&self, seen: &Seen<'_>, order: &[usize], chosen: &mut Vec<usize>) -> bool {
        let Some(next) = order.get(chosen.len()).copied() else {
            return self.has_configurations(seen, order, chosen);
        };
        for atom in &seen.heavy {
            let fixed = self.hydrogens.get(&next).copied().unwrap_or(0);
            let hydrogens = seen.hydrogens(*atom);
            let fits = !chosen.contains(atom)
                && seen.molecule.atoms()[*atom].element == self.elements[next - 1]
                && (hydrogens == fixed || hydrogens > fixed && self.mobile.contains(&next))
                && chosen.iter().zip(order).all(|(other, number)| {
                    let is_bond = self.bonds.contains(&sorted([*number, next]));
                    is_bond == seen.bonds.contains(&sorted([*atom, *other]))
                });
            if fits {
                chosen.push(*atom);
                if self.extend(seen, order, chosen) {
                    return true;
                }
                chosen.pop();
            }
        }
        false
    }

    fn has_configurations(&self, seen: &Seen<'_>, order: &[usize], chosen: &[usize]) -> bool {
        // 0 for a hydrogen, which comes first.
        let label = |atom: usize| {
            let place = chosen.iter().position(|other| *other == atom);
            place.map_or(0, |place| order[place])
        };
        let all = seen.molecule.centres();
        let told = all.iter().filter(|centre| {
            // InChI cannot write a lone centre that is racemic or relative.
            let group = all.iter().filter(|other| other.group == centre.group);
            centre.group == StereoGroup::Absolute || group.count() > 1
        });
        let centres = told.map(|centre| {
            let mut around = centre.neighbours.map(|place| match place {
                Neighbour::Atom(atom) => label(atom.0),
                Neighbour::Implicit => 0,
            });
            let mut turn = centre.turn;
            for end in (1..around.len()).rev() {
                for place in 0..end {
                    if around[place] > around[place + 1] {
                        around.swap(place, place + 1);
                        turn = opposite(turn);
                    }
                }
            }
            (label(centre.atom.0), turn)
        });
        let double_bonds = seen.molecule.double_bonds().iter().map(|bond| {
            let [before, from, to, after] = bond.path.map(|atom| label(atom.0));
            let highest = |end: usize, other: usize| {
                let bonds = self.bonds.iter().filter(|bond| bond.contains(&end));
                let around = bonds.flatten().filter(|atom| ![end, other].contains(atom));
                around.max().copied().unwrap()
            };
            let turns = [(before, from, to), (after, to, from)]
                .iter()
                .filter(|(neighbour, end, other)| highest(*end, *other) != *neighbour)
                .count();
            let side = match (bond.side, turns) {
                (side, 0 | 2) => side,
                (Side::Same, _) => Side::Opposite,
                (Side::Opposite, _) => Side::Same,
            };
            (sorted([from, to]), side)
        });
        centres.collect::<BTreeMap<_, _>>() == self.centres
            && double_bonds.collect::<BTreeMap<_, _>>() == self.double_bonds
    }
}

/// A molecule with its hydrogens beside the other atoms.
struct Seen<'a> {
    molecule: &'a Molecule,
    heavy: Vec<usize>,
    bonds: BTreeSet<[usize; 2]>,
}

impl<'a> Seen<'a> {
    fn new(molecule: &'a Molecule) -> Self {
        let is_heavy = |atom: &usize| molecule.atoms()[*atom].element != Element::HYDROGEN;
        let bonds = molecule
            .bonds()
            .iter()
            .map(|bond| bond.ends.map(|end| end.0));
        Self {
            molecule,
            heavy: (0..molecule.atoms().len()).filter(is_heavy).collect(),
            bonds: bonds
                .filter(|ends| ends.iter().all(is_heavy))
                .map(sorted)
                .collect(),
        }
    }

    fn hydrogens(&self, atom: usize) -> u8 {
        let bonds = self.molecule.bonds().iter();
        let ends = bonds.map(|bond| bond.ends.map(|end| end.0));
        let beside = ends.filter(|ends| {
            let atoms = self.molecule.atoms();
            ends.contains(&atom)
                && ends
                    .iter()
                    .any(|end| *end != atom && atoms[*end].element == Element::HYDROGEN)
        });
        self.molecule.atoms()[atom].hydrogens + u8::try_from(beside.count()).unwrap()
    }
}
