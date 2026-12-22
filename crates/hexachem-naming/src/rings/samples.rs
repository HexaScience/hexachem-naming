//! Drawings and comparisons for the tests of this folder.

use std::collections::BTreeSet;

use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::notation::draw;
use crate::options::Limits;
use crate::tree::groups::{Labels, Notation};

pub(super) fn budget() -> Budget {
    Budget::new(&Limits::default())
}

fn draw_with(shop: &mut Workshop, text: &str, labels: &Labels) -> FragmentId {
    let kind = FragmentKind::Other;
    let drawn = draw::fragment(shop, kind, &Notation::new(text), labels, &mut budget());
    drawn.unwrap_or_else(|refusal| panic!("{text}: {refusal}"))
}

/// A fragment without labels.
pub(super) fn draw(shop: &mut Workshop, text: &str) -> FragmentId {
    draw_with(shop, text, &Labels::None)
}

/// A fragment with the labels 1, 2, 3 and so on.
pub(super) fn draw_numbered(shop: &mut Workshop, text: &str) -> FragmentId {
    draw_with(shop, text, &Labels::Numeric)
}

/// A fused ring system whose text is in the order of its numbers.
pub(super) fn draw_ring(shop: &mut Workshop, text: &str) -> FragmentId {
    draw_with(shop, text, &Labels::FusedRing)
}

/// A fragment with labels as the tables write them: `1/2/3a,4`.
pub(super) fn draw_labelled(shop: &mut Workshop, text: &str, labels: &str) -> FragmentId {
    let list = |labels: &str| {
        let labels = labels.split(',').filter(|label| !label.is_empty());
        labels.map(Locant::from_normal).collect::<Vec<_>>()
    };
    let lists: Vec<_> = labels.split('/').map(list).collect();
    draw_with(shop, text, &Labels::Listed(lists))
}

/// A chain of carbon atoms with the labels 1, 2, 3 and so on.
pub(super) fn chain(shop: &mut Workshop, length: usize) -> FragmentId {
    draw_numbered(shop, &"C".repeat(length))
}

/// A ring of single bonds, whose atoms have the labels 1, 2, 3 and so on.
pub(super) fn ring(shop: &mut Workshop, size: usize) -> FragmentId {
    let ring = chain(shop, size);
    let ends = [1, size].map(|number| atom(shop, ring, &number.to_string()));
    shop.add_bond(ends[0], ends[1], BondOrder::Single).unwrap();
    ring
}

pub(super) fn atom(shop: &Workshop, fragment: FragmentId, label: &str) -> AtomId {
    let atom = shop.atom_at(fragment, &Locant::from_normal(label));
    atom.unwrap_or_else(|| panic!("no atom {label}"))
}

pub(super) fn element(shop: &Workshop, atom: AtomId) -> &'static str {
    shop.atom(atom).element.known().unwrap().symbol()
}

pub(super) fn first_label(shop: &Workshop, atom: AtomId) -> String {
    let label = shop.atom(atom).locants().first();
    label.map_or_else(String::new, ToString::to_string)
}

/// The bonds between atoms with a label, as `1-2` or `1-N8a`: each end with its element, unless
/// that is carbon, and its first label.
pub(super) fn bonds(shop: &Workshop, fragment: FragmentId) -> Vec<String> {
    let name = |atom: AtomId| {
        let symbol = element(shop, atom);
        let symbol = if symbol == "C" { "" } else { symbol };
        format!("{symbol}{}", first_label(shop, atom))
    };
    let place = |atom: AtomId| shop.atom(atom).locants().first()?.ring_place();
    let mut bonds: Vec<_> = shop
        .fragment(fragment)
        .bonds()
        .iter()
        .map(|bond| shop.bond(*bond).ends())
        .filter(|ends| ends.iter().all(|end| place(*end).is_some()))
        .map(|mut ends| {
            ends.sort_by_key(|end| place(*end));
            ends.map(name).join("-")
        })
        .collect();
    bonds.sort_unstable();
    bonds
}

/// Atoms and bonds without orders and hydrogens.
struct Skeleton {
    elements: Vec<String>,
    neighbours: Vec<BTreeSet<usize>>,
}

impl Skeleton {
    fn new(elements: Vec<String>, bonds: &[(usize, usize)]) -> Self {
        let mut neighbours = vec![BTreeSet::new(); elements.len()];
        for (from, to) in bonds {
            neighbours[*from].insert(*to);
            neighbours[*to].insert(*from);
        }
        Self {
            elements,
            neighbours,
        }
    }

    fn of(shop: &Workshop, fragment: FragmentId) -> Self {
        let fragment = shop.fragment(fragment);
        let atoms = fragment.atoms();
        let elements = atoms.iter().map(|atom| element(shop, *atom).to_owned());
        let place = |atom| atoms.iter().position(|own| *own == atom).unwrap();
        let ends = fragment.bonds().iter().map(|bond| shop.bond(*bond).ends());
        let bonds: Vec<_> = ends.map(|[from, to]| (place(from), place(to))).collect();
        Self::new(elements.collect(), &bonds)
    }

    /// Reads the formula and the layer of the connections of the first part of an InChI. The atoms
    /// of an InChI have the numbers of the formula: first carbon, then the other elements.
    fn of_inchi(inchi: &str) -> Self {
        let layers: Vec<_> = inchi.split('/').collect();
        let mut elements = Vec::new();
        let mut rest = layers[1];
        while !rest.is_empty() {
            let lower = rest.chars().skip(1).take_while(char::is_ascii_lowercase);
            let end = 1 + lower.count();
            let (symbol, after) = rest.split_at(end);
            let end = after
                .find(|sign: char| !sign.is_ascii_digit())
                .unwrap_or(after.len());
            let (count, after) = after.split_at(end);
            let count = if count.is_empty() {
                1
            } else {
                count.parse().unwrap()
            };
            if symbol != "H" {
                elements.extend(vec![symbol.to_owned(); count]);
            }
            rest = after;
        }
        let connections = layers[2].strip_prefix('c').unwrap();
        let mut bonds = Vec::new();
        let mut last: Option<usize> = None;
        let mut branches = Vec::new();
        let mut digits = String::new();
        for sign in connections.chars().chain(['-']) {
            if sign.is_ascii_digit() {
                digits.push(sign);
                continue;
            }
            if !digits.is_empty() {
                let atom = digits.parse::<usize>().unwrap() - 1;
                digits.clear();
                if let Some(last) = last {
                    bonds.push((last, atom));
                }
                last = Some(atom);
            }
            match sign {
                '(' => branches.push(last),
                ',' => last = *branches.last().unwrap(),
                ')' => last = branches.pop().unwrap(),
                _ => assert_eq!(sign, '-'),
            }
        }
        Self::new(elements, &bonds)
    }

    /// Whether the atoms after `pairs` can be paired too, so that all bonds agree.
    fn fits(&self, other: &Self, pairs: &mut Vec<usize>) -> bool {
        let next = pairs.len();
        if next == self.elements.len() {
            return true;
        }
        for candidate in 0..other.elements.len() {
            let same = self.elements[next] == other.elements[candidate]
                && self.neighbours[next].len() == other.neighbours[candidate].len()
                && !pairs.contains(&candidate);
            let agrees = |(own, paired): (usize, &usize)| {
                self.neighbours[next].contains(&own) == other.neighbours[candidate].contains(paired)
            };
            if same && pairs.iter().enumerate().all(agrees) {
                pairs.push(candidate);
                if self.fits(other, pairs) {
                    return true;
                }
                pairs.pop();
            }
        }
        false
    }
}

/// Checks the atoms and bonds of a fragment against an InChI, without hydrogens and bond orders.
#[track_caller]
pub(super) fn assert_skeleton(shop: &Workshop, fragment: FragmentId, inchi: &str) {
    let own = Skeleton::of(shop, fragment);
    let expected = Skeleton::of_inchi(inchi);
    let sizes = [&own, &expected].map(|skeleton| {
        let ends: usize = skeleton.neighbours.iter().map(BTreeSet::len).sum();
        (skeleton.elements.len(), ends / 2)
    });
    assert_eq!(sizes[0], sizes[1], "atoms and bonds of {inchi}");
    assert!(own.fits(&expected, &mut Vec::new()), "not {inchi}");
}

/// The comparison itself tells two rings of the same size apart.
#[test]
fn a_wrong_skeleton_is_seen() {
    let mut shop = Workshop::default();
    let own = draw(&mut shop, "c1cnccn1");
    let own = Skeleton::of(&shop, own);
    let pyrazine = Skeleton::of_inchi("InChI=1S/C4H4N2/c1-2-6-4-3-5-1/h1-4H");
    let pyrimidine = Skeleton::of_inchi("InChI=1S/C4H4N2/c1-2-5-4-6-3-1/h1-4H");
    assert!(own.fits(&pyrazine, &mut Vec::new()));
    assert!(!own.fits(&pyrimidine, &mut Vec::new()));
}
