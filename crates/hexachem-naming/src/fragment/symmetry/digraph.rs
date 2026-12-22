//! The tree of all ways that lead away from an atom, on which the CIP rules compare neighbours.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use super::kekule;
use super::picture::{Picture, Spot};
use crate::budget::Budget;
use crate::fragment::valence;
use crate::molecule::Element;
use crate::reading::Refusal;

/// How far the rules are applied. Each one is asked for the whole tree before the next one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Rule {
    /// 1a: the higher atomic number.
    AtomicNumber,
    /// 1b: a copy before the atom itself, and the copy of an atom nearer to the start first.
    Copies,
    /// 2: the higher mass number.
    Mass,
}

/// Which double bonds an aromatic ring is read with.
///
/// The rules give the copy at the end of such a bond the mean of the atoms that it can stand for.
/// Without the mean, an order is only sure when the highest and the lowest of them agree with the
/// drawing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Drawing {
    AsBuilt,
    Highest,
    Lowest,
}

/// What two nodes are compared by, in the order of the rules. A higher value comes first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Rank {
    atomic_number: u8,
    copy_of: Option<Reverse<usize>>,
    mass: u32,
}

/// The number of a node in its [`Digraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct NodeNumber(usize);

/// An atom at the end of one way from the start.
#[derive(Debug, Clone, Copy)]
struct Node {
    spot: Spot,
    before: NodeNumber,
    /// The number of bonds from the start.
    depth: usize,
    /// For a copy, the depth of the atom that it stands for.
    copy_of: Option<usize>,
    /// Where the next nodes stand in the list, once they are known.
    next: Option<(usize, usize)>,
}

/// The ways from one atom, without passing an atom twice. The nodes are made when a comparison
/// needs them. `CipSequenceRules.getNextAtomsWithAppropriateGhostAtoms`
#[derive(Debug)]
pub(super) struct Digraph<'a> {
    picture: &'a Picture,
    drawing: Drawing,
    nodes: Vec<Node>,
    partners: BTreeMap<Spot, Vec<Spot>>,
    /// Whether an aromatic ring was met, so that the drawing can matter.
    pub(super) met_other_drawings: bool,
}

const START: NodeNumber = NodeNumber(0);

impl<'a> Digraph<'a> {
    pub(super) fn new(picture: &'a Picture, start: Spot, drawing: Drawing) -> Self {
        Self {
            picture,
            drawing,
            nodes: vec![Node {
                spot: start,
                before: START,
                depth: 0,
                copy_of: None,
                next: None,
            }],
            partners: BTreeMap::new(),
            met_other_drawings: false,
        }
    }

    /// Adds a neighbour of the start.
    pub(super) fn branch(&mut self, spot: Spot) -> NodeNumber {
        self.nodes.push(Node {
            spot,
            before: START,
            depth: 1,
            copy_of: None,
            next: None,
        });
        NodeNumber(self.nodes.len() - 1)
    }

    pub(super) fn rank(&self, node: NodeNumber, rule: Rule) -> Rank {
        let Some(node) = self.nodes.get(node.0) else {
            return Rank {
                atomic_number: 0,
                copy_of: None,
                mass: 0,
            };
        };
        let atom = self.picture.at(node.spot);
        Rank {
            atomic_number: self.picture.atomic_number(node.spot),
            copy_of: node.copy_of.filter(|_| rule >= Rule::Copies).map(Reverse),
            mass: if rule >= Rule::Mass && node.copy_of.is_none() {
                atom.element
                    .map_or(0, |element| mass(element, atom.isotope))
            } else {
                0
            },
        }
    }

    /// The nodes after a node, in the order of the bonds. A copy has none.
    pub(super) fn next(
        &mut self,
        number: NodeNumber,
        budget: &mut Budget,
    ) -> Result<Vec<NodeNumber>, Refusal> {
        let Some(node) = self.nodes.get(number.0).copied() else {
            return Ok(Vec::new());
        };
        if node.copy_of.is_some() {
            return Ok(Vec::new());
        }
        if let Some((from, to)) = node.next {
            return Ok((from..to).map(NodeNumber).collect());
        }
        budget.spend(u64::try_from(node.depth).unwrap_or(u64::MAX))?;
        let way = self.way_to(number);
        let depth_of = |spot: Spot| way.iter().rev().position(|passed| *passed == spot);
        let previous = way.get(1).copied();
        let start = way.last().copied();
        let from = self.nodes.len();
        let picture = self.picture;
        for (other, order) in &picture.at(node.spot).bonds {
            budget.spend(4)?;
            let mut add = |spot, copy_of| {
                self.nodes.push(Node {
                    spot,
                    before: number,
                    depth: node.depth + 1,
                    copy_of,
                    next: None,
                });
            };
            // P-91.1.4.2.4: a double bond to the centre itself gives no copy.
            if Some(*other) != start {
                let copies = valence::pairs(*order) - 1;
                if copies > 0 {
                    let known = self.partners.get(&node.spot);
                    let partners = match known {
                        Some(partners) => partners.clone(),
                        None => kekule::partners(picture, node.spot, budget)?,
                    };
                    self.met_other_drawings |= partners.len() > 1;
                    let original = |spot: Spot| (spot, depth_of(spot).unwrap_or(node.depth + 1));
                    let value =
                        |spot: &Spot| (picture.atomic_number(*spot), Reverse(original(*spot).1));
                    let chosen = match self.drawing {
                        Drawing::AsBuilt => None,
                        Drawing::Highest => partners.iter().copied().max_by_key(value),
                        Drawing::Lowest => partners.iter().copied().min_by_key(value),
                    };
                    let (spot, depth) = original(chosen.unwrap_or(*other));
                    self.partners.insert(node.spot, partners);
                    for _ in 0..copies {
                        add(spot, Some(depth));
                    }
                }
            }
            if Some(*other) != previous {
                add(*other, depth_of(*other));
            }
        }
        let to = self.nodes.len();
        if let Some(node) = self.nodes.get_mut(number.0) {
            node.next = Some((from, to));
        }
        Ok((from..to).map(NodeNumber).collect())
    }

    /// The atoms from a node back to the start, both included.
    fn way_to(&self, number: NodeNumber) -> Vec<Spot> {
        let mut way = Vec::new();
        let mut current = number;
        while let Some(node) = self.nodes.get(current.0) {
            way.push(node.spot);
            if node.depth == 0 {
                break;
            }
            current = node.before;
        }
        way
    }
}

/// The mass number nearest to the atomic weight, for the elements of organic compounds.
const USUAL_MASSES: [(Element, u16); 19] = [
    (Element::HYDROGEN, 1),
    (Element::BORON, 11),
    (Element::CARBON, 12),
    (Element::NITROGEN, 14),
    (Element::OXYGEN, 16),
    (Element::FLUORINE, 19),
    (Element::ALUMINIUM, 27),
    (Element::SILICON, 28),
    (Element::PHOSPHORUS, 31),
    (Element::SULFUR, 32),
    (Element::CHLORINE, 35),
    (Element::GERMANIUM, 73),
    (Element::ARSENIC, 75),
    (Element::SELENIUM, 79),
    (Element::BROMINE, 80),
    (Element::TIN, 119),
    (Element::TELLURIUM, 128),
    (Element::IODINE, 127),
    (Element::LEAD, 207),
];

fn usual_mass(element: Element) -> Option<u16> {
    let mut rows = USUAL_MASSES.iter();
    rows.find(|(known, _)| *known == element)
        .map(|(_, mass)| *mass)
}

/// An atom without a mass number has its atomic weight. OPSIN puts it below every isotope, so
/// that carbon-11 comes before carbon.
fn mass(element: Element, isotope: Option<u16>) -> u32 {
    u32::from(isotope.or_else(|| usual_mass(element)).unwrap_or(0))
}

/// Whether rule 2 can compare this isotope with the element as it is found. It cannot when the
/// mass number is about the atomic weight, as for carbon-12.
pub(super) fn is_comparable(element: Element, isotope: u16) -> bool {
    usual_mass(element).is_some_and(|usual| usual != isotope)
}
